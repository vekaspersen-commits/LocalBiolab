"""Local HTTP JSON API server bridging the Python core to the Tauri/React UI."""

from __future__ import annotations

import json
import math
import re
import struct
import tempfile
import threading
import time
import urllib.error
import urllib.request
import uuid
from dataclasses import asdict
from datetime import datetime, timezone
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any
from urllib.parse import parse_qs, unquote, urlparse

import requests
import yaml

from localbiolab import __version__
from localbiolab.compiler import GraphValidationError, compile_script, load_preset, validate_graph
from localbiolab.env_manager import EnvManager, EnvManagerError, normalize_host_path
from localbiolab.hardware import check_requirements
from localbiolab.mol_viewer import (
    get_threedmol_js_bytes,
    prepare_structure_payload,
    render_structure_viewer_html,
    save_snapshot_png,
)
from localbiolab.registry import RegistryError, ToolRegistry
from localbiolab.runner import ExecutionError, RunController, run_preset
from localbiolab.schema import ManifestValidationError, validate_preset
from localbiolab.viewers import decode_png_rgba, parse_alignment_file, parse_structure_file

_ALLOWED_ORIGINS = {
    "http://localhost:5173",
    "http://127.0.0.1:5173",
    "http://localhost:8765",
    "http://127.0.0.1:8765",
    "tauri://localhost",
    "http://tauri.localhost",
}
_TOOL_ACTION_RE = re.compile(r"^/api/tools/([a-z0-9][a-z0-9-]*)/(mode|install|env)$")
_RUN_STATUS_RE = re.compile(r"^/api/runs/([a-zA-Z0-9-]+)$")
_RUN_ACTION_RE = re.compile(r"^/api/runs/([a-zA-Z0-9-]+)/(pause|resume|cancel)$")
_PDB_ID_RE = re.compile(r"^[A-Za-z0-9]{4}$")
_RELEASES_LATEST_API = "https://api.github.com/repos/vekaspersen-commits/LocalBiolab/releases/latest"
_RELEASES_WEB_URL = "https://github.com/vekaspersen-commits/LocalBiolab/releases/latest"


def _parse_semver(version: str) -> tuple[int, ...]:
    """Parse a version tag like 'v1.0.1' into a comparable integer tuple."""
    core = version.strip().lstrip("vV").split("-", 1)[0].split("+", 1)[0]
    parts: list[int] = []
    for part in core.split("."):
        digits = "".join(ch for ch in part if ch.isdigit())
        parts.append(int(digits) if digits else 0)
    return tuple(parts) or (0,)


def check_for_updates(current_version: str = __version__, timeout: float = 4.0) -> dict[str, Any]:
    """Check GitHub Releases for a newer LocalBiolab version without raising on network failures."""
    fallback = {
        "current_version": current_version,
        "latest_version": current_version,
        "update_available": False,
        "download_url": "",
        "release_url": _RELEASES_WEB_URL,
        "asset_name": "",
        "checked": False,
    }
    try:
        resp = requests.get(
            _RELEASES_LATEST_API,
            headers={
                "Accept": "application/vnd.github+json",
                "User-Agent": f"LocalBiolab/{current_version}",
            },
            timeout=timeout,
        )
        if resp.status_code != 200:
            return fallback
        data = resp.json()
        if not isinstance(data, dict):
            return fallback

        tag_name = str(data.get("tag_name") or "").strip()
        latest_version = tag_name.lstrip("vV") or current_version
        release_url = str(data.get("html_url") or _RELEASES_WEB_URL)

        assets = data.get("assets") if isinstance(data.get("assets"), list) else []
        exe_assets = [
            a
            for a in assets
            if isinstance(a, dict) and str(a.get("name") or "").lower().endswith(".exe")
        ]
        setup_asset = next(
            (a for a in exe_assets if "setup" in str(a.get("name") or "").lower()),
            exe_assets[0] if exe_assets else None,
        )
        asset_name = str(setup_asset.get("name") or "") if setup_asset else ""
        download_url = (
            str(setup_asset.get("browser_download_url") or release_url)
            if setup_asset
            else release_url
        )

        cur_tup = _parse_semver(current_version)
        lat_tup = _parse_semver(latest_version)
        width = max(len(cur_tup), len(lat_tup))
        cur_pad = cur_tup + (0,) * (width - len(cur_tup))
        lat_pad = lat_tup + (0,) * (width - len(lat_tup))

        return {
            "current_version": current_version,
            "latest_version": latest_version,
            "update_available": lat_pad > cur_pad,
            "download_url": download_url,
            "release_url": release_url,
            "asset_name": asset_name,
            "checked": True,
        }
    except Exception:
        return fallback


_PREVIEW_STRUCTURE_EXTS = {".pdb", ".cif", ".mmcif", ".ent", ".sdf", ".mol2", ".xyz"}


def _resolve_preview_structure(pdb_id: str, file_path: str, is_wsl2: bool = False) -> tuple[int, dict[str, Any]]:
    """Load and parse a structure for pre-run docking box preview from local file or RCSB cache."""
    if file_path:
        target = normalize_host_path(file_path, is_wsl2).expanduser().resolve()
        if target.suffix.lower() not in _PREVIEW_STRUCTURE_EXTS:
            return (
                HTTPStatus.BAD_REQUEST,
                {
                    "error": (
                        f"Unsupported structure file extension '{target.suffix or '(none)'}'. "
                        f"Allowed: {', '.join(sorted(_PREVIEW_STRUCTURE_EXTS))}"
                    )
                },
            )
        if not target.is_file():
            return HTTPStatus.NOT_FOUND, {"error": f"Structure file not found: {target.name}"}
        try:
            return HTTPStatus.OK, {"source": target.name, "structure": parse_structure_file(target)}
        except ValueError as exc:
            return HTTPStatus.BAD_REQUEST, {"error": str(exc)}

    pid = pdb_id.strip().upper()
    if not pid:
        return HTTPStatus.BAD_REQUEST, {"error": "Provide either 'path' or 'pdb_id' query parameter."}
    if not _PDB_ID_RE.match(pid):
        return HTTPStatus.BAD_REQUEST, {"error": f"Invalid PDB ID '{pid}': expected 4 alphanumeric characters."}

    cache_dir = Path(tempfile.gettempdir()) / "localbiolab_preview_cache"
    cache_dir.mkdir(parents=True, exist_ok=True)
    cached: Path | None = None
    for ext in ("cif", "pdb"):
        candidate = cache_dir / f"{pid}.{ext}"
        if candidate.is_file() and candidate.stat().st_size > 0:
            cached = candidate
            break

    if cached is None:
        last_err: str | None = None
        for ext in ("cif", "pdb"):
            url = f"https://files.rcsb.org/download/{pid}.{ext}"
            req = urllib.request.Request(url, headers={"User-Agent": f"LocalBiolab/{__version__}"})
            try:
                with urllib.request.urlopen(req, timeout=25) as resp:
                    if resp.status == 200:
                        raw = resp.read()
                        if raw:
                            dest = cache_dir / f"{pid}.{ext}"
                            dest.write_bytes(raw)
                            cached = dest
                            break
            except urllib.error.HTTPError as exc:
                last_err = f"RCSB HTTP {exc.code} for {pid}.{ext}"
            except (urllib.error.URLError, TimeoutError, OSError) as exc:
                last_err = f"Failed to download {pid} from RCSB: {exc}"
        if cached is None:
            return HTTPStatus.BAD_GATEWAY, {"error": last_err or f"Could not fetch structure {pid}."}

    try:
        return HTTPStatus.OK, {"source": f"RCSB {pid}", "structure": parse_structure_file(cached)}
    except ValueError as exc:
        return HTTPStatus.BAD_REQUEST, {"error": str(exc)}


def create_server(
    tools_dir: Path,
    presets_dir: Path,
    runs_dir: Path,
    host: str = "127.0.0.1",
    port: int = 8765,
    env_manager: EnvManager | None = None,
) -> ThreadingHTTPServer:
    """Create a loopback-only ThreadingHTTPServer exposing LocalBiolab APIs."""
    manager = env_manager or EnvManager()
    default_runs_dir = runs_dir.resolve()
    jobs_lock = threading.Lock()
    run_jobs: dict[str, dict[str, Any]] = {}

    def _active_runs_dir() -> Path:
        return manager.get_runs_dir(default_runs_dir)

    def _build_tools_payload() -> list[dict[str, Any]]:
        registry = ToolRegistry.discover([tools_dir])
        items = []
        for plugin in registry.list_tools():
            warnings = {
                mode: check_requirements(cfg["requirements"], manager.hw, mode)
                for mode, cfg in plugin.backends.items()
            }
            items.append(
                {
                    "manifest": plugin.manifest,
                    "installed": manager.is_env_installed(plugin.id),
                    "active_mode": manager.get_tool_mode(plugin),
                    "warnings": warnings,
                }
            )
        return items

    def _build_presets_payload() -> list[dict[str, Any]]:
        presets: list[dict[str, Any]] = []
        if presets_dir.is_dir():
            for pfile in sorted(presets_dir.glob("*.localbiolab.yaml")):
                presets.append({"filename": pfile.name, "preset": load_preset(pfile)})
        return presets

    def _build_settings_payload() -> dict[str, Any]:
        return {
            "runs_dir": str(_active_runs_dir()),
            "default_runs_dir": str(default_runs_dir),
            "default_cpu_cores": manager.get_default_cpu_cores(),
            "default_ram_gb": manager.get_default_ram_gb(),
        }

    # Pre-warm the manifest cache in the background so the first /api/bootstrap or /api/tools call is instant.
    threading.Thread(target=lambda: ToolRegistry.discover([tools_dir]), daemon=True).start()

    def _scan_run_history(limit: int = 50) -> list[dict[str, Any]]:
        base = _active_runs_dir()
        try:
            if not base.is_dir():
                return []
            candidates: list[Path] = []
            for p in base.iterdir():
                try:
                    if p.is_dir():
                        candidates.append(p)
                except OSError:
                    continue
        except OSError:
            return []
        entries: list[dict[str, Any]] = []
        run_dirs = sorted(candidates, key=lambda p: p.name, reverse=True)[:limit]
        for rdir in run_dirs:
            manifest_path = rdir / "run_manifest.json"
            pipeline_name = rdir.name
            dry_run = False
            files: list[dict[str, Any]] = []
            seen_rel: set[str] = set()

            try:
                has_manifest = manifest_path.is_file()
            except OSError:
                has_manifest = False

            if has_manifest:
                try:
                    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
                    pipeline_name = str(manifest.get("pipeline") or rdir.name)
                    dry_run = bool(manifest.get("dry_run", False))
                    outputs = manifest.get("outputs") or {}
                    exec_order = manifest.get("execution_order") or []
                    ordered_nodes = list(exec_order) + [n for n in outputs if n not in exec_order]
                    for nid in ordered_nodes:
                        ports = outputs.get(nid)
                        if not isinstance(ports, dict):
                            continue
                        for port_name, raw_fp in ports.items():
                            fp = Path(raw_fp)
                            try:
                                if not fp.is_file():
                                    continue
                                size_bytes = fp.stat().st_size
                                try:
                                    rel = fp.resolve().relative_to(rdir.resolve()).as_posix()
                                except ValueError:
                                    rel = f"{nid}/{fp.name}"
                            except OSError:
                                continue
                            if rel not in seen_rel:
                                seen_rel.add(rel)
                                files.append(
                                    {
                                        "node_id": str(nid),
                                        "port": str(port_name),
                                        "filename": fp.name,
                                        "rel_path": rel,
                                        "size_bytes": size_bytes,
                                    }
                                )
                except (OSError, json.JSONDecodeError):
                    pass

            try:
                sub_entries = sorted(rdir.iterdir())
            except OSError:
                continue

            for sub in sub_entries:
                try:
                    if not sub.is_dir() or sub.name.startswith((".", "_")):
                        continue
                    sub_files = sorted(sub.iterdir())
                except OSError:
                    continue
                for fp in sub_files:
                    try:
                        if not fp.is_file():
                            continue
                        size_bytes = fp.stat().st_size
                    except OSError:
                        continue
                    rel = fp.relative_to(rdir).as_posix()
                    if rel not in seen_rel:
                        seen_rel.add(rel)
                        files.append(
                            {
                                "node_id": sub.name,
                                "port": fp.stem,
                                "filename": fp.name,
                                "rel_path": rel,
                                "size_bytes": size_bytes,
                            }
                        )

            try:
                resolved_run_dir = str(rdir.resolve())
            except OSError:
                continue

            entries.append(
                {
                    "run_id": rdir.name,
                    "pipeline": pipeline_name,
                    "dry_run": dry_run,
                    "run_dir": resolved_run_dir,
                    "files": files,
                }
            )
        return entries

    def _public_snapshot(rec: dict[str, Any]) -> dict[str, Any]:
        snap = {k: v for k, v in rec.items() if not k.startswith("_")}
        if snap["state"] == "running":
            snap["elapsed_s"] = round(time.monotonic() - rec["_started"], 1)
        return snap

    class LocalBiolabHandler(BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.1"

        def log_message(self, format: str, *args: Any) -> None:  # noqa: A002
            return

        def _send_cors(self) -> None:
            origin = self.headers.get("Origin", "")
            if origin in _ALLOWED_ORIGINS:
                self.send_header("Access-Control-Allow-Origin", origin)
                self.send_header("Vary", "Origin")
                self.send_header("Access-Control-Allow-Methods", "GET, POST, DELETE, OPTIONS")
                self.send_header("Access-Control-Allow-Headers", "Content-Type")

        def _send_json(self, status: int, payload: Any) -> None:
            body = json.dumps(payload).encode("utf-8")
            self.close_connection = True
            self.send_response(status)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Connection", "close")
            self._send_cors()
            self.end_headers()
            self.wfile.write(body)

        def _send_bytes(self, status: int, body: bytes, content_type: str = "application/octet-stream") -> None:
            self.close_connection = True
            self.send_response(status)
            self.send_header("Content-Type", content_type)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Connection", "close")
            self._send_cors()
            self.end_headers()
            self.wfile.write(body)

        def _dispatch(self, fn: Any) -> None:
            try:
                fn()
            except Exception as exc:  # noqa: BLE001
                try:
                    self._send_json(HTTPStatus.INTERNAL_SERVER_ERROR, {"error": str(exc)})
                except OSError:
                    pass

        def _read_json_body(self) -> dict[str, Any]:
            length = int(self.headers.get("Content-Length", "0"))
            raw = self.rfile.read(length) if length > 0 else b"{}"
            data = json.loads(raw.decode("utf-8"))
            if not isinstance(data, dict):
                raise ValueError("Request body must be a JSON object.")
            return data

        def do_OPTIONS(self) -> None:  # noqa: N802
            self.close_connection = True
            self.send_response(HTTPStatus.NO_CONTENT)
            self._send_cors()
            self.send_header("Content-Length", "0")
            self.send_header("Connection", "close")
            self.end_headers()

        def do_GET(self) -> None:  # noqa: N802
            self._dispatch(self._handle_get)

        def do_POST(self) -> None:  # noqa: N802
            self._dispatch(self._handle_post)

        def do_DELETE(self) -> None:  # noqa: N802
            self._dispatch(self._handle_delete)

        def _resolve_run_file(self, qs: dict[str, list[str]]) -> tuple[str, str, Path] | None:
            run_id = (qs.get("run") or [""])[0]
            rel_path = (qs.get("path") or [""])[0]
            if not run_id or "/" in run_id or "\\" in run_id or run_id in (".", "..") or not rel_path:
                self._send_json(
                    HTTPStatus.BAD_REQUEST,
                    {"error": "Parameters 'run' and 'path' are required."},
                )
                return None
            base = _active_runs_dir().resolve()
            target = (base / run_id / rel_path).resolve()
            if not target.is_relative_to(base):
                self._send_json(
                    HTTPStatus.BAD_REQUEST,
                    {"error": "Access outside runs directory is not allowed."},
                )
                return None
            if not target.is_file():
                self._send_json(
                    HTTPStatus.NOT_FOUND,
                    {"error": f"Output file not found: {rel_path}"},
                )
                return None
            return run_id, rel_path, target

        def _handle_get(self) -> None:
            path = unquote(urlparse(self.path).path)
            if path == "/api/health":
                self._send_json(HTTPStatus.OK, {"status": "ok", "version": __version__})
                return
            if path == "/api/updates":
                self._send_json(HTTPStatus.OK, check_for_updates())
                return
            if path == "/api/hardware":
                self._send_json(HTTPStatus.OK, asdict(manager.hw))
                return
            if path == "/api/bootstrap":
                self._send_json(
                    HTTPStatus.OK,
                    {
                        "hardware": asdict(manager.hw),
                        "tools": _build_tools_payload(),
                        "presets": _build_presets_payload(),
                        "settings": _build_settings_payload(),
                    },
                )
                return
            if path == "/api/tools":
                self._send_json(HTTPStatus.OK, _build_tools_payload())
                return
            if path == "/api/presets":
                self._send_json(HTTPStatus.OK, _build_presets_payload())
                return
            if path == "/api/settings":
                self._send_json(HTTPStatus.OK, _build_settings_payload())
                return
            if path == "/api/runs/history":
                self._send_json(HTTPStatus.OK, _scan_run_history())
                return
            if path == "/api/runs/file":
                qs = parse_qs(urlparse(self.path).query)
                resolved = self._resolve_run_file(qs)
                if resolved is None:
                    return
                run_id, rel_path, target = resolved
                try:
                    raw_max = int((qs.get("max_bytes") or ["131072"])[0])
                except ValueError:
                    raw_max = 131072
                limit = None if raw_max == 0 else max(1024, min(raw_max, 524288))
                total_bytes = target.stat().st_size
                with target.open("rb") as fh:
                    chunk = fh.read() if limit is None else fh.read(limit)
                self._send_json(
                    HTTPStatus.OK,
                    {
                        "run_id": run_id,
                        "rel_path": rel_path,
                        "filename": target.name,
                        "size_bytes": total_bytes,
                        "truncated": total_bytes > len(chunk),
                        "content": chunk.decode("utf-8", errors="replace"),
                    },
                )
                return
            if path == "/api/preview/structure":
                qs = parse_qs(urlparse(self.path).query)
                pdb_id = (qs.get("pdb_id") or [""])[0].strip()
                file_path = (qs.get("path") or [""])[0].strip()
                status, payload = _resolve_preview_structure(pdb_id, file_path, is_wsl2=manager.hw.is_wsl2)
                self._send_json(status, payload)
                return
            if path == "/api/runs/structure":
                qs = parse_qs(urlparse(self.path).query)
                resolved = self._resolve_run_file(qs)
                if resolved is None:
                    return
                _, _, target = resolved
                try:
                    self._send_json(HTTPStatus.OK, parse_structure_file(target))
                except ValueError as exc:
                    self._send_json(HTTPStatus.BAD_REQUEST, {"error": str(exc)})
                return
            if path == "/api/runs/alignment":
                qs = parse_qs(urlparse(self.path).query)
                resolved = self._resolve_run_file(qs)
                if resolved is None:
                    return
                _, _, target = resolved
                try:
                    self._send_json(HTTPStatus.OK, parse_alignment_file(target))
                except ValueError as exc:
                    self._send_json(HTTPStatus.BAD_REQUEST, {"error": str(exc)})
                return
            if path == "/api/assets/3Dmol-min.js":
                try:
                    js_bytes = get_threedmol_js_bytes()
                except FileNotFoundError as exc:
                    self._send_json(HTTPStatus.NOT_FOUND, {"error": str(exc)})
                    return
                self._send_bytes(
                    HTTPStatus.OK,
                    js_bytes,
                    content_type="application/javascript; charset=utf-8",
                )
                return
            if path == "/api/runs/raw":
                qs = parse_qs(urlparse(self.path).query)
                resolved = self._resolve_run_file(qs)
                if resolved is None:
                    return
                _, _, target = resolved
                if target.suffix.lower() in (".pdbqt", ".pdb", ".cif", ".mmcif", ".sdf", ".mol2"):
                    payload = prepare_structure_payload(target)
                    raw_bytes = payload["data"].encode("utf-8")
                else:
                    raw_bytes = target.read_bytes()
                self._send_bytes(
                    HTTPStatus.OK,
                    raw_bytes,
                    content_type="text/plain; charset=utf-8",
                )
                return
            if path == "/api/viewer/structure":
                qs = parse_qs(urlparse(self.path).query)
                resolved = self._resolve_run_file(qs)
                if resolved is None:
                    return
                run_id, rel_path, target = resolved
                theme = (qs.get("theme") or ["dark"])[0]
                try:
                    payload = prepare_structure_payload(target)
                    page = render_structure_viewer_html(
                        run_id=run_id,
                        rel_path=rel_path,
                        filename=payload["filename"],
                        fmt=payload["format"],
                        pose_labels=payload["pose_labels"],
                        has_polymer=payload["has_polymer"],
                        has_ligand=payload["has_ligand"],
                        theme=theme,
                        is_point_grid=bool(payload.get("is_point_grid", False)),
                    )
                    self._send_bytes(
                        HTTPStatus.OK,
                        page.encode("utf-8"),
                        content_type="text/html; charset=utf-8",
                    )
                except ValueError as exc:
                    self._send_json(HTTPStatus.BAD_REQUEST, {"error": str(exc)})
                return
            if path == "/api/runs/html":
                qs = parse_qs(urlparse(self.path).query)
                resolved = self._resolve_run_file(qs)
                if resolved is None:
                    return
                _, _, target = resolved
                self._send_bytes(
                    HTTPStatus.OK,
                    target.read_bytes(),
                    content_type="text/html; charset=utf-8",
                )
                return
            if path == "/api/runs/image":
                qs = parse_qs(urlparse(self.path).query)
                resolved = self._resolve_run_file(qs)
                if resolved is None:
                    return
                _, _, target = resolved
                try:
                    w, h, rgba = decode_png_rgba(target)
                    self._send_bytes(HTTPStatus.OK, struct.pack("<II", w, h) + rgba)
                except ValueError as exc:
                    self._send_json(HTTPStatus.BAD_REQUEST, {"error": str(exc)})
                return
            run_m = _RUN_STATUS_RE.match(path)
            if run_m:
                job_id = run_m.group(1)
                with jobs_lock:
                    rec = run_jobs.get(job_id)
                    snap = _public_snapshot(rec) if rec is not None else None
                if snap is None:
                    self._send_json(HTTPStatus.NOT_FOUND, {"error": f"Unknown run job: {job_id}"})
                else:
                    self._send_json(HTTPStatus.OK, snap)
                return
            self._send_json(HTTPStatus.NOT_FOUND, {"error": f"Unknown endpoint: {path}"})

        def _handle_post(self) -> None:
            path = unquote(urlparse(self.path).path)
            try:
                body = self._read_json_body()
            except (ValueError, json.JSONDecodeError) as exc:
                self._send_json(HTTPStatus.BAD_REQUEST, {"error": f"Invalid JSON body: {exc}"})
                return

            registry = ToolRegistry.discover([tools_dir])
            m = _TOOL_ACTION_RE.match(path)
            if m:
                tool_id, action = m.group(1), m.group(2)
                try:
                    plugin = registry.get(tool_id)
                except RegistryError as exc:
                    self._send_json(HTTPStatus.NOT_FOUND, {"error": str(exc)})
                    return

                if action == "mode":
                    mode = str(body.get("mode", ""))
                    if mode not in plugin.backends:
                        self._send_json(
                            HTTPStatus.BAD_REQUEST,
                            {"error": f"Tool '{tool_id}' does not support mode '{mode}'."},
                        )
                        return
                    manager.set_tool_mode(tool_id, mode)
                    self._send_json(HTTPStatus.OK, {"tool_id": tool_id, "active_mode": mode})
                    return

                if action == "install":
                    try:
                        cmd = manager.install_local_env(plugin)
                    except EnvManagerError as exc:
                        self._send_json(HTTPStatus.BAD_REQUEST, {"error": str(exc)})
                        return
                    self._send_json(
                        HTTPStatus.OK,
                        {"tool_id": tool_id, "installed": True, "command": cmd},
                    )
                    return

            if path == "/api/presets/parse":
                raw_yaml = body.get("yaml")
                if not isinstance(raw_yaml, str):
                    self._send_json(HTTPStatus.BAD_REQUEST, {"error": "Field 'yaml' must be a string."})
                    return
                try:
                    data = yaml.load(raw_yaml, Loader=getattr(yaml, "CSafeLoader", yaml.SafeLoader))
                    if not isinstance(data, dict):
                        raise ManifestValidationError("Preset YAML must define a mapping at the root.")
                    validate_preset(data)
                except (yaml.YAMLError, ManifestValidationError) as exc:
                    self._send_json(HTTPStatus.BAD_REQUEST, {"error": str(exc)})
                    return
                self._send_json(HTTPStatus.OK, {"preset": data})
                return

            if path == "/api/presets/serialize":
                preset = body.get("preset", body)
                if not isinstance(preset, dict) or not preset.get("nodes"):
                    self._send_json(
                        HTTPStatus.BAD_REQUEST,
                        {"error": "Add at least one tool node before saving this pipeline."},
                    )
                    return
                try:
                    validate_preset(preset)
                except ManifestValidationError as exc:
                    self._send_json(HTTPStatus.BAD_REQUEST, {"error": str(exc)})
                    return
                text = yaml.safe_dump(preset, sort_keys=False, allow_unicode=True)
                self._send_json(HTTPStatus.OK, {"yaml": text})
                return

            if path == "/api/validate":
                preset = body.get("preset", body)
                try:
                    order = validate_graph(preset, registry)
                except (ManifestValidationError, GraphValidationError, RegistryError) as exc:
                    self._send_json(HTTPStatus.BAD_REQUEST, {"valid": False, "error": str(exc)})
                    return
                self._send_json(HTTPStatus.OK, {"valid": True, "execution_order": order})
                return

            if path == "/api/compile":
                preset = body.get("preset", body)
                try:
                    script = compile_script(preset, registry)
                except (ManifestValidationError, GraphValidationError, RegistryError) as exc:
                    self._send_json(HTTPStatus.BAD_REQUEST, {"error": str(exc)})
                    return
                self._send_json(HTTPStatus.OK, {"script": script})
                return

            if path == "/api/viewer/snapshot":
                run_id = str(body.get("run") or "").strip()
                filename = str(body.get("filename") or "structure").strip()
                data_url = str(body.get("data_url") or "").strip()
                if not run_id or "/" in run_id or "\\" in run_id or run_id in (".", "..") or not data_url:
                    self._send_json(
                        HTTPStatus.BAD_REQUEST,
                        {"error": "Fields 'run' and 'data_url' are required."},
                    )
                    return
                base = _active_runs_dir().resolve()
                rdir = (base / run_id).resolve()
                if not rdir.is_relative_to(base) or not rdir.is_dir():
                    self._send_json(HTTPStatus.NOT_FOUND, {"error": f"Unknown run folder: {run_id}"})
                    return
                try:
                    saved = save_snapshot_png(rdir, Path(filename).stem, data_url)
                except (ValueError, OSError) as exc:
                    self._send_json(HTTPStatus.BAD_REQUEST, {"error": str(exc)})
                    return
                self._send_json(
                    HTTPStatus.OK,
                    {"saved_name": saved.name, "saved_path": str(saved)},
                )
                return

            if path == "/api/settings":
                if "runs_dir" in body:
                    raw_dir = body.get("runs_dir")
                    if raw_dir is not None and not isinstance(raw_dir, str):
                        self._send_json(HTTPStatus.BAD_REQUEST, {"error": "Field 'runs_dir' must be a string or null."})
                        return
                    try:
                        manager.set_runs_dir(raw_dir)
                    except (OSError, ValueError) as exc:
                        self._send_json(HTTPStatus.BAD_REQUEST, {"error": f"Invalid output folder: {exc}"})
                        return
                if "default_cpu_cores" in body:
                    raw_cores = body.get("default_cpu_cores")
                    if raw_cores is not None and (isinstance(raw_cores, bool) or not isinstance(raw_cores, int)):
                        self._send_json(
                            HTTPStatus.BAD_REQUEST,
                            {"error": "Field 'default_cpu_cores' must be a positive integer or null."},
                        )
                        return
                    manager.set_default_cpu_cores(raw_cores)
                if "default_ram_gb" in body:
                    raw_ram = body.get("default_ram_gb")
                    if raw_ram is not None and (
                        isinstance(raw_ram, bool)
                        or not isinstance(raw_ram, (int, float))
                        or not math.isfinite(float(raw_ram))
                    ):
                        self._send_json(
                            HTTPStatus.BAD_REQUEST,
                            {"error": "Field 'default_ram_gb' must be a finite positive number or null."},
                        )
                        return
                    manager.set_default_ram_gb(float(raw_ram) if raw_ram is not None else None)
                self._send_json(
                    HTTPStatus.OK,
                    {
                        "runs_dir": str(_active_runs_dir()),
                        "default_runs_dir": str(default_runs_dir),
                        "default_cpu_cores": manager.get_default_cpu_cores(),
                        "default_ram_gb": manager.get_default_ram_gb(),
                    },
                )
                return

            if path == "/api/runs/start":
                preset = body.get("preset", body)
                dry_run = bool(body.get("dry_run", False))
                try:
                    order = validate_graph(preset, registry)
                except (ManifestValidationError, GraphValidationError, RegistryError) as exc:
                    self._send_json(HTTPStatus.BAD_REQUEST, {"error": str(exc)})
                    return

                job_id = uuid.uuid4().hex[:12]
                started = time.monotonic()
                stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
                run_dir = _active_runs_dir() / f"{stamp}_{job_id}"
                controller = RunController()
                with jobs_lock:
                    run_jobs[job_id] = {
                        "job_id": job_id,
                        "run_id": run_dir.name,
                        "state": "running",
                        "pause_requested": False,
                        "dry_run": dry_run,
                        "execution_order": order,
                        "total_steps": len(order),
                        "completed_steps": 0,
                        "current_step": 0,
                        "current_node": None,
                        "current_tool": None,
                        "message": "Starting pipeline...",
                        "detail": "",
                        "elapsed_s": 0.0,
                        "node_states": {nid: "queued" for nid in order},
                        "result": None,
                        "error": None,
                        "_started": started,
                        "_controller": controller,
                    }
                    initial = _public_snapshot(run_jobs[job_id])

                def _on_progress(prog: dict[str, Any]) -> None:
                    with jobs_lock:
                        rec = run_jobs.get(job_id)
                        if rec is not None:
                            for k, v in prog.items():
                                if k == "state" and v in ("completed", "cancelled"):
                                    continue
                                rec[k] = v
                            rec["elapsed_s"] = round(time.monotonic() - rec["_started"], 1)

                def _worker() -> None:
                    try:
                        manifest = run_preset(
                            preset,
                            registry,
                            manager,
                            run_dir,
                            dry_run=dry_run,
                            on_progress=_on_progress,
                            controller=controller,
                        )
                    except Exception as exc:  # noqa: BLE001
                        with jobs_lock:
                            rec = run_jobs.get(job_id)
                            if rec is not None:
                                rec["state"] = "failed"
                                rec["error"] = str(exc)
                                rec["detail"] = str(exc)
                                rec["elapsed_s"] = round(time.monotonic() - rec["_started"], 1)
                        return
                    with jobs_lock:
                        rec = run_jobs.get(job_id)
                        if rec is not None:
                            final_status = "cancelled" if manifest.get("status") == "cancelled" else "completed"
                            rec["state"] = final_status
                            rec["result"] = manifest
                            rec["execution_order"] = manifest.get("execution_order", rec["execution_order"])
                            rec["elapsed_s"] = round(time.monotonic() - rec["_started"], 1)

                threading.Thread(target=_worker, daemon=True).start()
                self._send_json(HTTPStatus.OK, initial)
                return

            rm = _RUN_ACTION_RE.match(path)
            if rm:
                job_id, action = rm.group(1), rm.group(2)
                with jobs_lock:
                    rec = run_jobs.get(job_id)
                    if rec is None:
                        self._send_json(HTTPStatus.NOT_FOUND, {"error": f"Unknown run job: {job_id}"})
                        return
                    controller: RunController = rec["_controller"]
                    done_nodes = {nid for nid, st in rec["node_states"].items() if st == "done"}

                if action == "pause":
                    controller.request_pause()
                    with jobs_lock:
                        rec = run_jobs[job_id]
                        if rec["state"] == "running":
                            rec["pause_requested"] = True
                        snap = _public_snapshot(rec)
                    self._send_json(HTTPStatus.OK, snap)
                    return

                if action == "resume":
                    updated_preset = body.get("preset")
                    if updated_preset is not None:
                        try:
                            new_order = validate_graph(updated_preset, registry)
                        except (ManifestValidationError, GraphValidationError, RegistryError) as exc:
                            self._send_json(HTTPStatus.BAD_REQUEST, {"error": str(exc)})
                            return
                        new_ids = {n["id"] for n in updated_preset["nodes"]}
                        missing_done = done_nodes - new_ids
                        if missing_done:
                            self._send_json(
                                HTTPStatus.BAD_REQUEST,
                                {"error": f"Cannot remove completed node(s) while paused: {sorted(missing_done)}"},
                            )
                            return
                        with jobs_lock:
                            rec = run_jobs[job_id]
                            prev_order = rec["execution_order"]
                            merged_order = [n for n in prev_order if n in done_nodes] + [
                                n for n in new_order if n not in done_nodes
                            ]
                            rec["execution_order"] = merged_order
                            rec["total_steps"] = len(merged_order)
                            rec["node_states"] = {
                                n: ("done" if n in done_nodes else "queued")
                                for n in merged_order
                            }
                    with jobs_lock:
                        rec = run_jobs[job_id]
                        rec["pause_requested"] = False
                        if rec["state"] == "paused":
                            rec["state"] = "running"
                            rec["message"] = "Resuming pipeline..."
                        snap = _public_snapshot(rec)
                    controller.resume(updated_preset)
                    self._send_json(HTTPStatus.OK, snap)
                    return

                if action == "cancel":
                    controller.request_cancel()
                    with jobs_lock:
                        rec = run_jobs[job_id]
                        rec["pause_requested"] = False
                        if rec["state"] in ("running", "paused"):
                            rec["message"] = "Stopping pipeline..."
                        snap = _public_snapshot(rec)
                    self._send_json(HTTPStatus.OK, snap)
                    return

            if path == "/api/run":
                preset = body.get("preset", body)
                dry_run = bool(body.get("dry_run", False))
                stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
                run_dir = _active_runs_dir() / stamp
                try:
                    manifest = run_preset(preset, registry, manager, run_dir, dry_run=dry_run)
                except (ManifestValidationError, GraphValidationError, RegistryError, EnvManagerError) as exc:
                    self._send_json(HTTPStatus.BAD_REQUEST, {"error": str(exc)})
                    return
                except ExecutionError as exc:
                    self._send_json(HTTPStatus.INTERNAL_SERVER_ERROR, {"error": str(exc)})
                    return
                self._send_json(HTTPStatus.OK, manifest)
                return

            self._send_json(HTTPStatus.NOT_FOUND, {"error": f"Unknown endpoint: {path}"})

        def _handle_delete(self) -> None:
            path = unquote(urlparse(self.path).path)
            m = _TOOL_ACTION_RE.match(path)
            if m and m.group(2) == "env":
                tool_id = m.group(1)
                manager.remove_local_env(tool_id)
                self._send_json(HTTPStatus.OK, {"tool_id": tool_id, "installed": False})
                return
            self._send_json(HTTPStatus.NOT_FOUND, {"error": f"Unknown endpoint: {path}"})

    return ThreadingHTTPServer((host, port), LocalBiolabHandler)

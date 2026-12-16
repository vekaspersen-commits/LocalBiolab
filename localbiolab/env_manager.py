"""Isolated per-tool Pixi / Micromamba environments and Local vs Online mode state."""

from __future__ import annotations

import json
import re
import shutil
import subprocess
import time
from pathlib import Path
from typing import Any

from localbiolab.hardware import HostHardware, detect_hardware
from localbiolab.registry import ToolPlugin

_WIN_DRIVE_RE = re.compile(r"^([A-Za-z]):[\\/](.*)$")
_WSL_UNC_RE = re.compile(r"^[\\/]{2}wsl(?:\.localhost|\$)[\\/][^\\/]+[\\/](.*)$", re.IGNORECASE)


def normalize_host_path(raw: str, is_wsl2: bool) -> Path:
    """Convert Windows drive or WSL UNC paths to WSL Linux paths when running under WSL2."""
    cleaned = raw.strip().strip('"').strip("'")
    if is_wsl2 or Path("/mnt").is_dir():
        unc = _WSL_UNC_RE.match(cleaned)
        if unc:
            cleaned = "/" + unc.group(1).replace("\\", "/")
        else:
            drv = _WIN_DRIVE_RE.match(cleaned)
            if drv:
                rest = drv.group(2).replace("\\", "/").lstrip("/")
                drive = drv.group(1).lower()
                cleaned = f"/mnt/{drive}/{rest}" if rest else f"/mnt/{drive}"
    return Path(cleaned).expanduser()


class EnvManagerError(RuntimeError):
    """Raised when environment installation, removal, or command wrapping fails."""


_TRANSIENT_NET_MARKERS = (
    "dns error",
    "error resolving dns",
    "failed to lookup address information",
    "temporary failure in name resolution",
    "could not resolve host",
    "name or service not known",
    "try again",
    "connection reset",
    "timed out",
    "502 bad gateway",
    "503 service unavailable",
    "504 gateway timeout",
)
_DNS_NET_MARKERS = (
    "dns error",
    "error resolving dns",
    "failed to lookup address information",
    "temporary failure in name resolution",
    "could not resolve host",
    "name or service not known",
)


def _is_transient_network_error(stderr: str) -> bool:
    low = (stderr or "").lower()
    return any(m in low for m in _TRANSIENT_NET_MARKERS)


def _format_install_error(prefix: str, stderr: str) -> str:
    msg = f"{prefix}: {(stderr or '').strip()}"
    low = (stderr or "").lower()
    if any(m in low for m in _DNS_NET_MARKERS):
        msg += (
            "\n\nHint: DNS lookup failed while contacting conda/PyPI repositories. "
            "Check your internet/VPN connection, or in Windows PowerShell run `wsl --shutdown` and reopen LocalBiolab to refresh WSL2 networking."
        )
    return msg


def _run_with_network_retries(
    cmd: list[str],
    max_attempts: int = 3,
    base_delay_s: float = 2.0,
) -> subprocess.CompletedProcess[str]:
    """Run a package install command and retry briefly on transient DNS/network hiccups."""
    res: subprocess.CompletedProcess[str] | None = None
    for attempt in range(1, max_attempts + 1):
        res = subprocess.run(cmd, shell=False, capture_output=True, text=True)
        if res.returncode == 0 or attempt >= max_attempts or not _is_transient_network_error(res.stderr):
            return res
        time.sleep(base_delay_s * attempt)
    assert res is not None
    return res


class EnvManager:
    """Manages isolated per-tool environments and user-chosen execution modes."""

    def __init__(
        self,
        env_root: Path | None = None,
        state_path: Path | None = None,
        hw: HostHardware | None = None,
    ) -> None:
        base = Path.home() / ".local" / "share" / "localbiolab"
        self.env_root = env_root or (base / "envs")
        self.state_path = state_path or (base / "state.json")
        self.hw = hw or detect_hardware()

    def _load_state(self) -> dict[str, Any]:
        if not self.state_path.is_file():
            return {"modes": {}}
        try:
            data = json.loads(self.state_path.read_text(encoding="utf-8"))
            return data if isinstance(data, dict) else {"modes": {}}
        except (OSError, json.JSONDecodeError):
            return {"modes": {}}

    def _save_state(self, state: dict[str, Any]) -> None:
        self.state_path.parent.mkdir(parents=True, exist_ok=True)
        self.state_path.write_text(json.dumps(state, indent=2), encoding="utf-8")

    def set_tool_mode(self, tool_id: str, mode: str) -> None:
        """Persist user's Local vs Online backend preference for a tool."""
        if mode not in ("local", "online"):
            raise EnvManagerError(f"Invalid mode {mode!r}; expected 'local' or 'online'.")
        state = self._load_state()
        state.setdefault("modes", {})[tool_id] = mode
        self._save_state(state)

    def get_tool_mode(self, plugin: ToolPlugin, requested: str | None = None) -> str:
        """Choose active mode from explicit request, saved preference, or safe default."""
        backends = plugin.backends
        if requested is not None:
            if requested not in backends:
                raise EnvManagerError(
                    f"Tool '{plugin.id}' does not support '{requested}' mode."
                )
            return requested

        saved = self._load_state().get("modes", {}).get(plugin.id)
        if saved in backends:
            return saved

        # Default hybrid heavy-DB tools (>= 10 GB) to online so laptops aren't hit with 300 GB downloads.
        if "local" in backends and "online" in backends:
            db_gb = float(backends["local"]["requirements"]["db_size_gb"])
            return "online" if db_gb >= 10 else "local"
        return "local" if "local" in backends else "online"

    def get_runs_dir(self, default: Path) -> Path:
        """Return configured runs directory or the resolved default."""
        saved = self._load_state().get("runs_dir")
        if isinstance(saved, str) and saved.strip():
            return Path(saved).expanduser()
        return default.resolve()

    def set_runs_dir(self, raw_path: str | None) -> Path | None:
        """Persist custom runs directory (creating it if needed) or clear to default."""
        state = self._load_state()
        if raw_path is None or not raw_path.strip():
            state.pop("runs_dir", None)
            self._save_state(state)
            return None
        target = normalize_host_path(raw_path, self.hw.is_wsl2).resolve()
        target.mkdir(parents=True, exist_ok=True)
        state["runs_dir"] = str(target)
        self._save_state(state)
        return target

    def get_default_cpu_cores(self) -> int | None:
        """Return configured global default CPU core count, or None when per-tool auto defaults apply."""
        raw = self._load_state().get("default_cpu_cores")
        if isinstance(raw, bool) or not isinstance(raw, int) or raw <= 0:
            return None
        return max(1, min(raw, max(1, self.hw.cpu_cores)))

    def set_default_cpu_cores(self, cores: int | None) -> int | None:
        """Persist a predetermined CPU core count (clamped to host cores), or clear to None."""
        state = self._load_state()
        if cores is None or cores <= 0:
            state.pop("default_cpu_cores", None)
            self._save_state(state)
            return None
        clamped = max(1, min(int(cores), max(1, self.hw.cpu_cores)))
        state["default_cpu_cores"] = clamped
        self._save_state(state)
        return clamped

    def get_default_ram_gb(self) -> float | None:
        """Return configured global RAM limit in GB, or None when using host auto RAM."""
        raw = self._load_state().get("default_ram_gb")
        if isinstance(raw, bool) or not isinstance(raw, (int, float)) or raw <= 0:
            return None
        max_ram = max(1.0, float(self.hw.ram_gb))
        return round(max(1.0, min(float(raw), max_ram)), 2)

    def set_default_ram_gb(self, ram_gb: float | None) -> float | None:
        """Persist a global RAM limit in GB (clamped to host RAM), or clear to None."""
        state = self._load_state()
        if ram_gb is None or ram_gb <= 0:
            state.pop("default_ram_gb", None)
            self._save_state(state)
            return None
        max_ram = max(1.0, float(self.hw.ram_gb))
        clamped = round(max(1.0, min(float(ram_gb), max_ram)), 2)
        state["default_ram_gb"] = clamped
        self._save_state(state)
        return clamped

    def tool_env_dir(self, tool_id: str) -> Path:
        return self.env_root / tool_id

    def is_env_installed(self, tool_id: str) -> bool:
        """Return True if an isolated Pixi or Micromamba prefix exists for tool_id."""
        env_dir = self.tool_env_dir(tool_id)
        if self.hw.env_backend == "pixi":
            return (env_dir / ".pixi").is_dir()
        if self.hw.env_backend == "micromamba":
            return (env_dir / "prefix" / "conda-meta").is_dir()
        return (env_dir / ".pixi").is_dir() or (env_dir / "prefix" / "conda-meta").is_dir()

    def _resolve_env_spec(self, env_spec: dict[str, Any]) -> tuple[bool, dict[str, Any]]:
        """Resolve whether CUDA packages should be used on this host and merge dependencies."""
        cuda_deps = env_spec.get("cuda_dependencies") or {}
        use_cuda = bool(env_spec.get("cuda")) or (bool(cuda_deps) and self.hw.gpu_name is not None)
        deps = dict(env_spec["dependencies"])
        if use_cuda and cuda_deps:
            deps.update(cuda_deps)
        return use_cuda, deps

    @staticmethod
    def _format_pixi_dep(pkg: str, spec: str | dict[str, Any]) -> str:
        if isinstance(spec, dict):
            parts = [f'version = "{spec["version"]}"']
            if spec.get("build"):
                parts.append(f'build = "{spec["build"]}"')
            return f'"{pkg}" = {{ {", ".join(parts)} }}'
        return f'"{pkg}" = "{spec}"'

    @staticmethod
    def _format_micromamba_dep(pkg: str, spec: str | dict[str, Any]) -> str:
        if isinstance(spec, dict):
            ver = str(spec["version"]).strip()
            build = str(spec.get("build", "")).strip()
            if build:
                return f"{pkg}[version='{ver}',build='{build}']"
            spec_str = ver
        else:
            spec_str = str(spec).strip()
        if spec_str == "*":
            return pkg
        if spec_str.startswith(("=", ">", "<")):
            return f"{pkg}{spec_str}"
        return f"{pkg}={spec_str}"

    def render_pixi_toml(self, plugin: ToolPlugin) -> str:
        """Render a Pixi workspace manifest for a tool's local backend."""
        if "local" not in plugin.backends:
            raise EnvManagerError(f"Tool '{plugin.id}' has no local backend.")
        env_spec = plugin.backends["local"]["env"]
        use_cuda, deps = self._resolve_env_spec(env_spec)
        channels = ", ".join(f'"{c}"' for c in env_spec["channels"])
        platforms = env_spec.get("platforms") or ["linux-64"]
        if use_cuda:
            plat_str = ", ".join(
                f'{{ name = "cuda-{p}", subdir = "{p}", cuda = "12.0" }}' for p in platforms
            )
        else:
            plat_str = ", ".join(f'"{p}"' for p in platforms)
        lines = [
            "[workspace]",
            f'name = "localbiolab-{plugin.id}"',
            f"channels = [{channels}]",
            f"platforms = [{plat_str}]",
            "",
            "[dependencies]",
        ]
        for pkg, spec in deps.items():
            lines.append(self._format_pixi_dep(pkg, spec))
        pypi_deps = env_spec.get("pypi_dependencies") or {}
        if pypi_deps:
            lines.append("")
            lines.append("[pypi-dependencies]")
            for pkg, ver in pypi_deps.items():
                lines.append(f'"{pkg}" = "{ver}"')
        return "\n".join(lines) + "\n"

    def install_local_env(self, plugin: ToolPlugin, dry_run: bool = False) -> list[str]:
        """Create/sync the isolated Pixi or Micromamba environment for a local tool."""
        if "local" not in plugin.backends:
            raise EnvManagerError(f"Tool '{plugin.id}' has no local backend.")
        if not self.hw.env_backend or not self.hw.env_binary:
            raise EnvManagerError(
                "Neither 'pixi' nor 'micromamba' was found. Install Pixi or Micromamba first."
            )

        env_dir = self.tool_env_dir(plugin.id)
        env_dir.mkdir(parents=True, exist_ok=True)
        env_spec = plugin.backends["local"]["env"]
        _, resolved_deps = self._resolve_env_spec(env_spec)
        pypi_deps = env_spec.get("pypi_dependencies") or {}

        if self.hw.env_backend == "pixi":
            manifest = env_dir / "pixi.toml"
            manifest.write_text(self.render_pixi_toml(plugin), encoding="utf-8")
            cmd = [self.hw.env_binary, "install", "--manifest-path", str(manifest)]
        else:
            prefix = env_dir / "prefix"
            cmd = [self.hw.env_binary, "create", "-y", "-p", str(prefix), "--override-channels"]
            for channel in env_spec["channels"]:
                cmd.extend(["-c", channel])
            deps = dict(resolved_deps)
            if pypi_deps and "pip" not in deps:
                deps["pip"] = "*"
            for pkg, spec in deps.items():
                cmd.append(self._format_micromamba_dep(pkg, spec))

        if not dry_run:
            res = _run_with_network_retries(cmd)
            if res.returncode != 0:
                raise EnvManagerError(
                    _format_install_error(
                        f"Failed installing environment for '{plugin.id}'",
                        res.stderr,
                    )
                )
            if self.hw.env_backend == "micromamba" and pypi_deps:
                prefix = env_dir / "prefix"
                pip_specs: list[str] = []
                for pkg, ver in pypi_deps.items():
                    v = str(ver).strip()
                    if v in ("", "*"):
                        pip_specs.append(pkg)
                    elif v.startswith(("=", ">", "<", "~", "!")):
                        pip_specs.append(f"{pkg}{v}")
                    else:
                        pip_specs.append(f"{pkg}=={v}")
                pip_cmd = [
                    self.hw.env_binary,
                    "run",
                    "-p",
                    str(prefix),
                    "python",
                    "-m",
                    "pip",
                    "install",
                    "--no-input",
                    *pip_specs,
                ]
                pip_res = _run_with_network_retries(pip_cmd)
                if pip_res.returncode != 0:
                    raise EnvManagerError(
                        _format_install_error(
                            f"Failed installing PyPI packages for '{plugin.id}'",
                            pip_res.stderr,
                        )
                    )
        return cmd

    def remove_local_env(self, tool_id: str) -> None:
        """Delete only the specified tool's isolated environment directory."""
        env_dir = self.tool_env_dir(tool_id)
        if env_dir.exists():
            shutil.rmtree(env_dir)

    def build_run_command(self, plugin: ToolPlugin, cmd: list[str]) -> list[str]:
        """Wrap an argv command to execute inside the tool's isolated environment."""
        if not self.hw.env_backend or not self.hw.env_binary:
            raise EnvManagerError(
                "Neither 'pixi' nor 'micromamba' was found. Install Pixi or Micromamba first."
            )
        env_dir = self.tool_env_dir(plugin.id)
        if self.hw.env_backend == "pixi":
            manifest = env_dir / "pixi.toml"
            return [self.hw.env_binary, "run", "--manifest-path", str(manifest), "--", *cmd]
        prefix = env_dir / "prefix"
        return [self.hw.env_binary, "run", "-p", str(prefix), *cmd]

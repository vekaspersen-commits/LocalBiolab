"""Topological DAG execution engine for Local (Pixi/Micromamba) and Online tools."""

from __future__ import annotations

import copy
import importlib.util
import json
import os
import re
import signal
import subprocess
import threading
import time
from pathlib import Path
from typing import Any, Callable

from localbiolab.compiler import merge_node_params, parse_extra_args, validate_graph
from localbiolab.env_manager import EnvManager
from localbiolab.hardware import check_requirements, clamp_cpu_cores
from localbiolab.registry import ToolPlugin, ToolRegistry, resolve_port_type

_PLACEHOLDER_RE = re.compile(r"\{([a-zA-Z0-9_.]+)\}")
_DYNAMIC_TYPE_EXT = {
    "sequence.protein.fasta": ".fasta",
    "sequence.dna.fasta": ".fasta",
    "sequence.any.fasta": ".fasta",
    "sequence.genbank": ".gbk",
    "reads.fastq": ".fastq",
    "reads.sam": ".sam",
    "reads.bam": ".bam",
    "variants.vcf": ".vcf",
    "alignment.msa.fasta": ".fasta",
    "alignment.stockholm": ".sto",
    "structure.mmcif": ".cif",
    "structure.pdb": ".pdb",
    "structure.pdbqt": ".pdbqt",
    "ligand.sdf": ".sdf",
    "ligand.mol2": ".mol2",
    "ligand.pdbqt": ".pdbqt",
    "docking.grid_fld": ".fld",
    "md.ligand_bundle": ".tar.gz",
    "md.system_bundle": ".tar.gz",
    "md.trajectory_bundle": ".tar.gz",
    "profile.hmm": ".hmm",
    "table.tsv": ".tsv",
    "table.csv": ".csv",
    "report.json": ".json",
    "report.html": ".html",
    "image.png": ".png",
}


class ExecutionError(RuntimeError):
    """Raised when a local command or online adapter fails at runtime."""


class RunCancelledError(ExecutionError):
    """Raised when the user cancels/stops an active pipeline run."""


def _terminate_process_group(proc: subprocess.Popen[str]) -> None:
    """Terminate an active tool subprocess and its child process group cleanly, escalating to kill."""
    if proc.poll() is not None:
        return
    if os.name != "nt":
        try:
            os.killpg(proc.pid, signal.SIGTERM)
        except (ProcessLookupError, PermissionError, OSError):
            try:
                proc.terminate()
            except OSError:
                return
    else:
        try:
            proc.terminate()
        except OSError:
            return

    def _force_kill_after_grace() -> None:
        try:
            proc.wait(timeout=1.5)
        except subprocess.TimeoutExpired:
            if os.name != "nt":
                try:
                    os.killpg(proc.pid, signal.SIGKILL)
                    return
                except (ProcessLookupError, PermissionError, OSError):
                    pass
            try:
                proc.kill()
            except OSError:
                pass

    threading.Thread(target=_force_kill_after_grace, daemon=True).start()


class RunController:
    """Thread-safe pause, resume (with updated downstream preset), and cancel controller."""

    def __init__(self) -> None:
        self._lock = threading.Lock()
        self._resume_event = threading.Event()
        self._pause_requested = False
        self._cancel_requested = False
        self._updated_preset: dict[str, Any] | None = None
        self._active_proc: subprocess.Popen[str] | None = None

    @property
    def pause_requested(self) -> bool:
        with self._lock:
            return self._pause_requested

    @property
    def cancel_requested(self) -> bool:
        with self._lock:
            return self._cancel_requested

    def request_pause(self) -> None:
        with self._lock:
            self._pause_requested = True

    def resume(self, updated_preset: dict[str, Any] | None = None) -> None:
        with self._lock:
            self._pause_requested = False
            self._updated_preset = copy.deepcopy(updated_preset) if updated_preset is not None else None
            self._resume_event.set()

    def register_process(self, proc: subprocess.Popen[str]) -> bool:
        """Track active child process; returns False and terminates it if cancel was already requested."""
        with self._lock:
            if self._cancel_requested:
                already_cancelled = True
            else:
                self._active_proc = proc
                already_cancelled = False
        if already_cancelled:
            _terminate_process_group(proc)
            return False
        return True

    def unregister_process(self, proc: subprocess.Popen[str]) -> None:
        with self._lock:
            if self._active_proc is proc:
                self._active_proc = None

    def request_cancel(self) -> None:
        with self._lock:
            self._cancel_requested = True
            self._pause_requested = False
            self._resume_event.set()
            proc = self._active_proc
        if proc is not None:
            _terminate_process_group(proc)

    def prepare_pause(self) -> None:
        with self._lock:
            if not self._cancel_requested:
                self._resume_event.clear()

    def wait_while_paused(self) -> tuple[bool, dict[str, Any] | None]:
        """Block until resumed or cancelled; return (cancelled, updated_preset)."""
        with self._lock:
            if self._cancel_requested:
                return True, None
        self._resume_event.wait()
        with self._lock:
            updated = self._updated_preset
            self._updated_preset = None
            return self._cancel_requested, updated


def render_command(
    template: list[str],
    inputs: dict[str, Path],
    outputs: dict[str, Path],
    params: dict[str, Any],
    cpu_cores: int,
    tool_dir: Path,
    optional_inputs: set[str] | None = None,
) -> list[str]:
    """Substitute typed paths, params, and cpu_cores into an argv token list without shell parsing."""

    def _lookup(token_key: str) -> str:
        if token_key == "resources.cpu_cores":
            return str(cpu_cores)
        if token_key == "tool_dir":
            return str(tool_dir)
        group, _, key = token_key.partition(".")
        if group == "inputs":
            if key in inputs:
                return str(inputs[key])
            if optional_inputs and key in optional_inputs:
                return ""
        if group == "outputs" and key in outputs:
            return str(outputs[key])
        if group == "params" and key in params:
            return str(params[key])
        raise ExecutionError(f"Unresolved template placeholder '{{{token_key}}}'.")

    return [_PLACEHOLDER_RE.sub(lambda m: _lookup(m.group(1)), part) for part in template]


def _default_output_paths(
    plugin: ToolPlugin,
    work_dir: Path,
    params: dict[str, Any] | None = None,
) -> dict[str, Path]:
    paths: dict[str, Path] = {}
    for port in plugin.ports["outputs"]:
        fname = port.get("filename") or f"{port['name']}.out"
        if "type_from_param" in port:
            resolved_type = resolve_port_type(port, params)
            ext = _DYNAMIC_TYPE_EXT.get(resolved_type)
            if ext:
                fname = f"{Path(fname).stem}{ext}"
        paths[port["name"]] = work_dir / fname
    return paths


def _load_online_adapter(adapter_path: Path):
    spec = importlib.util.spec_from_file_location(f"localbiolab_adapter_{adapter_path.stem}", adapter_path)
    if spec is None or spec.loader is None:
        raise ExecutionError(f"Cannot load online adapter: {adapter_path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    if not hasattr(module, "run"):
        raise ExecutionError(f"Online adapter {adapter_path} must define a run(...) function.")
    return module


def execute_node(
    plugin: ToolPlugin,
    mode: str,
    inputs: dict[str, Path],
    outputs: dict[str, Path],
    params: dict[str, Any],
    cpu_cores: int,
    env_manager: EnvManager,
    work_dir: Path,
    dry_run: bool = False,
    on_detail: Callable[[str], None] | None = None,
    controller: RunController | None = None,
    extra_args: str | None = None,
) -> dict[str, Any]:
    """Execute a single tool node in local or online mode and verify declared outputs."""
    if controller is not None and controller.cancel_requested:
        raise RunCancelledError("Pipeline stopped by user.")
    work_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.monotonic()

    if mode == "local":
        local_cfg = plugin.backends["local"]
        optional_inputs = {p["name"] for p in plugin.ports["inputs"] if not p["required"]}
        try:
            extra_tokens = parse_extra_args(extra_args)
        except ValueError as exc:
            raise ExecutionError(
                f"Invalid extra_args for tool '{plugin.id}': {exc}"
            ) from exc
        raw_cmd = render_command(
            local_cfg["command"],
            inputs=inputs,
            outputs=outputs,
            params=params,
            cpu_cores=cpu_cores,
            tool_dir=plugin.directory,
            optional_inputs=optional_inputs,
        )
        if extra_tokens:
            raw_cmd = [*raw_cmd, *extra_tokens]
        wrapped_cmd = (
            raw_cmd if dry_run else env_manager.build_run_command(plugin, raw_cmd)
        )
        if dry_run:
            rep: dict[str, Any] = {
                "mode": "local",
                "tool_version": plugin.version,
                "command": wrapped_cmd,
                "cpu_cores": cpu_cores,
                "duration_s": 0.0,
                "dry_run": True,
            }
            if extra_tokens:
                rep["extra_args"] = extra_tokens
            return rep
        if on_detail is not None:
            on_detail(f"Running {plugin.name} ({cpu_cores} core{'s' if cpu_cores != 1 else ''})...")
        child_env = os.environ.copy()
        repo_root_str = str(Path(__file__).resolve().parent.parent)
        existing_py = child_env.get("PYTHONPATH", "")
        child_env["PYTHONPATH"] = (
            f"{repo_root_str}{os.pathsep}{existing_py}" if existing_py else repo_root_str
        )
        child_env["LOCALBIOLAB_CPU_CORES"] = str(cpu_cores)
        max_ram_gb = env_manager.get_default_ram_gb()
        if max_ram_gb is not None:
            child_env["LOCALBIOLAB_MAX_RAM_GB"] = f"{max_ram_gb:.2f}"
        if extra_args and str(extra_args).strip():
            child_env["LOCALBIOLAB_EXTRA_ARGS"] = str(extra_args).strip()
        proc = subprocess.Popen(
            wrapped_cmd,
            shell=False,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            env=child_env,
            start_new_session=(os.name != "nt"),
        )
        if controller is not None and not controller.register_process(proc):
            try:
                proc.communicate(timeout=2.0)
            except subprocess.TimeoutExpired:
                proc.kill()
                proc.communicate()
            raise RunCancelledError("Pipeline stopped by user.")
        try:
            stdout_text, stderr_text = proc.communicate()
        finally:
            if controller is not None:
                controller.unregister_process(proc)
        if controller is not None and controller.cancel_requested:
            raise RunCancelledError("Pipeline stopped by user.")
        if proc.returncode != 0:
            raise ExecutionError(
                f"Tool '{plugin.id}' failed (exit {proc.returncode}): {stderr_text.strip()}"
            )
        stdout_to = local_cfg.get("stdout_to")
        if stdout_to:
            outputs[stdout_to].write_text(stdout_text, encoding="utf-8")
        record: dict[str, Any] = {
            "mode": "local",
            "tool_version": plugin.version,
            "command": wrapped_cmd,
            "cpu_cores": cpu_cores,
            "duration_s": round(time.monotonic() - t0, 3),
        }
        if extra_tokens:
            record["extra_args"] = extra_tokens
    elif mode == "online":
        online_cfg = plugin.backends["online"]
        adapter_path = (plugin.directory / online_cfg["adapter"]).resolve()
        if dry_run:
            return {
                "mode": "online",
                "tool_version": plugin.version,
                "provider": online_cfg["provider"],
                "adapter": str(adapter_path),
                "duration_s": 0.0,
                "dry_run": True,
            }
        module = _load_online_adapter(adapter_path)
        try:
            adapter_meta = module.run(
                inputs=inputs,
                outputs=outputs,
                params=params,
                context={
                    "work_dir": work_dir,
                    "tool_id": plugin.id,
                    "progress": on_detail,
                    "is_cancelled": (lambda: bool(controller and controller.cancel_requested)),
                },
            )
        except RunCancelledError:
            raise
        except ExecutionError as exc:
            if controller is not None and controller.cancel_requested:
                raise RunCancelledError("Pipeline stopped by user.") from exc
            raise
        except Exception as exc:
            if controller is not None and controller.cancel_requested:
                raise RunCancelledError("Pipeline stopped by user.") from exc
            raise ExecutionError(f"Tool '{plugin.id}' failed: {exc}") from exc
        if controller is not None and controller.cancel_requested:
            raise RunCancelledError("Pipeline stopped by user.")
        record = {
            "mode": "online",
            "tool_version": plugin.version,
            "provider": online_cfg["provider"],
            "details": adapter_meta,
            "duration_s": round(time.monotonic() - t0, 3),
        }
    else:
        raise ExecutionError(f"Unsupported backend mode '{mode}'.")

    for port in plugin.ports["outputs"]:
        out_path = outputs[port["name"]]
        if port["required"] and not out_path.is_file():
            raise ExecutionError(
                f"Tool '{plugin.id}' did not produce required output '{port['name']}' at {out_path}."
            )
    return record


def run_preset(
    preset: dict[str, Any],
    registry: ToolRegistry,
    env_manager: EnvManager,
    run_dir: Path,
    initial_inputs: dict[str, dict[str, str | Path]] | None = None,
    dry_run: bool = False,
    on_progress: Callable[[dict[str, Any]], None] | None = None,
    controller: RunController | None = None,
) -> dict[str, Any]:
    """Validate and execute a full pipeline preset in topological order."""
    current_preset = copy.deepcopy(preset)
    order = validate_graph(current_preset, registry)
    run_dir.mkdir(parents=True, exist_ok=True)
    nodes_by_id = {n["id"]: n for n in current_preset["nodes"]}

    # Index incoming edges: dst_node -> {dst_port: (src_node, src_port)}
    incoming: dict[str, dict[str, tuple[str, str]]] = {nid: {} for nid in nodes_by_id}
    for edge in current_preset["edges"]:
        incoming[edge["to_node"]][edge["to_port"]] = (edge["from_node"], edge["from_port"])

    node_outputs: dict[str, dict[str, Path]] = {}
    node_reports: dict[str, Any] = {}
    warnings_all: dict[str, list[str]] = {}
    node_states = {nid: "queued" for nid in order}
    completed_nodes: set[str] = set()
    total = len(order)
    completed = 0

    def _emit(
        state: str,
        step: int,
        nid: str | None,
        tool_name: str | None,
        message: str,
        detail: str = "",
        error: str | None = None,
        pause_requested: bool | None = None,
    ) -> None:
        if on_progress is None:
            return
        payload: dict[str, Any] = {
            "state": state,
            "total_steps": total,
            "completed_steps": completed,
            "current_step": step,
            "current_node": nid,
            "current_tool": tool_name,
            "message": message,
            "detail": detail,
            "node_states": dict(node_states),
            "error": error,
        }
        if pause_requested is not None:
            payload["pause_requested"] = pause_requested
        on_progress(payload)

    def _write_manifest(status: str) -> dict[str, Any]:
        manifest = {
            "pipeline": current_preset["metadata"]["name"],
            "status": status,
            "dry_run": dry_run,
            "execution_order": list(order),
            "warnings": dict(warnings_all),
            "nodes": dict(node_reports),
            "outputs": {k: {p: str(v) for p, v in outs.items()} for k, outs in node_outputs.items()},
        }
        (run_dir / "run_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
        return manifest

    _emit("running", 0, None, None, f"Validated {total} step(s); starting...")

    idx = 0
    while idx < len(order):
        if controller is not None and controller.cancel_requested:
            for rem in order[idx:]:
                if node_states.get(rem) == "queued":
                    node_states[rem] = "cancelled"
            manifest = _write_manifest("cancelled")
            _emit("cancelled", completed, None, None, f"Pipeline cancelled after {completed}/{total} step(s).")
            return manifest

        nid = order[idx]
        if nid in completed_nodes:
            idx += 1
            continue

        node = nodes_by_id[nid]
        plugin = registry.get(node["tool_id"])
        mode = env_manager.get_tool_mode(plugin, requested=node.get("mode"))
        reqs = plugin.backends[mode]["requirements"]
        warnings = check_requirements(reqs, env_manager.hw, mode)
        if warnings:
            warnings_all[nid] = warnings

        params = merge_node_params(plugin, node.get("parameters"))
        cpu_cores = clamp_cpu_cores(node.get("cpu_cores"), reqs, env_manager.hw)

        resolved_inputs: dict[str, Path] = {}
        static_inputs = {**(node.get("inputs") or {}), **((initial_inputs or {}).get(nid) or {})}
        for port_name, raw_path in static_inputs.items():
            resolved_inputs[port_name] = Path(raw_path)
        for dst_port, (src_node, src_port) in incoming[nid].items():
            resolved_inputs[dst_port] = node_outputs[src_node][src_port]

        step_num = completed + 1
        step_msg = f"Step {step_num}/{total}: {plugin.name} ({mode})"
        node_states[nid] = "running"
        _emit("running", step_num, nid, plugin.name, step_msg)

        work_dir = run_dir / nid
        outputs = _default_output_paths(plugin, work_dir, params)
        node_outputs[nid] = outputs

        def _detail_cb(detail: str, _s: int = step_num, _n: str = nid, _t: str = plugin.name, _m: str = step_msg) -> None:
            _emit("running", _s, _n, _t, _m, detail=detail)

        try:
            node_reports[nid] = execute_node(
                plugin=plugin,
                mode=mode,
                inputs=resolved_inputs,
                outputs=outputs,
                params=params,
                cpu_cores=cpu_cores,
                env_manager=env_manager,
                work_dir=work_dir,
                dry_run=dry_run,
                on_detail=_detail_cb if on_progress is not None else None,
                controller=controller,
                extra_args=node.get("extra_args"),
            )
        except RunCancelledError:
            node_states[nid] = "cancelled"
            for rem in order[idx + 1 :]:
                if node_states.get(rem) == "queued":
                    node_states[rem] = "cancelled"
            manifest = _write_manifest("cancelled")
            _emit("cancelled", completed, None, None, f"Pipeline stopped after {completed}/{total} step(s).")
            return manifest
        except Exception as exc:
            node_states[nid] = "failed"
            _write_manifest("failed")
            _emit("failed", step_num, nid, plugin.name, f"Failed at {plugin.name}", detail=str(exc), error=str(exc))
            raise

        node_states[nid] = "done"
        completed_nodes.add(nid)
        completed += 1
        _write_manifest("running")
        _emit("running", step_num, nid, plugin.name, f"Completed {step_num}/{total}: {plugin.name}")

        if controller is not None and controller.cancel_requested:
            for rem in order[idx + 1 :]:
                if node_states.get(rem) == "queued":
                    node_states[rem] = "cancelled"
            manifest = _write_manifest("cancelled")
            _emit("cancelled", completed, None, None, f"Pipeline cancelled after {completed}/{total} step(s).")
            return manifest

        has_remaining = (idx + 1) < len(order)
        should_pause = has_remaining and (
            bool(node.get("pause_after"))
            or (controller is not None and controller.pause_requested)
        )
        if should_pause and controller is not None:
            reason = (
                f"Paused at breakpoint after {plugin.name}"
                if node.get("pause_after")
                else f"Paused after {plugin.name}"
            )
            controller.prepare_pause()
            _write_manifest("paused")
            _emit(
                "paused",
                completed,
                nid,
                plugin.name,
                reason,
                detail="Inspect intermediate results or modify queued downstream nodes, then click Resume.",
                pause_requested=False,
            )
            cancelled, updated_preset = controller.wait_while_paused()
            if cancelled:
                for rem in order[idx + 1 :]:
                    if node_states.get(rem) == "queued":
                        node_states[rem] = "cancelled"
                manifest = _write_manifest("cancelled")
                _emit("cancelled", completed, None, None, f"Pipeline cancelled after {completed}/{total} step(s).")
                return manifest
            if updated_preset is not None:
                new_order = validate_graph(updated_preset, registry)
                new_nodes_by_id = {n["id"]: n for n in updated_preset["nodes"]}
                missing_done = completed_nodes - set(new_nodes_by_id)
                if missing_done:
                    raise ExecutionError(
                        f"Cannot remove already-completed node(s) while paused: {sorted(missing_done)}"
                    )
                new_incoming: dict[str, dict[str, tuple[str, str]]] = {k: {} for k in new_nodes_by_id}
                for edge in updated_preset["edges"]:
                    new_incoming[edge["to_node"]][edge["to_port"]] = (edge["from_node"], edge["from_port"])
                current_preset = copy.deepcopy(updated_preset)
                nodes_by_id = new_nodes_by_id
                incoming = new_incoming
                order = [n for n in order if n in completed_nodes] + [
                    n for n in new_order if n not in completed_nodes
                ]
                total = len(order)
                node_states = {
                    n: ("done" if n in completed_nodes else "queued")
                    for n in order
                }
            _emit("running", completed, nid, plugin.name, "Resuming pipeline...", pause_requested=False)

        idx += 1

    _emit(
        "completed",
        total,
        None,
        None,
        f"Dry run verified {total} steps." if dry_run else f"Pipeline completed ({total} steps).",
    )
    return _write_manifest("completed")

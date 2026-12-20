"""Command-line interface for LocalBiolab core operations."""

from __future__ import annotations

import argparse
from pathlib import Path

from localbiolab.compiler import compile_script, load_preset, validate_graph
from localbiolab.env_manager import EnvManager
from localbiolab.hardware import detect_hardware
from localbiolab.registry import ToolRegistry
from localbiolab.runner import run_preset
from localbiolab.server import create_server


def _default_tools_dir() -> Path:
    cwd_tools = Path.cwd() / "tools"
    if cwd_tools.is_dir():
        return cwd_tools
    return Path(__file__).resolve().parent.parent / "tools"


def _default_presets_dir() -> Path:
    cwd_presets = Path.cwd() / "presets"
    if cwd_presets.is_dir():
        return cwd_presets
    return Path(__file__).resolve().parent.parent / "presets"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="localbiolab", description="LocalBiolab pipeline core CLI.")
    parser.add_argument("--tools-dir", type=Path, default=_default_tools_dir())
    sub = parser.add_subparsers(dest="command", required=True)

    sub.add_parser("hardware", help="Inspect detected CPU cores, RAM, disk, GPU, and WSL2/env tools.")
    sub.add_parser("tools", help="List discovered modular tool plugins.")

    p_inst = sub.add_parser("install", help="Install isolated Pixi/Micromamba environments for one or more local tools.")
    p_inst.add_argument("targets", nargs="*", help="One or more tool IDs (or '--all-local')")
    p_inst.add_argument("--all-local", action="store_true", help="Install all local tools (excluding >=10 GB DB tools unless --include-heavy-db).")
    p_inst.add_argument("--category", action="append", default=[], help="Install all local tools in the given category (repeatable).")
    p_inst.add_argument("--include-heavy-db", action="store_true", help="Include tools requiring >=10 GB local databases during batch install.")
    p_inst.add_argument("--reinstall", action="store_true", help="Reinstall environments even if already present.")

    p_uninst = sub.add_parser("uninstall", help="Remove a tool's isolated environment.")
    p_uninst.add_argument("tool_id")

    p_mode = sub.add_parser("mode", help="Set preferred backend mode (local or online) for a tool.")
    p_mode.add_argument("tool_id")
    p_mode.add_argument("mode", choices=["local", "online"])

    p_val = sub.add_parser("validate", help="Validate a .localbiolab.yaml preset.")
    p_val.add_argument("preset", type=Path)

    p_comp = sub.add_parser("compile", help="Compile a preset into a standalone Python script.")
    p_comp.add_argument("preset", type=Path)
    p_comp.add_argument("-o", "--output", type=Path, default=None)

    p_run = sub.add_parser("run", help="Run (or dry-run) a preset pipeline.")
    p_run.add_argument("preset", type=Path)
    p_run.add_argument("--run-dir", type=Path, default=Path("runs/latest"))
    p_run.add_argument("--dry-run", action="store_true")

    p_srv = sub.add_parser("serve", help="Start the local HTTP API server for the desktop GUI.")
    p_srv.add_argument("--host", default="127.0.0.1")
    p_srv.add_argument("--port", type=int, default=8765)
    p_srv.add_argument("--presets-dir", type=Path, default=_default_presets_dir())
    p_srv.add_argument("--runs-dir", type=Path, default=Path("runs"))

    args = parser.parse_args(argv)

    if args.command == "hardware":
        hw = detect_hardware()
        print(
            f"OS={hw.os_name} (WSL2={hw.is_wsl2}) | CPU={hw.cpu_cores} cores | "
            f"RAM={hw.ram_gb} GB | FreeDisk={hw.free_disk_gb} GB | "
            f"GPU={hw.gpu_name or 'none'} ({hw.gpu_vram_gb} GB VRAM) | "
            f"Env={hw.env_backend or 'none'}"
        )
        if hw.ram_note:
            print(f"Note: {hw.ram_note}")
        return 0

    if args.command == "serve":
        env_manager = EnvManager(defer_gpu=True)
        srv = create_server(
            tools_dir=args.tools_dir,
            presets_dir=args.presets_dir,
            runs_dir=args.runs_dir,
            host=args.host,
            port=args.port,
            env_manager=env_manager,
        )
        print(f"LocalBiolab API listening on http://{args.host}:{args.port}")
        try:
            srv.serve_forever()
        except KeyboardInterrupt:
            pass
        finally:
            srv.server_close()
        return 0

    registry = ToolRegistry.discover([args.tools_dir])
    env_manager = EnvManager()

    if args.command == "tools":
        for tool in registry.list_tools():
            modes = "/".join(tool.modes)
            status = ""
            if "local" in tool.backends:
                status = " [installed]" if env_manager.is_env_installed(tool.id) else " [not installed]"
            print(f"- {tool.id} ({tool.name} v{tool.version}) [{modes}]{status} — {tool.description['summary']}")
        return 0

    if args.command == "install":
        explicit_ids = [t for t in args.targets if t != "--all-local"]
        want_all = args.all_local or ("--all-local" in args.targets)
        want_cats = {c.strip() for c in args.category if c.strip()}

        selected: list = []
        seen_ids: set[str] = set()

        def _add_plugin(plugin) -> None:
            if plugin.id not in seen_ids and "local" in plugin.backends:
                seen_ids.add(plugin.id)
                selected.append(plugin)

        if want_all:
            for t in registry.list_tools():
                if "local" not in t.backends:
                    continue
                db_gb = float(t.backends["local"]["requirements"]["db_size_gb"])
                if not args.include_heavy_db and db_gb >= 10:
                    continue
                if env_manager.get_tool_mode(t) == "local" or args.include_heavy_db:
                    _add_plugin(t)

        if want_cats:
            for t in registry.list_tools():
                if t.category in want_cats and "local" in t.backends:
                    db_gb = float(t.backends["local"]["requirements"]["db_size_gb"])
                    if args.include_heavy_db or db_gb < 10:
                        _add_plugin(t)

        for tid in explicit_ids:
            plugin = registry.get(tid)
            if "local" not in plugin.backends:
                raise SystemExit(f"Tool '{tid}' has no local backend.")
            _add_plugin(plugin)

        if not selected and not want_all and not want_cats and not explicit_ids:
            raise SystemExit("Specify one or more tool IDs, --category <name>, or --all-local.")

        total = len(selected)
        is_batch = total > 1 or want_all or bool(want_cats)
        for idx, plugin in enumerate(selected, start=1):
            if is_batch and not args.reinstall and env_manager.is_env_installed(plugin.id):
                print(f"[{idx}/{total}] Already installed {plugin.id}", flush=True)
                continue
            print(f"[{idx}/{total}] Installing {plugin.id}...", flush=True)
            env_manager.install_local_env(plugin)
            print(
                f"[{idx}/{total}] Installed {plugin.id} -> {env_manager.tool_env_dir(plugin.id)}",
                flush=True,
            )
        return 0

    if args.command == "uninstall":
        env_manager.remove_local_env(args.tool_id)
        print(f"Removed environment for {args.tool_id}")
        return 0

    if args.command == "mode":
        plugin = registry.get(args.tool_id)
        if args.mode not in plugin.backends:
            raise SystemExit(f"Tool '{args.tool_id}' does not support mode '{args.mode}'.")
        env_manager.set_tool_mode(args.tool_id, args.mode)
        print(f"Set {args.tool_id} mode to {args.mode}")
        return 0

    preset = load_preset(args.preset)

    if args.command == "validate":
        order = validate_graph(preset, registry)
        print(f"Preset valid. Execution order: {' -> '.join(order)}")
        return 0

    if args.command == "compile":
        script = compile_script(preset, registry, output_path=args.output)
        if args.output:
            print(f"Compiled script written to {args.output}")
        else:
            print(script)
        return 0

    if args.command == "run":
        manifest = run_preset(preset, registry, env_manager, args.run_dir, dry_run=args.dry_run)
        print(
            f"Run complete (dry_run={manifest['dry_run']}). "
            f"Order: {' -> '.join(manifest['execution_order'])}"
        )
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())

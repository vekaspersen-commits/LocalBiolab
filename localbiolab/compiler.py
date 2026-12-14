"""Preset loader, DAG port-compatibility validator, and standalone script compiler."""

from __future__ import annotations

from collections import deque
from pathlib import Path
from typing import Any

import yaml

from localbiolab.registry import ToolPlugin, ToolRegistry, resolve_port_type
from localbiolab.schema import ManifestValidationError, validate_preset
from localbiolab.types import is_compatible

_YAML_LOADER = getattr(yaml, "CSafeLoader", yaml.SafeLoader)


class GraphValidationError(ValueError):
    """Raised when a pipeline preset has unknown nodes, bad wiring, or cycles."""


def merge_node_params(plugin: ToolPlugin, raw_params: dict[str, Any] | None) -> dict[str, Any]:
    """Merge user-supplied node parameters with tool manifest defaults."""
    merged = plugin.default_params()
    if raw_params:
        known = {p["name"] for p in plugin.parameters}
        unknown = set(raw_params) - known
        if unknown:
            raise GraphValidationError(
                f"Tool '{plugin.id}' received unknown parameter(s): {sorted(unknown)}"
            )
        merged.update(raw_params)
    return merged


def load_preset(path: Path) -> dict[str, Any]:
    """Load and schema-validate a .localbiolab.yaml preset file."""
    raw = yaml.load(path.read_text(encoding="utf-8"), Loader=_YAML_LOADER)
    if not isinstance(raw, dict):
        raise ManifestValidationError(f"Preset {path} must be a YAML mapping.")
    validate_preset(raw)
    return raw


def validate_graph(preset: dict[str, Any], registry: ToolRegistry) -> list[str]:
    """Validate all nodes, edge port compatibility, required inputs, and return topological order."""
    validate_preset(preset)
    nodes_by_id: dict[str, dict[str, Any]] = {}
    plugins_by_id: dict[str, ToolPlugin] = {}
    params_by_id: dict[str, dict[str, Any]] = {}

    for node in preset["nodes"]:
        nid = node["id"]
        if nid in nodes_by_id:
            raise GraphValidationError(f"Duplicate node ID '{nid}'.")
        plugin = registry.get(node["tool_id"])
        mode = node.get("mode")
        if mode and mode not in plugin.backends:
            raise GraphValidationError(
                f"Node '{nid}' requests mode '{mode}', not supported by '{plugin.id}'."
            )
        nodes_by_id[nid] = node
        plugins_by_id[nid] = plugin
        params_by_id[nid] = merge_node_params(plugin, node.get("parameters"))

    adj: dict[str, list[str]] = {nid: [] for nid in nodes_by_id}
    indegree: dict[str, int] = {nid: 0 for nid in nodes_by_id}
    wired_inputs: dict[str, set[str]] = {nid: set() for nid in nodes_by_id}

    for edge in preset["edges"]:
        src_id, src_port_name = edge["from_node"], edge["from_port"]
        dst_id, dst_port_name = edge["to_node"], edge["to_port"]
        if src_id not in nodes_by_id or dst_id not in nodes_by_id:
            raise GraphValidationError(
                f"Edge references missing node: {src_id} -> {dst_id}."
            )
        if src_id == dst_id:
            raise GraphValidationError(f"Self-loop on node '{src_id}' is not allowed.")

        src_port = plugins_by_id[src_id].output_port(src_port_name)
        dst_port = plugins_by_id[dst_id].input_port(dst_port_name)
        src_type = resolve_port_type(src_port, params_by_id[src_id])
        ok, reason = is_compatible(
            src_type,
            dst_port["type"],
            src_port["cardinality"],
            dst_port["cardinality"],
        )
        if not ok:
            raise GraphValidationError(
                f"Invalid edge {src_id}.{src_port_name} -> {dst_id}.{dst_port_name}: {reason}"
            )
        adj[src_id].append(dst_id)
        indegree[dst_id] += 1
        wired_inputs[dst_id].add(dst_port_name)

    for nid, node in nodes_by_id.items():
        provided = set((node.get("inputs") or {}).keys()) | wired_inputs[nid]
        for port in plugins_by_id[nid].ports["inputs"]:
            if port["required"] and port["name"] not in provided:
                raise GraphValidationError(
                    f"Node '{nid}' ({plugins_by_id[nid].id}) is missing required input '{port['name']}'."
                )

    queue: deque[str] = deque(nid for nid, deg in indegree.items() if deg == 0)
    order: list[str] = []
    while queue:
        cur = queue.popleft()
        order.append(cur)
        for nxt in adj[cur]:
            indegree[nxt] -= 1
            if indegree[nxt] == 0:
                queue.append(nxt)

    if len(order) != len(nodes_by_id):
        raise GraphValidationError("Pipeline graph contains a cycle; workflows must be acyclic (DAG).")
    return order


def compile_script(
    preset: dict[str, Any],
    registry: ToolRegistry,
    output_path: Path | None = None,
) -> str:
    """Compile a validated preset into a readable standalone Python runner script."""
    order = validate_graph(preset, registry)
    nodes_by_id = {n["id"]: n for n in preset["nodes"]}

    step_comments: list[str] = []
    for idx, nid in enumerate(order, 1):
        node = nodes_by_id[nid]
        plugin = registry.get(node["tool_id"])
        mode = node.get("mode") or ("online" if "online" in plugin.backends and "local" not in plugin.backends else "auto")
        cores = node.get("cpu_cores", "auto")
        params = merge_node_params(plugin, node.get("parameters"))
        step_comments.append(
            f"# Step {idx}: {nid} [{plugin.name} | tool={plugin.id} | mode={mode} | cores={cores}] params={params!r}"
        )

    preset_repr = repr(preset)
    script = "\n".join(
        [
            "#!/usr/bin/env python3",
            f'"""Standalone LocalBiolab pipeline script: {preset["metadata"]["name"]}"""',
            "",
            "from __future__ import annotations",
            "",
            "import argparse",
            "from pathlib import Path",
            "",
            "from localbiolab.env_manager import EnvManager",
            "from localbiolab.registry import ToolRegistry",
            "from localbiolab.runner import run_preset",
            "",
            "# Pipeline execution plan (topological order):",
            *step_comments,
            "",
            f"PRESET = {preset_repr}",
            "",
            "",
            "def main() -> int:",
            '    parser = argparse.ArgumentParser(description="Run exported LocalBiolab pipeline.")',
            '    parser.add_argument("--run-dir", type=Path, default=Path("runs/latest"))',
            '    parser.add_argument("--tools-dir", type=Path, default=Path("tools"))',
            '    parser.add_argument("--dry-run", action="store_true")',
            "    args = parser.parse_args()",
            "    registry = ToolRegistry.discover([args.tools_dir])",
            "    env_manager = EnvManager()",
            "    run_preset(PRESET, registry, env_manager, args.run_dir, dry_run=args.dry_run)",
            "    return 0",
            "",
            "",
            'if __name__ == "__main__":',
            "    raise SystemExit(main())",
            "",
        ]
    )
    if output_path is not None:
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(script, encoding="utf-8")
    return script

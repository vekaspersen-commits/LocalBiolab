"""Preset loader, DAG port-compatibility validator, and standalone script compiler."""

from __future__ import annotations

from collections import deque
from pathlib import Path
import textwrap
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


_NODE_KEY_ORDER = (
    "id",
    "tool_id",
    "tool_version",
    "mode",
    "cpu_cores",
    "pause_after",
    "inputs",
    "parameters",
)


def _format_py(value: Any, indent: int = 0) -> str:
    """Format Python dicts and lists cleanly with 4-space indentation."""
    pad = " " * indent
    child_pad = " " * (indent + 4)
    if isinstance(value, dict):
        if not value:
            return "{}"
        lines = ["{"]
        for k, v in value.items():
            lines.append(f"{child_pad}{k!r}: {_format_py(v, indent + 4)},")
        lines.append(f"{pad}}}")
        return "\n".join(lines)
    if isinstance(value, list):
        if not value:
            return "[]"
        lines = ["["]
        for item in value:
            lines.append(f"{child_pad}{_format_py(item, indent + 4)},")
        lines.append(f"{pad}]")
        return "\n".join(lines)
    return repr(value)


def _ordered_node_dict(node: dict[str, Any]) -> dict[str, Any]:
    """Return a clean copy of a node dict with keys in logical human-readable order."""
    ordered: dict[str, Any] = {}
    for key in _NODE_KEY_ORDER:
        if key in node:
            ordered[key] = node[key]
    for key, val in node.items():
        if key not in ordered:
            ordered[key] = val
    return ordered


def _indent_block(block: str, spaces: int) -> str:
    prefix = " " * spaces
    return "\n".join(prefix + line if line else line for line in block.splitlines())


def compile_script(
    preset: dict[str, Any],
    registry: ToolRegistry,
    output_path: Path | None = None,
) -> str:
    """Compile a validated preset into a readable standalone Python runner script."""
    order = validate_graph(preset, registry)
    nodes_by_id = {n["id"]: n for n in preset["nodes"]}
    rank_by_id = {nid: idx for idx, nid in enumerate(order)}

    incoming: dict[str, list[tuple[str, str, str]]] = {nid: [] for nid in order}
    for edge in preset["edges"]:
        incoming[edge["to_node"]].append(
            (edge["to_port"], edge["from_node"], edge["from_port"])
        )

    title = str(preset["metadata"]["name"]).replace('"""', '\\"\\"\\"')
    raw_desc = str(preset["metadata"].get("description") or "").strip().replace('"""', '\\"\\"\\"')
    doc_lines = [f"Standalone LocalBiolab pipeline script: {title}"]
    if raw_desc:
        doc_lines.append("")
        doc_lines.extend(textwrap.wrap(raw_desc, width=88))
    doc_lines.extend(
        [
            "",
            "Usage:",
            "    python3 pipeline.py --run-dir runs/my_run",
            "    python3 pipeline.py --dry-run",
        ]
    )

    banner = "# " + "=" * 76
    overview_lines = [banner, "# Pipeline Execution Plan (topological order)", banner]
    step_blocks: list[str] = []

    for idx, nid in enumerate(order, 1):
        node = nodes_by_id[nid]
        plugin = registry.get(node["tool_id"])
        mode = node.get("mode") or (
            "online" if "online" in plugin.backends and "local" not in plugin.backends else "auto"
        )
        cores = node.get("cpu_cores", "auto")
        summary_tag = f"mode={mode}, cores={cores}"

        overview_lines.append(f"# {idx:2d}. {nid}  -  {plugin.name} ({plugin.id})  [{summary_tag}]")
        for to_port, from_node, from_port in incoming[nid]:
            overview_lines.append(f"#       <- {to_port} from {from_node}.{from_port}")
        for port_name, path_val in (node.get("inputs") or {}).items():
            overview_lines.append(f"#       <- {port_name} = {path_val!r}")

        formatted_step = _indent_block(_format_py(_ordered_node_dict(node)), 4)
        step_blocks.append(f"    # Step {idx}: {plugin.name} ({summary_tag})\n{formatted_step},")

    sorted_edges = sorted(
        preset["edges"],
        key=lambda e: (
            rank_by_id.get(e["from_node"], 0),
            rank_by_id.get(e["to_node"], 0),
            e["from_port"],
            e["to_port"],
        ),
    )
    if sorted_edges:
        edge_pairs = [
            (f"{e['from_node']}.{e['from_port']}", f"{e['to_node']}.{e['to_port']}")
            for e in sorted_edges
        ]
        src_width = max(len(repr(src)) for src, _ in edge_pairs)
        connection_lines = [
            "CONNECTIONS = [",
            *(f"    ({src!r:<{src_width}},  {dst!r})," for src, dst in edge_pairs),
            "]",
        ]
    else:
        connection_lines = ["CONNECTIONS = []"]

    schema_version = preset.get("schema_version", "1.0")
    metadata_block = _format_py(preset["metadata"])

    script_lines = [
        "#!/usr/bin/env python3",
        '"""',
        *doc_lines,
        '"""',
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
        *overview_lines,
        "",
        f"METADATA = {metadata_block}",
        "",
        "STEPS = [",
        *step_blocks,
        "]",
        "",
        *connection_lines,
        "",
        "PRESET = {",
        f"    'schema_version': {schema_version!r},",
        "    'metadata': METADATA,",
        "    'nodes': STEPS,",
        "    'edges': [",
        "        {",
        "            'from_node': src.split('.', 1)[0],",
        "            'from_port': src.split('.', 1)[1],",
        "            'to_node': dst.split('.', 1)[0],",
        "            'to_port': dst.split('.', 1)[1],",
        "        }",
        "        for src, dst in CONNECTIONS",
        "    ],",
        "}",
        "",
        "",
        "def main() -> int:",
        '    parser = argparse.ArgumentParser(description="Run exported LocalBiolab pipeline.")',
        '    parser.add_argument("--run-dir", type=Path, default=Path("runs/latest"), help="Directory for staged outputs and logs.")',
        '    parser.add_argument("--tools-dir", type=Path, default=Path("tools"), help="Path to LocalBiolab tool manifests.")',
        '    parser.add_argument("--dry-run", action="store_true", help="Print planned commands without executing tools.")',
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
    script = "\n".join(script_lines)
    if output_path is not None:
        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text(script, encoding="utf-8")
    return script

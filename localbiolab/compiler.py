"""Preset loader, DAG port-compatibility validator, and standalone script compiler."""

from __future__ import annotations

from collections import deque
from pathlib import Path
import re
import shlex
import textwrap
from typing import Any

import yaml

from localbiolab import __version__
from localbiolab.registry import ToolPlugin, ToolRegistry, resolve_port_type
from localbiolab.schema import ManifestValidationError, validate_preset
from localbiolab.types import is_compatible

_YAML_LOADER = getattr(yaml, "CSafeLoader", yaml.SafeLoader)
_PLACEHOLDER_RE = re.compile(r"\{([a-zA-Z0-9_.]+)\}")


class GraphValidationError(ValueError):
    """Raised when a pipeline preset has unknown nodes, bad wiring, or cycles."""


def parse_extra_args(raw: str | None) -> list[str]:
    """Split an optional shell-style extra CLI flags string into argv tokens."""
    if raw is None:
        return []
    text = str(raw).strip()
    if not text:
        return []
    return shlex.split(text)


def format_tool_env_summary(plugin: ToolPlugin) -> str:
    """Return a comma-separated summary of declared local Conda and PyPI package constraints."""
    local_cfg = plugin.backends.get("local")
    if not local_cfg:
        return ""
    env_cfg = local_cfg.get("env") or {}
    specs: list[str] = []
    for pkg, ver in (env_cfg.get("dependencies") or {}).items():
        v = str(ver).strip()
        specs.append(f"{pkg}{v}" if v and v[0] in "=<>!~" else f"{pkg}={v}")
    for pkg, ver in (env_cfg.get("pypi_dependencies") or {}).items():
        v = str(ver).strip()
        specs.append(f"pypi:{pkg}{v}" if v else f"pypi:{pkg}")
    return ", ".join(specs)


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
        extra_raw = node.get("extra_args")
        if extra_raw is not None:
            try:
                parse_extra_args(str(extra_raw))
            except ValueError as exc:
                raise GraphValidationError(
                    f"Node '{nid}' ({plugin.id}) has malformed extra_args: {exc}"
                ) from exc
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
    "extra_args",
)


def _output_port_filename(port: dict[str, Any], params: dict[str, Any]) -> str:
    fname = str(port.get("filename") or f"{port['name']}.out")
    if "type_from_param" in port:
        resolved = resolve_port_type(port, params)
        ext_map = {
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
            "table.tsv": ".tsv",
            "table.csv": ".csv",
            "report.json": ".json",
            "report.html": ".html",
            "image.png": ".png",
        }
        ext = ext_map.get(resolved)
        if ext:
            fname = f"{Path(fname).stem}{ext}"
    return fname


def _preview_local_command(
    plugin: ToolPlugin,
    nid: str,
    node: dict[str, Any],
    merged_params: dict[str, Any],
    incoming_edges: list[tuple[str, str, str]],
    plugins_by_id: dict[str, ToolPlugin],
    params_by_id: dict[str, dict[str, Any]],
) -> str | None:
    """Render a portable human-readable CLI command preview for documentation comments."""
    local_cfg = plugin.backends.get("local")
    if not local_cfg:
        return None
    template = local_cfg.get("command") or []
    if not template:
        return None

    in_map: dict[str, str] = {
        k: str(v) for k, v in (node.get("inputs") or {}).items()
    }
    for to_port, from_node, from_port in incoming_edges:
        src_plugin = plugins_by_id[from_node]
        src_port = src_plugin.output_port(from_port)
        src_fname = _output_port_filename(src_port, params_by_id[from_node])
        in_map[to_port] = f"<run_dir>/{from_node}/{src_fname}"

    out_map: dict[str, str] = {
        p["name"]: f"<run_dir>/{nid}/{_output_port_filename(p, merged_params)}"
        for p in plugin.ports["outputs"]
    }
    optional_inputs = {p["name"] for p in plugin.ports["inputs"] if not p["required"]}
    cores_str = str(node.get("cpu_cores") or "auto")
    tool_dir_str = f"tools/{plugin.category}/{plugin.id}"

    def _sub(token_key: str) -> str:
        if token_key == "resources.cpu_cores":
            return cores_str
        if token_key == "tool_dir":
            return tool_dir_str
        group, _, key = token_key.partition(".")
        if group == "inputs":
            if key in in_map:
                return in_map[key]
            if key in optional_inputs:
                return ""
        if group == "outputs" and key in out_map:
            return out_map[key]
        if group == "params" and key in merged_params:
            return str(merged_params[key])
        return f"{{{token_key}}}"

    cmd_tokens = [_PLACEHOLDER_RE.sub(lambda m: _sub(m.group(1)), part) for part in template]
    extra_tokens = parse_extra_args(node.get("extra_args"))
    if extra_tokens:
        cmd_tokens.extend(extra_tokens)
    preview = shlex.join(cmd_tokens)
    stdout_to = local_cfg.get("stdout_to")
    if stdout_to and stdout_to in out_map:
        preview = f"{preview} > {shlex.quote(out_map[stdout_to])}"
    return preview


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
    plugins_by_id = {nid: registry.get(n["tool_id"]) for nid, n in nodes_by_id.items()}
    params_by_id = {
        nid: merge_node_params(plugins_by_id[nid], n.get("parameters"))
        for nid, n in nodes_by_id.items()
    }
    rank_by_id = {nid: idx for idx, nid in enumerate(order)}

    incoming: dict[str, list[tuple[str, str, str]]] = {nid: [] for nid in order}
    for edge in preset["edges"]:
        incoming[edge["to_node"]].append(
            (edge["to_port"], edge["from_node"], edge["from_port"])
        )

    title = str(preset["metadata"]["name"]).replace('"""', '\\"\\"\\"')
    raw_desc = str(preset["metadata"].get("description") or "").strip().replace('"""', '\\"\\"\\"')
    doc_lines = [
        f"Standalone LocalBiolab pipeline script: {title}",
        f"LocalBiolab version: {__version__}",
    ]
    if raw_desc:
        doc_lines.append("")
        doc_lines.extend(textwrap.wrap(raw_desc, width=88))
    doc_lines.extend(
        [
            "",
            "Usage:",
            "    python3 pipeline.py --run-dir runs/my_run",
            "    python3 pipeline.py --dry-run",
            "    python3 pipeline.py --print-commands",
        ]
    )

    banner = "# " + "=" * 76
    overview_lines = [banner, "# Pipeline Execution Plan (topological order)", banner]
    step_blocks: list[str] = []

    for idx, nid in enumerate(order, 1):
        node = nodes_by_id[nid]
        plugin = plugins_by_id[nid]
        tool_ver = str(node.get("tool_version") or plugin.version)
        merged_params = params_by_id[nid]
        mode = node.get("mode") or (
            "online" if "online" in plugin.backends and "local" not in plugin.backends else "auto"
        )
        cores = node.get("cpu_cores", "auto")
        summary_tag = f"v{tool_ver}, mode={mode}, cores={cores}"
        env_summary = format_tool_env_summary(plugin)
        cmd_preview = _preview_local_command(
            plugin=plugin,
            nid=nid,
            node=node,
            merged_params=merged_params,
            incoming_edges=incoming[nid],
            plugins_by_id=plugins_by_id,
            params_by_id=params_by_id,
        )

        overview_lines.append(
            f"# {idx:2d}. {nid}  -  {plugin.name} ({plugin.id}@{tool_ver})  [{summary_tag}]"
        )
        if env_summary:
            overview_lines.append(f"#       env: {env_summary}")
        if cmd_preview:
            overview_lines.append(f"#       cmd: {cmd_preview}")
        for to_port, from_node, from_port in incoming[nid]:
            overview_lines.append(f"#       <- {to_port} from {from_node}.{from_port}")
        for port_name, path_val in (node.get("inputs") or {}).items():
            overview_lines.append(f"#       <- {port_name} = {path_val!r}")

        frozen_node = dict(node)
        frozen_node["tool_version"] = tool_ver
        frozen_node["parameters"] = merged_params
        extra_str = str(frozen_node.get("extra_args") or "").strip()
        if extra_str:
            frozen_node["extra_args"] = extra_str
        else:
            frozen_node.pop("extra_args", None)

        formatted_step = _indent_block(_format_py(_ordered_node_dict(frozen_node)), 4)
        step_hdr = [f"    # Step {idx}: {plugin.name} ({plugin.id} {summary_tag})"]
        if env_summary:
            step_hdr.append(f"    # Env: {env_summary}")
        if cmd_preview:
            step_hdr.append(f"    # Command: {cmd_preview}")
        step_blocks.append("\n".join(step_hdr) + f"\n{formatted_step},")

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
        "import shlex",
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
        '    parser.add_argument("--dry-run", action="store_true", help="Validate and inspect without executing tools.")',
        '    parser.add_argument("--print-commands", action="store_true", help="Print resolved CLI commands per step and exit.")',
        "    args = parser.parse_args()",
        "    registry = ToolRegistry.discover([args.tools_dir])",
        "    env_manager = EnvManager()",
        "    manifest = run_preset(",
        "        PRESET,",
        "        registry,",
        "        env_manager,",
        "        args.run_dir,",
        "        dry_run=(args.dry_run or args.print_commands),",
        "    )",
        "    if args.print_commands:",
        '        for step_id in manifest.get("execution_order", []):',
        '            rec = (manifest.get("nodes") or {}).get(step_id, {})',
        '            ver = rec.get("tool_version", "")',
        '            hdr = f"[{step_id}]" + (f" (v{ver})" if ver else "")',
        '            if rec.get("mode") == "local" and rec.get("command"):',
        '                print(f"{hdr} {shlex.join(str(x) for x in rec[\'command\'])}")',
        "            else:",
        '                print(f"{hdr} online:{rec.get(\'provider\', \'api\')}")',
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

"""Dynamic plugin discovery and compatibility lookup with zero hardcoded tools."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import threading
from typing import Any

import yaml

from localbiolab.schema import ManifestValidationError, validate_tool_manifest
from localbiolab.types import is_compatible

_YAML_LOADER = getattr(yaml, "CSafeLoader", yaml.SafeLoader)
_MANIFEST_CACHE_LOCK = threading.Lock()
_MANIFEST_CACHE: dict[Path, tuple[int, int, "ToolPlugin"]] = {}


class RegistryError(RuntimeError):
    """Raised when tool discovery or lookup fails."""


@dataclass(frozen=True)
class ToolPlugin:
    """Validated self-contained tool plugin loaded from a tool.yaml manifest."""

    id: str
    manifest: dict[str, Any]
    directory: Path

    @property
    def name(self) -> str:
        return self.manifest["name"]

    @property
    def version(self) -> str:
        return self.manifest["version"]

    @property
    def category(self) -> str:
        return self.manifest["category"]

    @property
    def description(self) -> dict[str, str]:
        return self.manifest["description"]

    @property
    def ports(self) -> dict[str, list[dict[str, Any]]]:
        return self.manifest["ports"]

    @property
    def parameters(self) -> list[dict[str, Any]]:
        return self.manifest["parameters"]

    @property
    def backends(self) -> dict[str, dict[str, Any]]:
        return self.manifest["backends"]

    @property
    def modes(self) -> list[str]:
        return list(self.backends.keys())

    def input_port(self, name: str) -> dict[str, Any]:
        for port in self.ports["inputs"]:
            if port["name"] == name:
                return port
        raise RegistryError(f"Tool '{self.id}' has no input port '{name}'.")

    def output_port(self, name: str) -> dict[str, Any]:
        for port in self.ports["outputs"]:
            if port["name"] == name:
                return port
        raise RegistryError(f"Tool '{self.id}' has no output port '{name}'.")

    def default_params(self) -> dict[str, Any]:
        return {p["name"]: p["default"] for p in self.parameters}


def resolve_port_type(port: dict[str, Any], params: dict[str, Any] | None = None) -> str:
    """Resolve a port's concrete semantic type, handling type_from_param overrides."""
    spec = port.get("type_from_param")
    if not spec:
        return port["type"]
    val = (params or {}).get(spec["param"])
    if val is not None and str(val) in spec["map"]:
        return spec["map"][str(val)]
    return port["type"]


class ToolRegistry:
    """In-memory catalog of validated tool plugins."""

    def __init__(self, plugins: dict[str, ToolPlugin] | None = None) -> None:
        self._plugins: dict[str, ToolPlugin] = plugins or {}

    @classmethod
    def discover(cls, tools_dirs: list[Path]) -> ToolRegistry:
        """Scan directories for */tool.yaml and <category>/*/tool.yaml manifests and validate each plugin."""
        plugins: dict[str, ToolPlugin] = {}
        for base_dir in tools_dirs:
            if not base_dir.is_dir():
                continue
            candidates = sorted(
                {
                    p.resolve()
                    for pattern in ("*/tool.yaml", "*/*/tool.yaml")
                    for p in base_dir.glob(pattern)
                }
            )
            for manifest_path in candidates:
                tool_dir = manifest_path.parent
                stat = manifest_path.stat()
                sig = (stat.st_mtime_ns, stat.st_size)
                with _MANIFEST_CACHE_LOCK:
                    cached = _MANIFEST_CACHE.get(manifest_path)
                if cached is not None and cached[0] == sig[0] and cached[1] == sig[1]:
                    plugin = cached[2]
                    online_cfg = plugin.backends.get("online")
                    adapter_ok = True
                    if online_cfg is not None:
                        root = tool_dir.resolve()
                        adapter_path = (root / online_cfg["adapter"]).resolve()
                        adapter_ok = adapter_path.is_relative_to(root) and adapter_path.is_file()
                    if adapter_ok:
                        if plugin.id in plugins:
                            raise RegistryError(f"Duplicate tool ID '{plugin.id}' in {tool_dir}.")
                        plugins[plugin.id] = plugin
                        continue
                try:
                    raw = yaml.load(manifest_path.read_text(encoding="utf-8"), Loader=_YAML_LOADER)
                except yaml.YAMLError as exc:
                    raise RegistryError(f"Invalid YAML in {manifest_path}: {exc}") from exc
                if not isinstance(raw, dict):
                    raise RegistryError(f"Manifest {manifest_path} must be a YAML mapping.")
                try:
                    validate_tool_manifest(raw, tool_dir)
                except ManifestValidationError as exc:
                    raise RegistryError(str(exc)) from exc
                tid = raw["id"]
                if tid in plugins:
                    raise RegistryError(f"Duplicate tool ID '{tid}' in {tool_dir}.")
                plugin = ToolPlugin(id=tid, manifest=raw, directory=tool_dir)
                with _MANIFEST_CACHE_LOCK:
                    _MANIFEST_CACHE[manifest_path] = (sig[0], sig[1], plugin)
                plugins[tid] = plugin
        return cls(plugins)

    def get(self, tool_id: str) -> ToolPlugin:
        if tool_id not in self._plugins:
            raise RegistryError(f"Unknown tool '{tool_id}'.")
        return self._plugins[tool_id]

    def list_tools(self) -> list[ToolPlugin]:
        return sorted(self._plugins.values(), key=lambda p: p.id)

    def compatible_targets(
        self,
        src_tool_id: str,
        src_port_name: str,
        params: dict[str, Any] | None = None,
    ) -> list[tuple[str, str]]:
        """List (target_tool_id, target_input_port) pairs compatible with src_port."""
        src_plugin = self.get(src_tool_id)
        merged_params = {**src_plugin.default_params(), **(params or {})}
        src_port = src_plugin.output_port(src_port_name)
        src_type = resolve_port_type(src_port, merged_params)
        matches: list[tuple[str, str]] = []
        for target in self.list_tools():
            for dst_port in target.ports["inputs"]:
                ok, _ = is_compatible(
                    src_type,
                    dst_port["type"],
                    src_port["cardinality"],
                    dst_port["cardinality"],
                )
                if ok:
                    matches.append((target.id, dst_port["name"]))
        return matches

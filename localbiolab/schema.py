"""JSON schemas and structural/semantic validators for tool manifests and presets."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import jsonschema

from localbiolab.types import CORE_PORT_TYPES, is_valid_port_type

_DEP_SPEC_SCHEMA: dict[str, Any] = {
    "oneOf": [
        {"type": "string", "minLength": 1},
        {
            "type": "object",
            "additionalProperties": False,
            "required": ["version"],
            "properties": {
                "version": {"type": "string", "minLength": 1},
                "build": {"type": "string", "minLength": 1},
            },
        },
    ]
}

_REQUIREMENTS_SCHEMA: dict[str, Any] = {
    "type": "object",
    "additionalProperties": False,
    "required": ["cpu_cores", "ram_gb", "gpu", "env_size_mb", "db_size_gb"],
    "properties": {
        "cpu_cores": {
            "type": "object",
            "additionalProperties": False,
            "required": ["min", "recommended", "supports_multithreading"],
            "properties": {
                "min": {"type": "integer", "minimum": 1},
                "recommended": {"type": "integer", "minimum": 1},
                "supports_multithreading": {"type": "boolean"},
            },
        },
        "ram_gb": {
            "type": "object",
            "additionalProperties": False,
            "required": ["min", "recommended"],
            "properties": {
                "min": {"type": "number", "minimum": 0},
                "recommended": {"type": "number", "minimum": 0},
            },
        },
        "gpu": {
            "type": "object",
            "additionalProperties": False,
            "required": ["mode", "vram_gb"],
            "properties": {
                "mode": {"type": "string", "enum": ["none", "optional", "required"]},
                "vram_gb": {"type": "number", "minimum": 0},
            },
        },
        "env_size_mb": {"type": "number", "minimum": 0},
        "db_size_gb": {"type": "number", "minimum": 0},
    },
}

_PORT_SCHEMA: dict[str, Any] = {
    "type": "object",
    "additionalProperties": False,
    "required": ["name", "label", "type", "cardinality", "required"],
    "properties": {
        "name": {"type": "string", "pattern": "^[a-z][a-z0-9_]*$"},
        "label": {"type": "string", "minLength": 1},
        "type": {"type": "string", "enum": list(CORE_PORT_TYPES)},
        "cardinality": {"type": "string", "enum": ["single", "multi"]},
        "required": {"type": "boolean"},
        "filename": {"type": "string", "minLength": 1},
        "type_from_param": {
            "type": "object",
            "additionalProperties": False,
            "required": ["param", "map"],
            "properties": {
                "param": {"type": "string", "minLength": 1},
                "map": {
                    "type": "object",
                    "minProperties": 1,
                    "additionalProperties": {"type": "string", "enum": list(CORE_PORT_TYPES)},
                },
            },
        },
    },
}

TOOL_MANIFEST_SCHEMA: dict[str, Any] = {
    "$schema": "https://json-schema.org/draft/2020-12/schema",
    "type": "object",
    "additionalProperties": False,
    "required": [
        "schema_version",
        "id",
        "name",
        "version",
        "category",
        "description",
        "ports",
        "parameters",
        "backends",
        "license",
    ],
    "properties": {
        "schema_version": {"type": "string", "const": "1.0"},
        "id": {"type": "string", "pattern": "^[a-z0-9][a-z0-9-]*$"},
        "name": {"type": "string", "minLength": 1},
        "version": {"type": "string", "minLength": 1},
        "category": {"type": "string", "minLength": 1},
        "description": {
            "type": "object",
            "additionalProperties": False,
            "required": ["summary", "when_to_use", "citation", "docs_url"],
            "properties": {
                "summary": {"type": "string", "minLength": 1},
                "when_to_use": {"type": "string", "minLength": 1},
                "citation": {"type": "string", "minLength": 1},
                "docs_url": {"type": "string", "minLength": 1},
            },
        },
        "ports": {
            "type": "object",
            "additionalProperties": False,
            "required": ["inputs", "outputs"],
            "properties": {
                "inputs": {"type": "array", "items": _PORT_SCHEMA},
                "outputs": {"type": "array", "items": _PORT_SCHEMA},
            },
        },
        "parameters": {
            "type": "array",
            "items": {
                "type": "object",
                "additionalProperties": False,
                "required": ["name", "label", "type", "default", "help"],
                "properties": {
                    "name": {"type": "string", "pattern": "^[a-z][a-z0-9_]*$"},
                    "label": {"type": "string", "minLength": 1},
                    "type": {
                        "type": "string",
                        "enum": ["string", "integer", "number", "boolean", "enum"],
                    },
                    "default": {},
                    "help": {"type": "string", "minLength": 1},
                    "required": {"type": "boolean"},
                    "min": {"type": "number"},
                    "max": {"type": "number"},
                    "options": {"type": "array", "minItems": 1, "items": {"type": "string"}},
                    "pattern": {"type": "string"},
                },
            },
        },
        "backends": {
            "type": "object",
            "minProperties": 1,
            "additionalProperties": False,
            "properties": {
                "local": {
                    "type": "object",
                    "additionalProperties": False,
                    "required": ["env", "command", "requirements"],
                    "properties": {
                        "env": {
                            "type": "object",
                            "additionalProperties": False,
                            "required": ["channels", "dependencies"],
                            "properties": {
                                "channels": {"type": "array", "minItems": 1, "items": {"type": "string"}},
                                "dependencies": {
                                    "type": "object",
                                    "minProperties": 1,
                                    "additionalProperties": _DEP_SPEC_SCHEMA,
                                },
                                "cuda_dependencies": {
                                    "type": "object",
                                    "minProperties": 1,
                                    "additionalProperties": _DEP_SPEC_SCHEMA,
                                },
                                "pypi_dependencies": {
                                    "type": "object",
                                    "additionalProperties": {"type": "string"},
                                },
                                "platforms": {"type": "array", "items": {"type": "string"}},
                                "cuda": {"type": "boolean"},
                            },
                        },
                        "command": {"type": "array", "minItems": 1, "items": {"type": "string"}},
                        "stdout_to": {"type": "string", "minLength": 1},
                        "databases": {"type": "array", "items": {"type": "string"}},
                        "requirements": _REQUIREMENTS_SCHEMA,
                    },
                },
                "online": {
                    "type": "object",
                    "additionalProperties": False,
                    "required": [
                        "provider",
                        "adapter",
                        "network_required",
                        "limits",
                        "privacy_note",
                        "requirements",
                    ],
                    "properties": {
                        "provider": {"type": "string", "minLength": 1},
                        "adapter": {"type": "string", "minLength": 1},
                        "network_required": {"type": "boolean", "const": True},
                        "limits": {"type": "string", "minLength": 1},
                        "privacy_note": {"type": "string", "minLength": 1},
                        "requirements": _REQUIREMENTS_SCHEMA,
                    },
                },
            },
        },
        "license": {"type": "string", "minLength": 1},
        "upstream_constraints": {"type": "string"},
    },
}

PRESET_SCHEMA: dict[str, Any] = {
    "$schema": "https://json-schema.org/draft/2020-12/schema",
    "type": "object",
    "additionalProperties": False,
    "required": ["schema_version", "metadata", "nodes", "edges"],
    "properties": {
        "schema_version": {"type": "string", "const": "1.0"},
        "metadata": {
            "type": "object",
            "additionalProperties": True,
            "required": ["name", "description"],
            "properties": {
                "name": {"type": "string", "minLength": 1},
                "description": {"type": "string"},
                "author": {"type": "string"},
            },
        },
        "nodes": {
            "type": "array",
            "minItems": 1,
            "items": {
                "type": "object",
                "additionalProperties": False,
                "required": ["id", "tool_id"],
                "properties": {
                    "id": {"type": "string", "pattern": "^[a-zA-Z0-9][a-zA-Z0-9_-]*$"},
                    "tool_id": {"type": "string", "pattern": "^[a-z0-9][a-z0-9-]*$"},
                    "tool_version": {"type": "string"},
                    "mode": {"type": "string", "enum": ["local", "online"]},
                    "cpu_cores": {"type": "integer", "minimum": 1},
                    "pause_after": {"type": "boolean"},
                    "parameters": {"type": "object"},
                    "extra_args": {"type": "string"},
                    "inputs": {"type": "object"},
                },
            },
        },
        "edges": {
            "type": "array",
            "items": {
                "type": "object",
                "additionalProperties": False,
                "required": ["from_node", "from_port", "to_node", "to_port"],
                "properties": {
                    "from_node": {"type": "string", "minLength": 1},
                    "from_port": {"type": "string", "minLength": 1},
                    "to_node": {"type": "string", "minLength": 1},
                    "to_port": {"type": "string", "minLength": 1},
                    "waypoints": {
                        "type": "array",
                        "items": {
                            "type": "object",
                            "additionalProperties": False,
                            "required": ["x", "y"],
                            "properties": {
                                "x": {"type": "number"},
                                "y": {"type": "number"},
                            },
                        },
                    },
                },
            },
        },
        "layout": {"type": "object"},
        "groups": {
            "type": "array",
            "items": {
                "type": "object",
                "additionalProperties": False,
                "required": ["id", "title", "x", "y", "width", "height"],
                "properties": {
                    "id": {"type": "string", "minLength": 1},
                    "title": {"type": "string"},
                    "color": {"type": "string"},
                    "x": {"type": "number"},
                    "y": {"type": "number"},
                    "width": {"type": "number", "minimum": 60},
                    "height": {"type": "number", "minimum": 60},
                },
            },
        },
    },
}


_TOOL_VALIDATOR = jsonschema.Draft202012Validator(TOOL_MANIFEST_SCHEMA)
_PRESET_VALIDATOR = jsonschema.Draft202012Validator(PRESET_SCHEMA)


class ManifestValidationError(ValueError):
    """Raised when a tool manifest or preset fails schema or semantic checks."""


def validate_tool_manifest(manifest: dict[str, Any], tool_dir: Path) -> None:
    """Validate a tool manifest against schema, threading, port, and adapter rules."""
    try:
        _TOOL_VALIDATOR.validate(manifest)
    except jsonschema.ValidationError as exc:
        raise ManifestValidationError(f"Schema error in {tool_dir}: {exc.message}") from exc

    param_names = [p["name"] for p in manifest["parameters"]]
    if len(param_names) != len(set(param_names)):
        raise ManifestValidationError(f"Duplicate parameter name in {tool_dir}")

    output_names = {p["name"] for p in manifest["ports"]["outputs"]}
    input_names = [p["name"] for p in manifest["ports"]["inputs"]]
    if len(input_names) != len(set(input_names)) or len(output_names) != len(manifest["ports"]["outputs"]):
        raise ManifestValidationError(f"Duplicate port name in {tool_dir}")

    for port in manifest["ports"]["outputs"]:
        if "type_from_param" in port:
            spec = port["type_from_param"]
            if spec["param"] not in param_names:
                raise ManifestValidationError(
                    f"Output '{port['name']}' references unknown param '{spec['param']}'."
                )
            for mapped in spec["map"].values():
                if not is_valid_port_type(mapped):
                    raise ManifestValidationError(f"Invalid mapped port type '{mapped}'.")

    backends = manifest["backends"]
    if "local" in backends:
        local = backends["local"]
        cmd_str = " ".join(local["command"])
        if local["requirements"]["cpu_cores"]["supports_multithreading"] and "{resources.cpu_cores}" not in cmd_str:
            raise ManifestValidationError(
                f"Tool '{manifest['id']}' declares supports_multithreading=true "
                "but does not bind {resources.cpu_cores} in backends.local.command."
            )
        stdout_to = local.get("stdout_to")
        if stdout_to and stdout_to not in output_names:
            raise ManifestValidationError(
                f"backends.local.stdout_to '{stdout_to}' is not a declared output port."
            )

    if "online" in backends:
        root = tool_dir.resolve()
        adapter_path = (root / backends["online"]["adapter"]).resolve()
        if not adapter_path.is_relative_to(root) or not adapter_path.is_file():
            raise ManifestValidationError(
                f"Online adapter '{backends['online']['adapter']}' must exist inside {tool_dir}."
            )


def validate_preset(preset: dict[str, Any]) -> None:
    """Validate a .localbiolab.yaml preset structure."""
    try:
        _PRESET_VALIDATOR.validate(preset)
    except jsonschema.ValidationError as exc:
        raise ManifestValidationError(f"Preset schema error: {exc.message}") from exc

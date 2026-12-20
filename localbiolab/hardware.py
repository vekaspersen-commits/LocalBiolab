"""Host hardware, WSL2, GPU, and Pixi/Micromamba detection plus pre-flight checks."""

from __future__ import annotations

import os
import platform
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Any


@dataclass(frozen=True)
class HostHardware:
    """Detected host capabilities for local tool pre-flight checks and thread clamping."""

    os_name: str
    is_wsl2: bool
    cpu_cores: int
    ram_gb: float
    free_disk_gb: float
    gpu_name: str | None
    gpu_vram_gb: float
    env_backend: str | None
    env_binary: str | None
    ram_note: str | None = None


def _detect_wsl2() -> bool:
    try:
        version_text = Path("/proc/version").read_text(encoding="utf-8", errors="ignore").lower()
        return "microsoft" in version_text
    except OSError:
        return False


def _detect_ram_gb() -> float:
    try:
        for line in Path("/proc/meminfo").read_text(encoding="utf-8").splitlines():
            if line.startswith("MemTotal:"):
                kb = int(line.split()[1])
                return round(kb / (1024 * 1024), 2)
    except (OSError, ValueError, IndexError):
        pass
    return 0.0


def detect_gpu() -> tuple[str | None, float]:
    """Probe NVIDIA GPU name and VRAM via nvidia-smi (may take 1-5s on WSL2 / waking laptops)."""
    nvsmi = shutil.which("nvidia-smi") or (
        "/usr/lib/wsl/lib/nvidia-smi" if Path("/usr/lib/wsl/lib/nvidia-smi").is_file() else None
    )
    if not nvsmi:
        return None, 0.0
    try:
        res = subprocess.run(
            [nvsmi, "--query-gpu=name,memory.total", "--format=csv,noheader,nounits"],
            capture_output=True,
            text=True,
            timeout=5,
            check=True,
        )
        first = res.stdout.strip().splitlines()[0]
        name, mem_mib = [part.strip() for part in first.split(",", 1)]
        return name, round(float(mem_mib) / 1024.0, 2)
    except (OSError, subprocess.SubprocessError, ValueError, IndexError):
        return None, 0.0


def _detect_gpu() -> tuple[str | None, float]:
    return detect_gpu()


def _detect_env_manager() -> tuple[str | None, str | None]:
    candidates = [
        ("pixi", shutil.which("pixi")),
        ("pixi", str(Path.home() / ".pixi" / "bin" / "pixi")),
        ("micromamba", shutil.which("micromamba")),
        ("micromamba", str(Path.home() / ".local" / "bin" / "micromamba")),
    ]
    for kind, path in candidates:
        if path and Path(path).is_file():
            return kind, path
    return None, None


def detect_hardware(storage_path: Path | None = None, include_gpu: bool = True) -> HostHardware:
    """Inspect local OS, WSL2 status, CPU cores, RAM, disk, GPU, and Pixi/Micromamba."""
    probe = storage_path if storage_path and storage_path.exists() else Path.home()
    free_gb = round(shutil.disk_usage(probe).free / (1024**3), 2)
    gpu_name, gpu_vram = detect_gpu() if include_gpu else (None, 0.0)
    env_backend, env_binary = _detect_env_manager()
    is_wsl2 = _detect_wsl2()
    ram_note = (
        "WSL2 VM memory cap (default 50% of Windows host RAM; raise via %USERPROFILE%\\.wslconfig)"
        if is_wsl2
        else None
    )
    return HostHardware(
        os_name=platform.system(),
        is_wsl2=is_wsl2,
        cpu_cores=os.cpu_count() or 1,
        ram_gb=_detect_ram_gb(),
        free_disk_gb=free_gb,
        gpu_name=gpu_name,
        gpu_vram_gb=gpu_vram,
        env_backend=env_backend,
        env_binary=env_binary,
        ram_note=ram_note,
    )


def clamp_cpu_cores(
    requested: int | None,
    requirements: dict[str, Any],
    hw: HostHardware,
) -> int:
    """Clamp requested CPU cores to [1, hw.cpu_cores], choosing a safe default when None."""
    cpu_req = requirements["cpu_cores"]
    if not cpu_req["supports_multithreading"]:
        return 1
    if requested is None:
        safe_default = min(int(cpu_req["recommended"]), max(1, hw.cpu_cores // 2))
        return max(1, min(safe_default, hw.cpu_cores))
    return max(1, min(int(requested), hw.cpu_cores))


def check_requirements(
    requirements: dict[str, Any],
    hw: HostHardware,
    mode: str,
) -> list[str]:
    """Return plain-English warnings if host hardware cannot satisfy tool requirements."""
    warnings: list[str] = []
    if mode != "local":
        return warnings

    ram_min = float(requirements["ram_gb"]["min"])
    if hw.ram_gb and hw.ram_gb < ram_min:
        warnings.append(f"Low RAM: requires at least {ram_min} GB, detected {hw.ram_gb} GB.")

    needed_gb = float(requirements["env_size_mb"]) / 1024.0 + float(requirements["db_size_gb"])
    if hw.free_disk_gb < needed_gb:
        warnings.append(
            f"Insufficient disk space: needs ~{needed_gb:.1f} GB (env + DB), "
            f"only {hw.free_disk_gb:.1f} GB free."
        )

    gpu_req = requirements["gpu"]
    if gpu_req["mode"] == "required":
        if not hw.gpu_name:
            warnings.append("NVIDIA GPU required for local execution, but no GPU was detected.")
        elif hw.gpu_vram_gb < float(gpu_req["vram_gb"]):
            warnings.append(
                f"Low GPU VRAM: requires {gpu_req['vram_gb']} GB, detected {hw.gpu_vram_gb} GB."
            )
    return warnings

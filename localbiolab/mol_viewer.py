"""Self-contained interactive 3Dmol.js viewer HTML and PDBQT/structure normalization."""

from __future__ import annotations

import base64
import html
import json
import re
from pathlib import Path
from typing import Any
from urllib.parse import quote

_ASSETS_DIR = Path(__file__).resolve().parent / "assets"
_THREEDMOL_JS_PATH = _ASSETS_DIR / "3Dmol-min.js"

_PDBQT_ELEM_MAP = {
    "A": "C",
    "C": "C",
    "NA": "N",
    "N": "N",
    "NS": "N",
    "OA": "O",
    "O": "O",
    "OS": "O",
    "SA": "S",
    "S": "S",
    "HD": "H",
    "HS": "H",
    "H": "H",
    "P": "P",
    "F": "F",
    "CL": "CL",
    "BR": "BR",
    "I": "I",
    "ZN": "ZN",
    "MG": "MG",
    "MN": "MN",
    "CA": "CA",
    "FE": "FE",
    "CU": "CU",
    "NA+": "NA",
    "K": "K",
}

_ENERGY_PATTERNS = (
    re.compile(r"VINA\s+RESULT:\s*([+-]?\d+(?:\.\d+)?)", re.IGNORECASE),
    re.compile(r"\bENERGY=([+-]?\d+(?:\.\d+)?)", re.IGNORECASE),
    re.compile(r"Free\s+Energy\s+of\s+Binding\s*[=:]\s*([+-]?\d+(?:\.\d+)?)", re.IGNORECASE),
    re.compile(r"Binding\s+[Ee]nergy\s*[=:]\s*([+-]?\d+(?:\.\d+)?)", re.IGNORECASE),
    re.compile(r"affinity\s*[=:]\s*([+-]?\d+(?:\.\d+)?)", re.IGNORECASE),
)

_TORSION_PREFIXES = ("ROOT", "ENDROOT", "BRANCH", "ENDBRANCH", "TORSDOF")
_TITLE_TIME_RE = re.compile(r"\bt\s*=\s*([+-]?\d+(?:\.\d+)?)\b", re.IGNORECASE)

_POLYMER_RESNAMES = frozenset(
    {
        "ALA", "ARG", "ASN", "ASP", "ASH", "CYS", "CYX", "CYM", "GLN", "GLU", "GLH", "GLY",
        "HIS", "HID", "HIE", "HIP", "HSD", "HSE", "HSP", "ILE", "LEU", "LYS", "LYN", "MET",
        "MSE", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "SEC", "PYL", "ACE", "NME",
        "A", "C", "G", "U", "I", "DA", "DC", "DG", "DT", "DI",
    }
)
_WATER_RESNAMES = frozenset({"HOH", "WAT", "DOD", "SOL", "H2O"})


def get_threedmol_js_bytes() -> bytes:
    """Return vendored 3Dmol-min.js asset bytes."""
    if not _THREEDMOL_JS_PATH.is_file():
        raise FileNotFoundError(f"Missing vendored 3Dmol.js asset at {_THREEDMOL_JS_PATH}")
    return _THREEDMOL_JS_PATH.read_bytes()


def _infer_pdb_element(atom_name: str, raw_type: str) -> str:
    cleaned = raw_type.strip().upper()
    if cleaned in _PDBQT_ELEM_MAP:
        return _PDBQT_ELEM_MAP[cleaned]
    alpha = "".join(ch for ch in cleaned if ch.isalpha())
    if alpha in _PDBQT_ELEM_MAP:
        return _PDBQT_ELEM_MAP[alpha]
    if 1 <= len(alpha) <= 2:
        return alpha
    name_alpha = "".join(ch for ch in atom_name.strip() if ch.isalpha()).upper()
    if name_alpha.startswith(("CL", "BR", "ZN", "MG", "FE", "CA", "MN", "CU")):
        return name_alpha[:2]
    return name_alpha[:1] if name_alpha else "C"


def normalize_pdbqt_to_pdb(raw_text: str) -> str:
    """Convert AutoDock PDBQT text into clean standard PDB text for 3Dmol.js."""
    out_lines: list[str] = []
    for line in raw_text.splitlines():
        stripped = line.lstrip()
        if stripped.startswith(_TORSION_PREFIXES):
            continue
        rec = line[:6].strip().upper()
        if rec in ("ATOM", "HETATM"):
            padded = line.ljust(80)
            atom_name = padded[12:16]
            comp = padded[17:20].strip().upper()
            out_rec = "ATOM  " if (rec == "ATOM" and comp in _POLYMER_RESNAMES) else "HETATM"
            ad_type = padded[76:80].strip() or (padded[70:].split()[-1] if padded[70:].strip() else "")
            elem = _infer_pdb_element(atom_name, ad_type)
            occ_str = padded[54:60].strip()
            bfac_str = padded[60:66].strip()
            try:
                occ = f"{float(occ_str):6.2f}"
            except ValueError:
                occ = "  1.00"
            try:
                bfac = f"{float(bfac_str):6.2f}"
            except ValueError:
                bfac = "  0.00"
            pdb_line = f"{out_rec}{padded[6:54]}{occ}{bfac}          {elem:>2s}"
            out_lines.append(pdb_line)
        else:
            out_lines.append(line)
    return "\n".join(out_lines) + "\n"


def normalize_pdb_ligands(raw_text: str) -> str:
    """Promote non-polymer GROMACS ATOM ligands (e.g. LIG) to HETATM with inferred elements."""
    out_lines: list[str] = []
    for line in raw_text.splitlines():
        rec = line[:6].strip().upper()
        if rec == "ATOM" and len(line) >= 54:
            padded = line.ljust(80)
            comp = padded[17:20].strip().upper()
            if comp and comp not in _POLYMER_RESNAMES and comp not in _WATER_RESNAMES:
                atom_name = padded[12:16]
                raw_elem = padded[76:78].strip()
                elem = raw_elem or _infer_pdb_element(atom_name, "")
                out_lines.append(f"HETATM{padded[6:76]}{elem:>2s}{padded[78:80]}")
                continue
        out_lines.append(line)
    return "\n".join(out_lines) + "\n"


def _extract_pose_labels(text: str, fmt: str) -> list[str]:
    """Inspect multi-model PDB/SDF/MOL2 content and return human-readable pose or MD frame labels."""
    if fmt == "pdb":
        raw_entries: list[tuple[int, str | None, float | None]] = []
        in_model = False
        model_idx = 0
        cur_energy: str | None = None
        pending_time_ps: float | None = None
        cur_time_ps: float | None = None
        for line in text.splitlines():
            rec = line[:6].strip().upper()
            if rec == "TITLE":
                tm = _TITLE_TIME_RE.search(line)
                if tm:
                    try:
                        pending_time_ps = float(tm.group(1))
                    except ValueError:
                        pass
            elif rec == "MODEL":
                in_model = True
                model_idx += 1
                cur_energy = None
                cur_time_ps = pending_time_ps
                pending_time_ps = None
            elif rec == "ENDMDL" and in_model:
                raw_entries.append((model_idx, cur_energy, cur_time_ps))
                in_model = False
            elif in_model and (rec in ("REMARK", "USER", "TITLE") or line.startswith(("REMARK", "USER", "TITLE"))):
                if cur_energy is None:
                    for pat in _ENERGY_PATTERNS:
                        m = pat.search(line)
                        if m:
                            cur_energy = m.group(1)
                            break
                if cur_time_ps is None:
                    tm = _TITLE_TIME_RE.search(line)
                    if tm:
                        try:
                            cur_time_ps = float(tm.group(1))
                        except ValueError:
                            pass
        if len(raw_entries) <= 1:
            return []
        times = [t for _, e, t in raw_entries if e is None and t is not None]
        if times and all(e is None for _, e, _ in raw_entries):
            use_ns = max(abs(t) for t in times) >= 1000.0
            out: list[str] = []
            for idx, _, t_ps in raw_entries:
                if t_ps is None:
                    out.append(f"Frame {idx}")
                elif use_ns:
                    out.append(f"Frame {idx} ({t_ps / 1000.0:.2f} ns)")
                else:
                    out.append(f"Frame {idx} ({t_ps:.2f} ps)")
            return out
        return [
            f"Pose {idx} ({energy} kcal/mol)" if energy is not None else f"Pose {idx}"
            for idx, energy, _ in raw_entries
        ]

    if fmt == "sdf":
        blocks = [blk.strip() for blk in text.split("$$$$") if blk.strip()]
        if len(blocks) <= 1:
            return []
        out: list[str] = []
        for idx, blk in enumerate(blocks, start=1):
            first = blk.splitlines()[0].strip() if blk.splitlines() else ""
            out.append(f"Pose {idx} — {first[:28]}" if first else f"Pose {idx}")
        return out

    if fmt == "mol2":
        count = sum(1 for ln in text.splitlines() if ln.strip().upper() == "@<TRIPOS>MOLECULE")
        return [f"Pose {i}" for i in range(1, count + 1)] if count > 1 else []

    return []


def prepare_structure_payload(path: Path) -> dict[str, Any]:
    """Read a structure output file and normalize format/metadata for 3Dmol.js."""
    suffix = path.suffix.lower()
    raw_text = path.read_text(encoding="utf-8", errors="replace")
    head_lines = [ln.strip() for ln in raw_text.splitlines()[:40] if ln.strip()]
    looks_cif = any(ln.startswith(("data_", "_atom_site.", "loop_")) for ln in head_lines)
    looks_pdb = any(ln.startswith(("ATOM  ", "HETATM", "HEADER", "MODEL ")) for ln in head_lines)
    is_curvature_grid = any("CURVATURESURFACE" in ln.upper() for ln in head_lines[:5])

    if suffix == ".pdbqt":
        norm_text = normalize_pdbqt_to_pdb(raw_text)
        fmt = "pdb"
    elif is_curvature_grid and suffix == ".pdb":
        # CurvatureSurface writes grid vertices as ATOM 0 ... H with curvature in B-factor;
        # stride dense >25k point clouds slightly and rewrite as HETATM C so 3Dmol colors by B-factor.
        raw_pts = [ln for ln in raw_text.splitlines() if ln.startswith(("ATOM  ", "HETATM")) and len(ln) >= 66]
        stride = max(1, (len(raw_pts) + 19999) // 20000)
        rebuilt = ["REMARK CurvatureSurface SAS Grid (B-factor = Pocket Curvature)"]
        for idx, ln in enumerate(raw_pts[::stride], start=1):
            rebuilt.append(f"HETATM{idx % 100000:5d}  C   SRF S   1    {ln[30:66]}          C ")
        rebuilt.append("END")
        norm_text = "\n".join(rebuilt) + "\n"
        fmt = "pdb"
    elif suffix in (".cif", ".mmcif"):
        norm_text = raw_text
        fmt = "pdb" if (looks_pdb and not looks_cif) else "cif"
    elif suffix == ".pdb":
        norm_text = raw_text
        fmt = "cif" if (looks_cif and not looks_pdb) else "pdb"
        if fmt == "pdb" and not is_curvature_grid:
            norm_text = normalize_pdb_ligands(norm_text)
    elif suffix == ".sdf":
        norm_text = raw_text
        fmt = "sdf"
    elif suffix == ".mol2":
        norm_text = raw_text
        fmt = "mol2"
    else:
        raise ValueError(f"Unsupported 3D structure file type: {path.name}")

    pose_labels = _extract_pose_labels(norm_text, fmt)
    has_polymer = False
    has_ligand = fmt in ("sdf", "mol2")
    if fmt == "pdb" and not is_curvature_grid:
        for ln in norm_text.splitlines():
            rec = ln[:6].strip().upper()
            if rec == "ATOM":
                comp = ln[17:20].strip().upper()
                atom_nm = ln[12:16].strip().upper()
                if comp in _POLYMER_RESNAMES and atom_nm in ("CA", "P"):
                    has_polymer = True
            elif rec == "HETATM":
                comp = ln[17:20].strip().upper()
                if comp not in ("HOH", "WAT", "DOD", "H2O"):
                    has_ligand = True
            if has_polymer and has_ligand:
                break
    elif fmt == "cif":
        has_polymer = "_atom_site." in norm_text
        has_ligand = "HETATM" in norm_text

    return {
        "filename": path.name,
        "format": fmt,
        "data": norm_text,
        "pose_labels": pose_labels,
        "has_polymer": has_polymer,
        "has_ligand": has_ligand,
        "is_point_grid": is_curvature_grid,
    }


def save_snapshot_png(run_dir: Path, filename_stem: str, data_url: str) -> Path:
    """Save a base64 data:image/png URL captured from the 3D viewer into the run folder."""
    prefix = "data:image/png;base64,"
    raw_b64 = data_url[len(prefix) :] if data_url.startswith(prefix) else data_url
    png_bytes = base64.b64decode(raw_b64)
    if not png_bytes.startswith(b"\x89PNG\r\n\x1a\n"):
        raise ValueError("Invalid PNG image payload.")
    safe_stem = re.sub(r"[^a-zA-Z0-9._-]+", "_", filename_stem).strip("_") or "structure"
    target = run_dir / f"{safe_stem}_3d_view.png"
    counter = 2
    while target.exists():
        target = run_dir / f"{safe_stem}_3d_view_{counter}.png"
        counter += 1
    target.write_bytes(png_bytes)
    return target


def render_structure_viewer_html(
    run_id: str,
    rel_path: str,
    filename: str,
    fmt: str,
    pose_labels: list[str],
    has_polymer: bool,
    has_ligand: bool,
    theme: str = "dark",
    is_point_grid: bool = False,
) -> str:
    """Render a self-contained Obsidian Bio-Bench HTML page hosting 3Dmol.js."""
    is_dark = theme.lower() != "light"
    raw_url = f"/api/runs/raw?run={quote(run_id)}&path={quote(rel_path)}"
    if is_point_grid:
        default_style = "sphere"
        default_color = "bfactor"
    else:
        default_style = "cartoon" if has_polymer else "stick"
        default_color = "chain" if has_polymer else "elem"

    cfg_json = json.dumps(
        {
            "runId": run_id,
            "relPath": rel_path,
            "filename": filename,
            "format": fmt,
            "rawUrl": raw_url,
            "poseLabels": pose_labels,
            "hasPolymer": has_polymer,
            "hasLigand": has_ligand,
            "isPointGrid": is_point_grid,
            "defaultStyle": default_style,
            "defaultColor": default_color,
            "isDark": is_dark,
            "bgHex": "#0F141A" if is_dark else "#F8FAFC",
        }
    )

    tokens = (
        """
        --bg-shell: #0C1116;
        --bg-panel: #151C23;
        --bg-surface: #1C252E;
        --bg-input: #0F141A;
        --bg-hover: #1E2933;
        --border: #24303B;
        --border-strong: #334454;
        --ink: #EAF1F0;
        --ink-secondary: #93A6B5;
        --accent: #10B981;
        --accent-dim: #112D26;
        --accent-ink: #34D399;
        --warn: #F59E0B;
        """
        if is_dark
        else """
        --bg-shell: #E2E8F0;
        --bg-panel: #F1F5F9;
        --bg-surface: #FFFFFF;
        --bg-input: #F8FAFC;
        --bg-hover: #E2E8F0;
        --border: #CBD5E1;
        --border-strong: #94A3B8;
        --ink: #0F172A;
        --ink-secondary: #475569;
        --accent: #059669;
        --accent-dim: #D1FAE5;
        --accent-ink: #047857;
        --warn: #D97706;
        """
    )

    safe_title = html.escape(filename)
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{safe_title} — LocalBiolab 3D</title>
<style>
  :root {{
    {tokens}
  }}
  * {{
    box-sizing: border-box;
    margin: 0;
    padding: 0;
  }}
  ::selection {{
    background: var(--accent-dim);
    color: var(--ink);
  }}
  ::-webkit-scrollbar {{
    width: 6px;
    height: 6px;
  }}
  ::-webkit-scrollbar-track {{
    background: var(--bg-panel);
  }}
  ::-webkit-scrollbar-thumb {{
    background: var(--border-strong);
    border-radius: 3px;
  }}
  html, body {{
    width: 100%;
    height: 100%;
    overflow: hidden;
    background: var(--bg-input);
    color: var(--ink);
    font-family: "IBM Plex Sans", -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif;
    font-size: 12px;
    font-variant-numeric: tabular-nums;
    user-select: none;
    -webkit-user-select: none;
  }}
  .shell {{
    display: flex;
    flex-direction: column;
    width: 100%;
    height: 100%;
    border: 1px solid var(--border);
    border-radius: 6px;
    overflow: hidden;
    background: var(--bg-input);
  }}
  .toolbar {{
    display: flex;
    align-items: center;
    flex-wrap: wrap;
    gap: 6px;
    padding: 6px 10px;
    background: var(--bg-panel);
    border-bottom: 1px solid var(--border);
    z-index: 20;
  }}
  .ctrl-group {{
    display: inline-flex;
    align-items: center;
    gap: 5px;
  }}
  .ctrl-label {{
    color: var(--ink-secondary);
    font-size: 11.5px;
    white-space: nowrap;
  }}
  .sep {{
    width: 1px;
    height: 16px;
    background: var(--border);
    margin: 0 2px;
  }}
  select, button {{
    font-family: inherit;
    font-size: 12px;
    color: var(--ink);
    background: var(--bg-surface);
    border: 1px solid var(--border-strong);
    border-radius: 5px;
    height: 26px;
    padding: 0 8px;
    cursor: pointer;
    outline: none;
    transition: background 120ms ease-out, border-color 120ms ease-out;
  }}
  select {{
    padding-right: 22px;
    appearance: none;
    -webkit-appearance: none;
    background-image: url("data:image/svg+xml,%3Csvg xmlns='http://www.w3.org/2000/svg' width='10' height='6' viewBox='0 0 10 6'%3E%3Cpath d='M1 1l4 4 4-4' fill='none' stroke='%2393A6B5' stroke-width='1.5' stroke-linecap='round' stroke-linejoin='round'/%3E%3C/svg%3E");
    background-repeat: no-repeat;
    background-position: right 7px center;
  }}
  select:hover, button:hover {{
    background-color: var(--bg-hover);
  }}
  select:focus-visible, button:focus-visible, input[type="range"]:focus-visible {{
    border-color: var(--accent);
    box-shadow: 0 0 0 1px var(--accent);
  }}
  button.toggle[aria-pressed="true"] {{
    background: var(--accent-dim);
    border-color: var(--accent);
    color: var(--accent-ink);
    font-weight: 600;
  }}
  button.icon-btn {{
    padding: 0 7px;
    display: inline-flex;
    align-items: center;
    gap: 4px;
  }}
  .opacity-wrap {{
    display: inline-flex;
    align-items: center;
    gap: 5px;
  }}
  .opacity-wrap[hidden], .pose-wrap[hidden] {{
    display: none !important;
  }}
  input[type="range"] {{
    width: 68px;
    accent-color: var(--accent);
    cursor: pointer;
  }}
  .spacer {{
    flex: 1 1 auto;
  }}
  .viewport-wrap {{
    position: relative;
    flex: 1 1 auto;
    width: 100%;
    min-height: 120px;
    background: var(--bg-input);
  }}
  #viewport {{
    position: absolute;
    inset: 0;
    width: 100%;
    height: 100%;
  }}
  #viewport canvas {{
    width: 100% !important;
    height: 100% !important;
    display: block;
  }}
  .hud-bottom {{
    position: absolute;
    left: 10px;
    right: 10px;
    bottom: 8px;
    display: flex;
    align-items: center;
    justify-content: space-between;
    pointer-events: none;
    z-index: 15;
    gap: 8px;
  }}
  .badge {{
    background: var(--bg-panel);
    border: 1px solid var(--border);
    border-radius: 5px;
    padding: 4px 8px;
    color: var(--ink-secondary);
    font-size: 11.5px;
    max-width: 65%;
    white-space: nowrap;
    overflow: hidden;
    text-overflow: ellipsis;
  }}
  .badge strong {{
    color: var(--ink);
    font-weight: 600;
  }}
  .badge.toast {{
    border-color: var(--accent);
    color: var(--accent-ink);
    background: var(--accent-dim);
  }}
  .status-overlay {{
    position: absolute;
    inset: 0;
    display: flex;
    align-items: center;
    justify-content: center;
    background: var(--bg-input);
    color: var(--ink-secondary);
    font-size: 13px;
    z-index: 18;
    padding: 20px;
    text-align: center;
  }}
  .status-overlay[hidden] {{
    display: none !important;
  }}
</style>
<script src="/api/assets/3Dmol-min.js"></script>
</head>
<body>
<div class="shell">
  <div class="toolbar">
    <div class="ctrl-group pose-wrap" id="poseGroup" hidden>
      <span class="ctrl-label" id="poseGroupLabel">Pose</span>
      <button type="button" class="icon-btn toggle" id="playPauseBtn" title="Play / Pause trajectory" aria-label="Play or pause frames" aria-pressed="false">
        <svg id="playIcon" width="10" height="10" viewBox="0 0 10 10" fill="currentColor"><path d="M2.2 1.4L8.4 5 2.2 8.6V1.4z"/></svg>
        <svg id="pauseIcon" width="10" height="10" viewBox="0 0 10 10" fill="currentColor" hidden><rect x="2" y="1.5" width="2.2" height="7" rx="0.5"/><rect x="5.8" y="1.5" width="2.2" height="7" rx="0.5"/></svg>
      </button>
      <button type="button" class="icon-btn" id="prevPoseBtn" title="Previous frame / pose" aria-label="Previous pose">
        <svg width="10" height="10" viewBox="0 0 10 10" fill="none"><path d="M6.5 1.5L3 5l3.5 3.5" stroke="currentColor" stroke-width="1.5" stroke-linecap="round" stroke-linejoin="round"/></svg>
      </button>
      <input type="range" id="frameSlider" min="0" max="0" value="0" step="1" aria-label="Scrub trajectory frame" />
      <select id="poseSelect" aria-label="Select model pose or frame"></select>
      <button type="button" class="icon-btn" id="nextPoseBtn" title="Next frame / pose" aria-label="Next pose">
        <svg width="10" height="10" viewBox="0 0 10 10" fill="none"><path d="M3.5 1.5L7 5l-3.5 3.5" stroke="currentColor" stroke-width="1.5" stroke-linecap="round" stroke-linejoin="round"/></svg>
      </button>
      <select id="speedSelect" aria-label="Playback speed" title="Playback speed">
        <option value="250">4 fps</option>
        <option value="100" selected>10 fps</option>
        <option value="50">20 fps</option>
      </select>
      <span class="sep"></span>
    </div>

    <div class="ctrl-group">
      <span class="ctrl-label">Style</span>
      <select id="styleSelect" aria-label="3D representation style">
        <option value="cartoon">Cartoon</option>
        <option value="surface">Surface (SES)</option>
        <option value="cartoon_surface">Cartoon + Surface</option>
        <option value="stick">Ball &amp; Stick</option>
        <option value="sphere">Spacefill (VDW)</option>
      </select>
    </div>

    <div class="ctrl-group">
      <span class="ctrl-label">Color</span>
      <select id="colorSelect" aria-label="Coloring scheme">
        <option value="chain">By Chain</option>
        <option value="spectrum">Spectrum (N-C)</option>
        <option value="hydro">Hydrophobicity</option>
        <option value="bfactor">B-factor / pLDDT</option>
        <option value="elem">Element (CPK)</option>
      </select>
    </div>

    <div class="opacity-wrap" id="opacityWrap" hidden>
      <span class="ctrl-label">Surface</span>
      <input type="range" id="opacityRange" min="35" max="100" step="5" value="85" aria-label="Surface opacity">
      <span class="ctrl-label" id="opacityLabel">85%</span>
    </div>

    <span class="sep"></span>

    <button type="button" class="toggle" id="ligandsBtn" aria-pressed="true" title="Highlight non-water ligands as sticks">Ligands</button>
    <button type="button" class="toggle" id="pocketBtn" aria-pressed="false" title="Show binding-pocket sidechains within 4.5 Å of ligand">Pocket &lt;4.5Å</button>
    <button type="button" class="toggle" id="hbondsBtn" aria-pressed="false" title="Show polar contacts (2.2–3.5 Å) between ligand and receptor">H-Bonds</button>
    <button type="button" class="toggle" id="spinBtn" aria-pressed="false" title="Continuous turntable rotation">Spin</button>

    <div class="spacer"></div>

    <button type="button" id="focusLigandBtn" hidden title="Zoom camera into docked ligand pocket">Focus Ligand</button>
    <button type="button" id="resetBtn" title="Reset camera view">Reset</button>
    <button type="button" id="pngBtn" title="Save high-resolution PNG into run folder">Save PNG</button>
  </div>

  <div class="viewport-wrap">
    <div id="viewport"></div>
    <div class="status-overlay" id="statusOverlay">Loading 3D molecular structure…</div>
    <div class="hud-bottom">
      <div class="badge" id="atomBadge">Drag to rotate · Scroll to zoom · Right-drag to pan · Hover atom to inspect</div>
      <div class="badge toast" id="toastBadge" hidden></div>
    </div>
  </div>
</div>

<script>
(function() {{
  const CFG = {cfg_json};
  const CHAIN_PALETTE = [
    "#10B981", "#3B82F6", "#F59E0B", "#EC4899",
    "#8B5CF6", "#14B8A6", "#F97316", "#06B6D4"
  ];
  const KD_HYDRO = {{
    ILE: 1.00, VAL: 0.97, LEU: 0.92, PHE: 0.81, CYS: 0.78, MET: 0.71,
    ALA: 0.70, GLY: 0.46, THR: 0.42, SER: 0.41, TRP: 0.40, TYR: 0.36,
    PRO: 0.32, HIS: 0.14, GLU: 0.11, GLN: 0.11, ASP: 0.11, ASN: 0.11,
    LYS: 0.07, ARG: 0.00
  }};
  const WATER_NAMES = new Set(["HOH", "WAT", "DOD", "H2O"]);
  const POLAR_ELEMS = new Set(["N", "O", "S", "F"]);

  const styleSelect = document.getElementById("styleSelect");
  const colorSelect = document.getElementById("colorSelect");
  const opacityWrap = document.getElementById("opacityWrap");
  const opacityRange = document.getElementById("opacityRange");
  const opacityLabel = document.getElementById("opacityLabel");
  const ligandsBtn = document.getElementById("ligandsBtn");
  const pocketBtn = document.getElementById("pocketBtn");
  const hbondsBtn = document.getElementById("hbondsBtn");
  const spinBtn = document.getElementById("spinBtn");
  const focusLigandBtn = document.getElementById("focusLigandBtn");
  const resetBtn = document.getElementById("resetBtn");
  const pngBtn = document.getElementById("pngBtn");
  const poseGroup = document.getElementById("poseGroup");
  const poseGroupLabel = document.getElementById("poseGroupLabel");
  const playPauseBtn = document.getElementById("playPauseBtn");
  const playIcon = document.getElementById("playIcon");
  const pauseIcon = document.getElementById("pauseIcon");
  const frameSlider = document.getElementById("frameSlider");
  const poseSelect = document.getElementById("poseSelect");
  const prevPoseBtn = document.getElementById("prevPoseBtn");
  const nextPoseBtn = document.getElementById("nextPoseBtn");
  const speedSelect = document.getElementById("speedSelect");
  const statusOverlay = document.getElementById("statusOverlay");
  const atomBadge = document.getElementById("atomBadge");
  const toastBadge = document.getElementById("toastBadge");

  styleSelect.value = CFG.defaultStyle;
  colorSelect.value = CFG.defaultColor;

  let viewer = null;
  let model = null;
  let chainOrder = [];
  let bMin = 0.0;
  let bMax = 100.0;
  let surfaceReqId = 0;
  let toastTimer = null;

  function showToast(msg) {{
    toastBadge.textContent = msg;
    toastBadge.hidden = false;
    if (toastTimer) clearTimeout(toastTimer);
    toastTimer = setTimeout(() => {{ toastBadge.hidden = true; }}, 3400);
  }}

  function lerpHex(c1, c2, t) {{
    const u = Math.max(0, Math.min(1, t));
    const r = Math.round(c1[0] + (c2[0] - c1[0]) * u);
    const g = Math.round(c1[1] + (c2[1] - c1[1]) * u);
    const b = Math.round(c1[2] + (c2[2] - c1[2]) * u);
    return "#" + [r, g, b].map(v => v.toString(16).padStart(2, "0")).join("");
  }}

  function hydroColor(resn) {{
    const h = KD_HYDRO[(resn || "").toUpperCase()];
    const v = (h === undefined) ? 0.48 : h;
    if (v < 0.5) {{
      return lerpHex([37, 99, 235], [226, 232, 240], v * 2.0);
    }}
    return lerpHex([226, 232, 240], [234, 88, 12], (v - 0.5) * 2.0);
  }}

  function bfactorColor(b) {{
    const span = Math.max(1e-3, bMax - bMin);
    const t = Math.max(0, Math.min(1, ((b || 0) - bMin) / span));
    if (t < 0.5) {{
      return lerpHex([239, 68, 68], [245, 158, 11], t * 2.0);
    }}
    return lerpHex([245, 158, 11], [59, 130, 246], (t - 0.5) * 2.0);
  }}

  function chainColor(ch) {{
    let idx = chainOrder.indexOf(ch || "A");
    if (idx < 0) idx = 0;
    return CHAIN_PALETTE[idx % CHAIN_PALETTE.length];
  }}

  function makeColorSpec(scheme) {{
    if (scheme === "spectrum") return {{ color: "spectrum" }};
    if (scheme === "elem") return {{ colorscheme: "Jmol" }};
    if (scheme === "hydro") {{
      return {{ colorfunc: function(atom) {{ return hydroColor(atom.resn); }} }};
    }}
    if (scheme === "bfactor") {{
      return {{ colorfunc: function(atom) {{ return bfactorColor(atom.b); }} }};
    }}
    return {{ colorfunc: function(atom) {{ return chainColor(atom.chain); }} }};
  }}

  function isPressed(btn) {{
    return btn.getAttribute("aria-pressed") === "true";
  }}

  function setPressed(btn, val) {{
    btn.setAttribute("aria-pressed", val ? "true" : "false");
  }}

  function getActiveAtoms() {{
    if (!model) return [];
    return model.selectedAtoms({{}});
  }}

  function splitPolymerAndLigands(atoms) {{
    const polymer = [];
    const ligands = [];
    for (const a of atoms) {{
      const resn = (a.resn || "").toUpperCase();
      if (WATER_NAMES.has(resn)) continue;
      if (!CFG.hasPolymer || a.hetflag) {{
        ligands.push(a);
      }} else {{
        polymer.push(a);
      }}
    }}
    return {{ polymer, ligands }};
  }}

  function analyzeFrame() {{
    const atoms = getActiveAtoms();
    const chains = [];
    let minB = Infinity;
    let maxB = -Infinity;
    for (const a of atoms) {{
      const ch = a.chain || "A";
      if (!chains.includes(ch)) chains.push(ch);
      if (typeof a.b === "number" && Number.isFinite(a.b)) {{
        if (a.b < minB) minB = a.b;
        if (a.b > maxB) maxB = a.b;
      }}
    }}
    chainOrder = chains;
    bMin = Number.isFinite(minB) ? minB : 0.0;
    bMax = Number.isFinite(maxB) && maxB > minB ? maxB : bMin + 100.0;

    const split = splitPolymerAndLigands(atoms);
    const hasLig = split.ligands.length > 0 && split.polymer.length > 0;
    focusLigandBtn.hidden = !hasLig;
    pocketBtn.disabled = !hasLig;
    hbondsBtn.disabled = !hasLig;
  }}

  function drawPolarContacts(polymer, ligands) {{
    let count = 0;
    for (const lig of ligands) {{
      const le = (lig.elem || "").toUpperCase();
      if (!POLAR_ELEMS.has(le)) continue;
      for (const rec of polymer) {{
        const re = (rec.elem || "").toUpperCase();
        if (!POLAR_ELEMS.has(re)) continue;
        const dx = lig.x - rec.x;
        const dy = lig.y - rec.y;
        const dz = lig.z - rec.z;
        const d2 = dx * dx + dy * dy + dz * dz;
        if (d2 >= 4.84 && d2 <= 12.25) {{
          viewer.addCylinder({{
            start: {{ x: lig.x, y: lig.y, z: lig.z }},
            end: {{ x: rec.x, y: rec.y, z: rec.z }},
            radius: 0.07,
            dashed: true,
            dashLength: 0.25,
            gapLength: 0.18,
            fromCap: 1,
            toCap: 1,
            color: "#38BDF8"
          }});
          count++;
        }}
      }}
    }}
    return count;
  }}

  function findPocketResidues(polymer, ligands, cutoff) {{
    const cut2 = cutoff * cutoff;
    const hitKeys = new Set();
    for (const rec of polymer) {{
      if ((rec.elem || "").toUpperCase() === "H") continue;
      for (const lig of ligands) {{
        if ((lig.elem || "").toUpperCase() === "H") continue;
        const dx = lig.x - rec.x;
        const dy = lig.y - rec.y;
        const dz = lig.z - rec.z;
        if (dx * dx + dy * dy + dz * dz <= cut2) {{
          hitKeys.add((rec.chain || "") + ":" + rec.resi);
          break;
        }}
      }}
    }}
    return hitKeys;
  }}

  function applyScene() {{
    if (!viewer || !model) return;
    const reqId = ++surfaceReqId;
    viewer.removeAllSurfaces();
    viewer.removeAllShapes();
    viewer.removeAllLabels();

    const style = styleSelect.value;
    const colorScheme = colorSelect.value;
    const showSurface = (style === "surface" || style === "cartoon_surface");
    opacityWrap.hidden = !showSurface;

    const opacity = parseInt(opacityRange.value, 10) / 100.0;
    opacityLabel.textContent = opacityRange.value + "%";

    const cSpec = makeColorSpec(colorScheme);
    viewer.setStyle({{}}, {{}});

    const atoms = getActiveAtoms();
    const {{ polymer, ligands }} = splitPolymerAndLigands(atoms);
    const polymerSel = polymer.length > 0 ? {{ hetflag: false }} : {{}};

    if (polymer.length > 0) {{
      if (style === "cartoon" || style === "cartoon_surface") {{
        viewer.setStyle(polymerSel, {{
          cartoon: Object.assign({{ arrows: true, tubes: false, thickness: 0.32 }}, cSpec)
        }});
      }} else if (style === "stick") {{
        viewer.setStyle(polymerSel, {{
          stick: Object.assign({{ radius: 0.16 }}, cSpec),
          sphere: Object.assign({{ scale: 0.24 }}, cSpec)
        }});
      }} else if (style === "sphere") {{
        viewer.setStyle(polymerSel, {{
          sphere: Object.assign({{ scale: 0.85 }}, cSpec)
        }});
      }} else if (style === "surface") {{
        // Faint underlying trace so surface clip/translucency always reveals secondary structure context
        viewer.setStyle(polymerSel, {{
          cartoon: Object.assign({{ arrows: true, opacity: opacity < 0.98 ? 0.85 : 0.0 }}, cSpec)
        }});
      }}
    }} else {{
      // Pure small-molecule / ligand file (.sdf, .mol2, ligand .pdbqt) or point-grid surface
      const nonPolyColor = (colorScheme === "elem") ? {{ colorscheme: "Jmol" }} : cSpec;
      const sphereScale = CFG.isPointGrid ? 0.24 : 0.82;
      const molStyle = (style === "sphere")
        ? {{ sphere: Object.assign({{ scale: sphereScale }}, nonPolyColor) }}
        : {{ stick: Object.assign({{ radius: 0.20 }}, nonPolyColor), sphere: Object.assign({{ scale: 0.28 }}, nonPolyColor) }};
      viewer.setStyle({{}}, molStyle);
    }}

    if (ligands.length > 0 && polymer.length > 0 && isPressed(ligandsBtn)) {{
      const ligSel = {{ hetflag: true, not: {{ resn: ["HOH", "WAT", "DOD", "H2O"] }} }};
      viewer.setStyle(ligSel, {{
        stick: {{ radius: 0.22, colorscheme: "greenCarbon" }},
        sphere: {{ scale: 0.28, colorscheme: "greenCarbon" }}
      }});
    }}

    if (ligands.length > 0 && polymer.length > 0 && isPressed(pocketBtn)) {{
      const hitKeys = findPocketResidues(polymer, ligands, 4.5);
      if (hitKeys.size > 0) {{
        const pocketSel = {{
          predicate: function(a) {{
            return !a.hetflag && hitKeys.has((a.chain || "") + ":" + a.resi);
          }}
        }};
        viewer.addStyle(pocketSel, {{
          stick: {{ radius: 0.14, colorscheme: "Jmol" }}
        }});
        const labeled = new Set();
        for (const a of polymer) {{
          const key = (a.chain || "") + ":" + a.resi;
          if (a.atom === "CA" && hitKeys.has(key) && !labeled.has(key) && labeled.size < 18) {{
            labeled.add(key);
            viewer.addLabel(a.resn + " " + a.resi, {{
              position: {{ x: a.x, y: a.y, z: a.z }},
              fontSize: 10.5,
              fontColor: CFG.isDark ? "#EAF1F0" : "#0F172A",
              backgroundColor: CFG.isDark ? "#151C23" : "#FFFFFF",
              backgroundOpacity: 0.82,
              borderColor: CFG.isDark ? "#334454" : "#94A3B8",
              borderThickness: 1
            }});
          }}
        }}
      }}
    }}

    if (ligands.length > 0 && polymer.length > 0 && isPressed(hbondsBtn)) {{
      drawPolarContacts(polymer, ligands);
    }}

    // Hide crystallographic waters
    viewer.setStyle({{ resn: ["HOH", "WAT", "DOD", "H2O"] }}, {{}});

    if (showSurface) {{
      const surfTarget = polymer.length > 0
        ? {{ hetflag: false, not: {{ resn: ["HOH", "WAT", "DOD", "H2O"] }} }}
        : {{ not: {{ resn: ["HOH", "WAT", "DOD", "H2O"] }} }};
      const surfSpec = Object.assign({{ opacity: opacity }}, makeColorSpec(colorScheme));
      setTimeout(() => {{
        if (reqId !== surfaceReqId) return;
        viewer.addSurface($3Dmol.SurfaceType.MS, surfSpec, surfTarget);
        viewer.render();
      }}, 10);
    }}

    viewer.render();
  }}

  let isPointerDragging = false;
  const viewportEl = document.getElementById("viewport");
  if (viewportEl) {{
    viewportEl.addEventListener("pointerdown", () => {{ isPointerDragging = true; }});
    window.addEventListener("pointerup", () => {{ isPointerDragging = false; }});
    window.addEventListener("pointercancel", () => {{ isPointerDragging = false; }});
  }}

  function bindHover() {{
    if (!viewer) return;
    viewer.hoverDuration = 140;
    viewer.setHoverable({{ not: {{ elem: "H" }} }}, true, function(atom) {{
      if (!atom || isPointerDragging) return;
      const chainTxt = atom.chain ? (" · Chain " + atom.chain) : "";
      const bTxt = (typeof atom.b === "number" && atom.b !== 0) ? (" · B " + atom.b.toFixed(1)) : "";
      atomBadge.innerHTML =
        "<strong>" + (atom.resn || "MOL") + " " + (atom.resi || "") + "</strong>" +
        chainTxt + " · Atom " + (atom.atom || atom.elem || "") +
        " (" + (atom.elem || "") + ")" + bTxt;
    }}, function() {{
      if (!isPointerDragging) {{
        atomBadge.textContent = "Drag to rotate · Scroll to zoom · Right-drag to pan · Hover atom to inspect";
      }}
    }});
  }}

  styleSelect.addEventListener("change", () => {{
    if (styleSelect.value === "cartoon_surface" && parseInt(opacityRange.value, 10) > 75) {{
      opacityRange.value = "60";
    }} else if (styleSelect.value === "surface" && parseInt(opacityRange.value, 10) < 75) {{
      opacityRange.value = "92";
    }}
    applyScene();
  }});
  colorSelect.addEventListener("change", applyScene);
  opacityRange.addEventListener("input", () => {{
    opacityLabel.textContent = opacityRange.value + "%";
  }});
  opacityRange.addEventListener("change", applyScene);

  [ligandsBtn, pocketBtn, hbondsBtn].forEach(btn => {{
    btn.addEventListener("click", () => {{
      if (btn.disabled) return;
      setPressed(btn, !isPressed(btn));
      applyScene();
    }});
  }});

  spinBtn.addEventListener("click", () => {{
    const next = !isPressed(spinBtn);
    setPressed(spinBtn, next);
    if (viewer) viewer.spin(next ? "y" : false, 0.6);
  }});

  focusLigandBtn.addEventListener("click", () => {{
    if (!viewer) return;
    viewer.zoomTo({{ hetflag: true, not: {{ resn: ["HOH", "WAT", "DOD", "H2O"] }} }}, 350);
  }});

  resetBtn.addEventListener("click", () => {{
    if (!viewer) return;
    viewer.zoomTo({{}}, 300);
  }});

  pngBtn.addEventListener("click", async () => {{
    if (!viewer) return;
    try {{
      const uri = viewer.pngURI();
      const resp = await fetch("/api/viewer/snapshot", {{
        method: "POST",
        headers: {{ "Content-Type": "application/json" }},
        body: JSON.stringify({{
          run: CFG.runId,
          filename: CFG.filename,
          data_url: uri
        }})
      }});
      const payload = await resp.json();
      if (resp.ok && payload.saved_name) {{
        showToast("Saved " + payload.saved_name + " to run folder");
      }} else {{
        showToast(payload.error || "Could not save PNG");
      }}
    }} catch (err) {{
      showToast("Snapshot failed: " + err);
    }}
  }});

  let playTimer = null;

  function setPlayState(playing) {{
    if (playTimer) {{
      clearInterval(playTimer);
      playTimer = null;
    }}
    playPauseBtn.setAttribute("aria-pressed", playing ? "true" : "false");
    playIcon.hidden = playing;
    pauseIcon.hidden = !playing;
    if (playing && poseSelect.options.length > 1) {{
      const intervalMs = parseInt(speedSelect.value, 10) || 100;
      playTimer = setInterval(() => {{
        const n = poseSelect.options.length;
        if (n <= 1) {{ setPlayState(false); return; }}
        const nextIdx = (poseSelect.selectedIndex + 1) % n;
        setPoseFrame(nextIdx, true);
      }}, intervalMs);
    }}
  }}

  function setPoseFrame(frameIdx, isPlayback) {{
    if (!viewer || !model) return;
    const clamped = Math.max(0, Math.min(frameIdx, Math.max(0, poseSelect.options.length - 1)));
    poseSelect.selectedIndex = clamped;
    frameSlider.value = String(clamped);
    viewer.setFrame(clamped);
    if (isPlayback) {{
      const style = styleSelect.value;
      const hasDynamicOverlay = (isPressed(hbondsBtn) || isPressed(pocketBtn))
        && style !== "surface" && style !== "cartoon_surface";
      if (hasDynamicOverlay) {{
        applyScene();
      }} else {{
        viewer.render();
      }}
    }} else {{
      analyzeFrame();
      applyScene();
    }}
  }}

  playPauseBtn.addEventListener("click", () => {{
    const next = !isPressed(playPauseBtn);
    setPlayState(next);
    if (!next) {{
      setPoseFrame(poseSelect.selectedIndex, false);
    }}
  }});
  speedSelect.addEventListener("change", () => {{
    if (isPressed(playPauseBtn)) setPlayState(true);
  }});
  frameSlider.addEventListener("input", () => {{
    if (isPressed(playPauseBtn)) setPlayState(false);
    setPoseFrame(parseInt(frameSlider.value, 10) || 0, false);
  }});
  poseSelect.addEventListener("change", () => {{
    if (isPressed(playPauseBtn)) setPlayState(false);
    setPoseFrame(parseInt(poseSelect.value, 10) || 0, false);
  }});
  prevPoseBtn.addEventListener("click", () => {{
    if (isPressed(playPauseBtn)) setPlayState(false);
    const n = poseSelect.options.length;
    if (n <= 1) return;
    const idx = (poseSelect.selectedIndex - 1 + n) % n;
    setPoseFrame(idx, false);
  }});
  nextPoseBtn.addEventListener("click", () => {{
    if (isPressed(playPauseBtn)) setPlayState(false);
    const n = poseSelect.options.length;
    if (n <= 1) return;
    const idx = (poseSelect.selectedIndex + 1) % n;
    setPoseFrame(idx, false);
  }});
  window.addEventListener("beforeunload", () => {{ setPlayState(false); }});

  let resizeSettleTimer = 0;
  function syncCanvasSize() {{
    if (viewer) {{
      viewer.resize();
      viewer.render();
    }}
  }}
  window.addEventListener("resize", () => {{
    // Only resync the WebGL backing buffer once resizing settles; CSS width/height
    // 100% scales the GPU canvas smoothly at zero cost while dragging window edges.
    if (resizeSettleTimer) clearTimeout(resizeSettleTimer);
    resizeSettleTimer = setTimeout(() => {{
      resizeSettleTimer = 0;
      syncCanvasSize();
    }}, 90);
  }});

  async function init() {{
    if (typeof $3Dmol === "undefined") {{
      statusOverlay.textContent = "3Dmol.js library failed to load.";
      return;
    }}
    try {{
      const resp = await fetch(CFG.rawUrl);
      if (!resp.ok) {{
        throw new Error("HTTP " + resp.status);
      }}
      const rawData = await resp.text();
      viewer = $3Dmol.createViewer(document.getElementById("viewport"), {{
        backgroundColor: CFG.bgHex,
        antialias: false,
        cartoonQuality: 5
      }});
      if (viewer && viewer.renderer && typeof viewer.renderer.setSize === "function") {{
        const origSetSize = viewer.renderer.setSize.bind(viewer.renderer);
        viewer.renderer.setSize = function(w, h) {{
          const origDprDesc = Object.getOwnPropertyDescriptor(window, "devicePixelRatio");
          const rawDpr = Number(window.devicePixelRatio || 1);
          const cappedDpr = (w * h > 1200000) ? 1.0 : Math.min(rawDpr, 1.5);
          try {{
            Object.defineProperty(window, "devicePixelRatio", {{
              configurable: true,
              get: () => cappedDpr
            }});
            return origSetSize(w, h);
          }} finally {{
            if (origDprDesc) {{
              Object.defineProperty(window, "devicePixelRatio", origDprDesc);
            }} else {{
              delete window.devicePixelRatio;
            }}
          }}
        }};
        const vp = document.getElementById("viewport");
        if (vp && vp.clientWidth > 0 && vp.clientHeight > 0) {{
          viewer.resize();
        }}
      }}

      const hasMultiPoses = CFG.poseLabels && CFG.poseLabels.length > 1;
      if (hasMultiPoses) {{
        model = viewer.addModelsAsFrames(rawData, CFG.format);
        const totalFrames = (model && typeof model.getNumFrames === "function")
          ? Math.max(model.getNumFrames(), CFG.poseLabels.length)
          : CFG.poseLabels.length;
        poseSelect.innerHTML = "";
        for (let i = 0; i < totalFrames; i++) {{
          const opt = document.createElement("option");
          opt.value = String(i);
          opt.textContent = CFG.poseLabels[i] || ("Pose " + (i + 1));
          poseSelect.appendChild(opt);
        }}
        poseGroupLabel.textContent = (CFG.poseLabels[0] || "").startsWith("Frame ") ? "Frame" : "Pose";
        frameSlider.max = String(Math.max(0, totalFrames - 1));
        frameSlider.value = "0";
        poseGroup.hidden = false;
        viewer.setFrame(0);
      }} else {{
        model = viewer.addModel(rawData, CFG.format, {{ keepH: false }});
      }}

      analyzeFrame();
      bindHover();
      applyScene();
      viewer.zoomTo();
      viewer.render();
      statusOverlay.hidden = true;
    }} catch (err) {{
      statusOverlay.textContent = "Unable to load 3D structure: " + err.message;
    }}
  }}

  init();
}})();
</script>
</body>
</html>
"""

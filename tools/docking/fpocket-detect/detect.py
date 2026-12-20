"""fpocket Voronoi alpha-sphere pocket detector wrapper."""

from __future__ import annotations

import argparse
import json
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

_POCKET_HDR_RE = re.compile(r"^Pocket\s+(\d+)\s*:")


def _parse_info_txt(text: str) -> list[dict[str, Any]]:
    pockets: list[dict[str, Any]] = []
    cur: dict[str, Any] | None = None
    for raw in text.splitlines():
        line = raw.strip()
        if not line:
            continue
        m = _POCKET_HDR_RE.match(line)
        if m:
            if cur is not None:
                pockets.append(cur)
            cur = {"pocket_id": int(m.group(1)), "metrics": {}}
            continue
        if cur is not None and ":" in line:
            k, _, v = line.partition(":")
            try:
                cur["metrics"][k.strip()] = float(v.strip())
            except ValueError:
                pass
    if cur is not None:
        pockets.append(cur)
    return pockets


def _pocket_geometry(atm_pdb: Path) -> tuple[float, float, float, float, float, float]:
    xs: list[float] = []
    ys: list[float] = []
    zs: list[float] = []
    if atm_pdb.is_file():
        for raw in atm_pdb.read_text(encoding="utf-8", errors="replace").splitlines():
            if raw.startswith(("ATOM  ", "HETATM")) and len(raw) >= 54:
                try:
                    xs.append(float(raw[30:38]))
                    ys.append(float(raw[38:46]))
                    zs.append(float(raw[46:54]))
                except ValueError:
                    continue
    if not xs:
        return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    cx = sum(xs) / len(xs)
    cy = sum(ys) / len(ys)
    cz = sum(zs) / len(zs)
    return cx, cy, cz, (max(xs) - min(xs)), (max(ys) - min(ys)), (max(zs) - min(zs))


def main() -> int:
    parser = argparse.ArgumentParser(description="Run fpocket on a 3D structure.")
    parser.add_argument("--structure", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--pdb-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--min-asph", type=int, default=35)
    parser.add_argument("--min-rad", type=float, default=3.0)
    parser.add_argument("--max-rad", type=float, default=6.0)
    args = parser.parse_args()

    src = Path(args.structure)
    table_out = Path(args.table_out)
    pdb_out = Path(args.pdb_out)
    summary_out = Path(args.summary_out)
    for p in (table_out, pdb_out, summary_out):
        p.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        staged = work / f"target{src.suffix or '.pdb'}"
        shutil.copy2(src, staged)

        cmd = [
            "fpocket",
            "-f",
            str(staged),
            "-i",
            str(max(5, args.min_asph)),
            "-m",
            f"{args.min_rad:.2f}",
            "-M",
            f"{args.max_rad:.2f}",
        ]
        res = subprocess.run(cmd, cwd=work, shell=False, capture_output=True, text=True)
        if res.returncode != 0:
            msg = res.stderr.strip() or res.stdout.strip() or f"exit code {res.returncode}"
            print(f"fpocket failed: {msg}", file=sys.stderr)
            return res.returncode or 1

        out_dir = work / f"{staged.stem}_out"
        info_txt = out_dir / f"{staged.stem}_info.txt"
        out_pdb = out_dir / f"{staged.stem}_out.pdb"

        if out_pdb.is_file():
            shutil.copy2(out_pdb, pdb_out)
        else:
            shutil.copy2(src, pdb_out)

        pockets = (
            _parse_info_txt(info_txt.read_text(encoding="utf-8", errors="replace"))
            if info_txt.is_file()
            else []
        )

        rows = [
            "pocket_rank\tscore\tdruggability_score\tvolume_a3\tnb_alpha_spheres\thydrophobicity_score\t"
            "polarity_score\tcenter_x\tcenter_y\tcenter_z\tsize_x\tsize_y\tsize_z\n"
        ]
        for pkt in pockets:
            pid = pkt["pocket_id"]
            m = pkt["metrics"]
            cx, cy, cz, sx, sy, sz = _pocket_geometry(out_dir / "pockets" / f"pocket{pid}_atm.pdb")
            rows.append(
                f"{pid}\t"
                f"{m.get('Score', 0.0):.4f}\t"
                f"{m.get('Druggability Score', 0.0):.4f}\t"
                f"{m.get('Volume', 0.0):.2f}\t"
                f"{int(round(m.get('Number of Alpha Spheres', 0.0)))}\t"
                f"{m.get('Hydrophobicity score', 0.0):.4f}\t"
                f"{m.get('Polarity score', 0.0):.2f}\t"
                f"{cx:.3f}\t{cy:.3f}\t{cz:.3f}\t{sx:.2f}\t{sy:.2f}\t{sz:.2f}\n"
            )
        table_out.write_text("".join(rows), encoding="utf-8")

        top_summary = pockets[0] if pockets else None
        summary = {
            "total_pockets": len(pockets),
            "min_alpha_spheres": args.min_asph,
            "top_pocket_score": top_summary["metrics"].get("Score", 0.0) if top_summary else None,
            "top_druggability_score": (
                top_summary["metrics"].get("Druggability Score", 0.0) if top_summary else None
            ),
        }
        summary_out.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print(f"fpocket detected {len(pockets)} candidate binding pocket(s).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

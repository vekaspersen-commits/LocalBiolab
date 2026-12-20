#!/usr/bin/env python3
"""PRODIGY protein-protein binding affinity predictor wrapper."""

from __future__ import annotations

import argparse
import csv
import json
import re
import subprocess
import sys
from pathlib import Path


def _parse_prodigy_output(stdout: str) -> dict[str, object]:
    metrics: dict[str, object] = {}
    for raw in stdout.splitlines():
        line = raw.strip()
        if not line.startswith("[++]"):
            continue
        body = line[4:].strip()
        if ":" not in body:
            continue
        key, _, val = body.partition(":")
        k = key.strip()
        v = val.strip()
        m_num = re.search(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", v)
        if "binding affinity" in k.lower():
            metrics["delta_g_kcal_mol"] = float(m_num.group(0)) if m_num else v
        elif "dissociation constant" in k.lower():
            metrics["kd_m"] = float(m_num.group(0)) if m_num else v
        elif "intermolecular contacts" in k.lower():
            metrics["intermolecular_contacts"] = int(float(m_num.group(0))) if m_num else v
        elif "charged-charged" in k.lower():
            metrics["charged_charged_contacts"] = int(float(m_num.group(0))) if m_num else v
        elif "charged-polar" in k.lower():
            metrics["charged_polar_contacts"] = int(float(m_num.group(0))) if m_num else v
        elif "charged-apolar" in k.lower():
            metrics["charged_apolar_contacts"] = int(float(m_num.group(0))) if m_num else v
        elif "polar-polar" in k.lower():
            metrics["polar_polar_contacts"] = int(float(m_num.group(0))) if m_num else v
        elif "apolar-polar" in k.lower():
            metrics["apolar_polar_contacts"] = int(float(m_num.group(0))) if m_num else v
        elif "apolar-apolar" in k.lower():
            metrics["apolar_apolar_contacts"] = int(float(m_num.group(0))) if m_num else v
        elif "apolar nis" in k.lower():
            metrics["apolar_nis_pct"] = float(m_num.group(0)) if m_num else v
        elif "charged nis" in k.lower():
            metrics["charged_nis_pct"] = float(m_num.group(0)) if m_num else v
    return metrics


def main() -> int:
    parser = argparse.ArgumentParser(description="Predict binding affinity with PRODIGY.")
    parser.add_argument("--input", required=True)
    parser.add_argument("--table-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--selection-a", default="A")
    parser.add_argument("--selection-b", default="B")
    parser.add_argument("--temperature", type=float, default=25.0)
    parser.add_argument("--distance-cutoff", type=float, default=5.5)
    parser.add_argument("--acc-threshold", type=float, default=0.05)
    args = parser.parse_args()

    src = Path(args.input)
    table_out = Path(args.table_out)
    summary_out = Path(args.summary_out)
    table_out.parent.mkdir(parents=True, exist_ok=True)
    summary_out.parent.mkdir(parents=True, exist_ok=True)

    sel_a = args.selection_a.strip() or "A"
    sel_b = args.selection_b.strip() or "B"

    cmd = [
        "prodigy",
        "--selection",
        sel_a,
        sel_b,
        "--temperature",
        str(args.temperature),
        "--distance-cutoff",
        str(args.distance_cutoff),
        "--acc-threshold",
        str(args.acc_threshold),
        str(src),
    ]
    res = subprocess.run(cmd, shell=False, capture_output=True, text=True)
    if res.returncode != 0:
        print(f"[prodigy-affinity] ERROR: {res.stderr.strip() or res.stdout.strip()}", file=sys.stderr)
        return res.returncode

    metrics = _parse_prodigy_output(res.stdout)
    with table_out.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["metric", "value"])
        writer.writerow(["selection_a", sel_a])
        writer.writerow(["selection_b", sel_b])
        writer.writerow(["temperature_c", args.temperature])
        for k, v in metrics.items():
            writer.writerow([k, v])

    summary = {
        "input_file": str(src),
        "selection_a": sel_a,
        "selection_b": sel_b,
        "temperature_c": args.temperature,
        "distance_cutoff_a": args.distance_cutoff,
        "acc_threshold": args.acc_threshold,
        **metrics,
    }
    summary_out.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(
        f"[prodigy-affinity] dG={metrics.get('delta_g_kcal_mol', 'NA')} kcal/mol | "
        f"Kd={metrics.get('kd_m', 'NA')} M"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

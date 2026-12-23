#!/usr/bin/env python3
"""Aggregate per-HOG evaluation JSONs into RealData_Comparison-compatible CSVs."""

import argparse
import csv
import json
from pathlib import Path
from typing import Any, Dict, List


def write_csv(rows: List[Dict[str, Any]], out_path: Path) -> None:
    """Write a list of uniform dictionaries to CSV sorted by ``hog_id``."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        out_path.write_text("", encoding="utf-8")
        return
    rows_sorted = sorted(rows, key=lambda r: str(r.get("hog_id", "")))
    fieldnames = list(rows_sorted[0].keys())
    with out_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows_sorted)


def main() -> None:
    """Merge all per-HOG evaluation JSONs into summary CSV files."""
    parser = argparse.ArgumentParser(description="Aggregate per-HOG benchmark results.")
    parser.add_argument("--eval-dir", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()

    sss_rows: List[Dict[str, Any]] = []
    tcs_rows: List[Dict[str, Any]] = []
    tcsr_rows: List[Dict[str, Any]] = []

    for json_path in sorted(args.eval_dir.glob("*.eval.json")):
        payload = json.loads(json_path.read_text(encoding="utf-8"))
        sss_rows.append(payload["sss"])
        tcs_rows.append(payload["tcs"])
        tcsr_rows.append(payload["tcsr"])

    write_csv(sss_rows, args.outdir / "hog_similarity_summary.csv")
    write_csv(tcs_rows, args.outdir / "dataset_tcs_summary.csv")
    write_csv(tcsr_rows, args.outdir / "dataset_tcsr_summary.csv")
    print(f"Aggregated {len(sss_rows)} HOGs into {args.outdir}")


if __name__ == "__main__":
    main()

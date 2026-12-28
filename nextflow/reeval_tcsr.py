#!/usr/bin/env python3
"""Fast parallel re-evaluation of TCSr / TCSr_norm / TCSr2 (and optional TCS) on existing trees."""

import argparse
import csv
from concurrent.futures import ProcessPoolExecutor, as_completed
import json
import math
from pathlib import Path
import sys
from typing import Any, Dict, List, Optional, Set, Tuple

BIN_DIR = Path(__file__).resolve().parent / "bin"
sys.path.insert(0, str(BIN_DIR))

from evaluate_hog import compute_tree_tcs, compute_tree_tcsr_metrics, load_taxa_lineages  # noqa: E402

METHODS = [
    ("msa_ml", "msa_iqtree2_mfp"),
    ("msa_fasttree", "msa_fasttree"),
    ("msa_nj_poisson", "msa_nj_poisson"),
    ("msa_nj_poisson_nni_spr", "msa_nj_poisson_nni_spr"),
    ("msa_nj_sss_linear", "msa_nj_sss_linear"),
    ("msa_nj_sss_linear_nni_spr", "msa_nj_sss_linear_nni_spr"),
    ("psa_nj_poisson", "psa_nj_poisson"),
    ("psa_nj_poisson_nni_spr", "psa_nj_poisson_nni_spr"),
    ("psa_nj_sss_linear", "psa_nj_sss_linear"),
    ("psa_nj_sss_linear_nni_spr", "psa_nj_sss_linear_nni_spr"),
    ("gs", "gs"),
]


def _eval_one_hog(
    args: Tuple[str, str, str, str, bool, List[Tuple[str, str]]]
) -> Tuple[Dict[str, Any], Optional[Dict[str, Any]]]:
    dataset, hog, outdir_str, taxa_str, skip_tcs, active_methods = args
    outdir = Path(outdir_str)
    taxa_map = load_taxa_lineages(Path(taxa_str))

    sss_path = outdir / "sss_per_hog" / f"{hog}.sss.json"
    sss_data: Dict[str, Any] = {}
    if sss_path.exists():
        sss_data = json.loads(sss_path.read_text(encoding="utf-8"))

    tcsr_row: Dict[str, Any] = {"dataset": dataset, "hog_id": hog, "max_penalty": 0}
    tcs_row: Optional[Dict[str, Any]] = None if skip_tcs else {"dataset": dataset, "hog_id": hog}

    for method, dirname in active_methods:
        tree_path = outdir / "trees" / dirname / f"{hog}.nwk"
        nwk = tree_path.read_text(encoding="utf-8") if tree_path.exists() else ""
        raw_r, norm_r, tcsr2, max_pen = compute_tree_tcsr_metrics(nwk, taxa_map)
        if max_pen > 0:
            tcsr_row["max_penalty"] = max_pen
        tcsr_row[f"tcsr_{method}"] = raw_r if not math.isnan(raw_r) else None
        tcsr_row[f"tcsr_norm_{method}"] = round(norm_r, 4) if not math.isnan(norm_r) else None
        tcsr_row[f"tcsr2_{method}"] = round(tcsr2, 4) if not math.isnan(tcsr2) else None

        if tcs_row is not None:
            tcs_val = compute_tree_tcs(nwk, taxa_map, method=method)
            tcs_row[f"tcs_{method}"] = round(tcs_val, 4) if not math.isnan(tcs_val) else None

    for key in ("mean_sss", "median_sss", "mean_identity"):
        tcsr_row[key] = sss_data.get(key)
        if tcs_row is not None:
            tcs_row[key] = sss_data.get(key)

    return tcsr_row, tcs_row


def _write_csv(rows: List[Dict[str, Any]], out_path: Path) -> None:
    if not rows:
        return
    rows_sorted = sorted(rows, key=lambda r: str(r["hog_id"]))
    with out_path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows_sorted[0].keys()))
        writer.writeheader()
        writer.writerows(rows_sorted)


def main() -> None:
    """Re-evaluate all existing trees in parallel and write corrected summary CSVs."""
    parser = argparse.ArgumentParser(description="Fast parallel re-evaluation of TCSr / TCSr2.")
    parser.add_argument("--dataset", choices=["euk", "bac"], required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--taxa-tsv", type=Path, default=None)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--include-tcs", action="store_true", help="Also recompute rooted TCS (slower due to MAD).")
    args = parser.parse_args()

    more_seqs_root = Path(__file__).resolve().parent.parent
    taxa_tsv = args.taxa_tsv or (more_seqs_root / "taxa" / f"{args.dataset}_taxa.tsv")
    trees_root = args.outdir / "trees"

    active_methods = [
        (m, d) for (m, d) in METHODS if (trees_root / d).is_dir()
    ]
    ref_dir = trees_root / "msa_fasttree"
    hogs = sorted(p.stem for p in ref_dir.glob("*.nwk"))
    print(f"[{args.dataset}] Re-evaluating {len(hogs)} HOGs across {len(active_methods)} methods (workers={args.workers})...")

    tasks = [
        (args.dataset, hog, str(args.outdir), str(taxa_tsv), not args.include_tcs, active_methods)
        for hog in hogs
    ]

    tcsr_rows: List[Dict[str, Any]] = []
    tcs_rows: List[Dict[str, Any]] = []
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        futures = [executor.submit(_eval_one_hog, t) for t in tasks]
        for idx, fut in enumerate(as_completed(futures), start=1):
            tr, ts = fut.result()
            tcsr_rows.append(tr)
            if ts is not None:
                tcs_rows.append(ts)
            if idx % 500 == 0 or idx == len(tasks):
                print(f"  progress: {idx}/{len(tasks)}")

    out_tcsr = args.outdir / "dataset_tcsr_summary.csv"
    _write_csv(tcsr_rows, out_tcsr)
    print(f"Wrote corrected TCSr/TCSr2 summary: {out_tcsr}")
    if tcs_rows:
        out_tcs = args.outdir / "dataset_tcs_summary.csv"
        _write_csv(tcs_rows, out_tcs)
        print(f"Wrote TCS summary: {out_tcs}")


if __name__ == "__main__":
    main()

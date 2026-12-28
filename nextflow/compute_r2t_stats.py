#!/usr/bin/env python3
"""Compute per-HOG Mean Root-to-Tip (R2T) evolutionary distance stats from Newick trees."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import toytree


def _calc_one_tree(args: Tuple[str, bool]) -> Dict[str, object]:
    tree_path_str, use_mad = args
    p = Path(tree_path_str)
    hog_id = p.stem
    try:
        t = toytree.tree(p.read_text(encoding="utf-8").strip())
        for node in t.treenode.traverse():
            if node.dist < 0:
                if hasattr(node, "_dist"):
                    node._dist = 0.0
                else:
                    node.dist = 0.0
        if use_mad:
            try:
                t = t.mod.root_on_minimal_ancestor_deviation()
            except Exception:
                try:
                    t = t.mod.root_on_midpoint()
                except Exception:
                    pass
        else:
            try:
                t = t.mod.root_on_midpoint()
            except Exception:
                pass

        r2t_vals: List[float] = []
        for leaf in t.treenode.iter_leaves():
            d = 0.0
            cur = leaf
            while cur is not None and cur is not t.treenode:
                d += max(0.0, float(cur.dist))
                cur = cur.up
            r2t_vals.append(d)

        arr = np.array(r2t_vals, dtype=float)
        min_v = float(arr.min())
        max_v = float(arr.max())
        ratio = (max_v / min_v) if min_v > 1e-6 else np.nan
        return {
            "hog_id": hog_id,
            "mean_r2t": round(float(arr.mean()), 6),
            "median_r2t": round(float(np.median(arr)), 6),
            "min_r2t": round(min_v, 6),
            "max_r2t": round(max_v, 6),
            "r2t_ratio": round(ratio, 4) if not np.isnan(ratio) else "",
        }
    except Exception:
        return {
            "hog_id": hog_id,
            "mean_r2t": "",
            "median_r2t": "",
            "min_r2t": "",
            "max_r2t": "",
            "r2t_ratio": "",
        }


def main() -> None:
    """Compute R2T statistics for all trees in a directory and write CSV."""
    parser = argparse.ArgumentParser(description="Compute per-HOG Mean R2T branch length stats.")
    parser.add_argument("--trees-dir", type=Path, required=True, help="Directory of *.nwk trees (e.g. msa_iqtree2_mfp).")
    parser.add_argument("--output", type=Path, required=True, help="Output CSV path (e.g. r2t_stats.csv).")
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--mad", action="store_true", help="Use MAD rooting (slower on huge trees; default: midpoint).")
    args = parser.parse_args()

    tree_files = sorted(args.trees_dir.glob("*.nwk"))
    print(f"Found {len(tree_files)} trees in {args.trees_dir} (rooting={'MAD' if args.mad else 'midpoint'})")

    rows: List[Dict[str, object]] = []
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        futures = [executor.submit(_calc_one_tree, (str(f), args.mad)) for f in tree_files]
        for idx, fut in enumerate(as_completed(futures), start=1):
            rows.append(fut.result())
            if idx % 500 == 0 or idx == len(tree_files):
                print(f"  progress: {idx}/{len(tree_files)}")

    rows.sort(key=lambda r: str(r["hog_id"]))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(
            fh,
            fieldnames=["hog_id", "mean_r2t", "median_r2t", "min_r2t", "max_r2t", "r2t_ratio"],
        )
        writer.writeheader()
        writer.writerows(rows)
    print(f"Saved: {args.output}")


if __name__ == "__main__":
    main()

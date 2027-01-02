#!/usr/bin/env python3
"""Verify that all expected Newick tree files exist, are non-corrupt, and parse cleanly."""

import argparse
from pathlib import Path
from typing import List, Tuple

import toytree


def check_method_dir(method_dir: Path, expected_hogs: List[str]) -> Tuple[int, List[str], List[str]]:
    """Check all expected HOG tree files in a single method directory.

    Parameters
    ----------
    method_dir : Path
        Directory containing ``<hog_id>.nwk`` files.
    expected_hogs : List[str]
        List of expected HOG IDs.

    Returns
    -------
    Tuple[int, List[str], List[str]]
        ``(valid_count, missing_hogs, corrupt_hogs)``.
    """
    valid = 0
    missing: List[str] = []
    corrupt: List[str] = []
    for hog in expected_hogs:
        p = method_dir / f"{hog}.nwk"
        if not p.exists():
            missing.append(hog)
            continue
        raw = p.read_bytes()
        if not raw or b"\x00" in raw:
            corrupt.append(hog)
            continue
        txt = raw.decode("utf-8", errors="replace").strip()
        if not txt:
            corrupt.append(hog)
            continue
        try:
            toytree.tree(txt)
            valid += 1
        except Exception:
            corrupt.append(hog)
    return valid, missing, corrupt


def main() -> None:
    """Verify all method tree directories under an output benchmark directory."""
    parser = argparse.ArgumentParser(description="Verify all Newick trees in a benchmark outdir.")
    parser.add_argument("--outdir", type=Path, required=True, help="Benchmark output directory (e.g., ../results/ds1_euk_benchmark).")
    args = parser.parse_args()

    msa_dir = args.outdir / "msa_linsi"
    trees_root = args.outdir / "trees"
    if not msa_dir.is_dir() or not trees_root.is_dir():
        raise SystemExit(f"Expected msa_linsi/ and trees/ under {args.outdir}")

    expected_hogs = sorted(p.name.replace(".msa.fa", "") for p in msa_dir.glob("*.msa.fa"))
    print(f"Benchmark: {args.outdir} (expected HOGs = {len(expected_hogs)})")

    for method_dir in sorted(p for p in trees_root.iterdir() if p.is_dir()):
        valid, missing, corrupt = check_method_dir(method_dir, expected_hogs)
        status = "OK" if (not missing and not corrupt) else "INCOMPLETE"
        print(
            f"  [{status:<10}] {method_dir.name:<28}: "
            f"valid={valid}/{len(expected_hogs)}, missing={len(missing)}, corrupt={len(corrupt)}"
        )
        if missing:
            print(f"    missing sample: {missing[:10]}")
        if corrupt:
            print(f"    corrupt sample: {corrupt[:10]}")


if __name__ == "__main__":
    main()

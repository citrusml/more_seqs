"""Evaluate how many single-copy / smaller sub-HOGs are obtained by OMA sub-HOG splitting."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
import statistics
from typing import Dict, List

from src.oma_hog_collector import (
    ProteinRecord,
    SubHogResult,
    fetch_species_proteins,
    load_species_codes,
    split_root_hog_by_subhogs,
)


def main() -> None:
    """Run OMA sub-HOG splitting analysis for 'bac' or 'euk'."""
    parser = argparse.ArgumentParser(description="Analyze OMA sub-HOG splitting.")
    parser.add_argument("--dataset", choices=["bac", "euk"], default="bac")
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()

    repo_root = Path(__file__).resolve().parent.parent
    more_seqs_dir = Path(__file__).resolve().parent
    taxa_tsv = more_seqs_dir / "taxa" / f"{args.dataset}_taxa.tsv"
    if not taxa_tsv.exists():
        taxa_tsv = repo_root / f"{args.dataset}_taxa.tsv"
    cache_dir = more_seqs_dir / "data" / f"oma_cache_{args.dataset}_subhog"
    results_dir = more_seqs_dir / "results"
    results_dir.mkdir(parents=True, exist_ok=True)

    species_codes = load_species_codes(taxa_tsv)
    all_records: List[ProteinRecord] = []

    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        futures = {
            executor.submit(fetch_species_proteins, code, cache_dir): code
            for code in species_codes
        }
        for idx, future in enumerate(as_completed(futures), start=1):
            code = futures[future]
            recs = future.result()
            all_records.extend(recs)
            if idx % 10 == 0 or idx == len(species_codes):
                print(f"[{idx:02d}/{len(species_codes)}] fetched {code}")

    grouped: Dict[str, List[ProteinRecord]] = {}
    for rec in all_records:
        if rec.root_hog_id:
            grouped.setdefault(rec.root_hog_id, []).append(rec)

    target_roots: List[str] = []
    for root_id, members in sorted(grouped.items()):
        sp_cnt = len({m.species_code for m in members})
        if sp_cnt < 20:
            continue
        if args.dataset == "euk" and not any(
            m.species_code == "HUMAN" and m.is_main_isoform for m in members
        ):
            continue
        target_roots.append(root_id)

    all_subhogs: List[SubHogResult] = []
    split_count = 0
    for root_id in target_roots:
        subhogs = split_root_hog_by_subhogs(root_id, grouped[root_id], min_species=20)
        if len(subhogs) > 1:
            split_count += 1
        all_subhogs.extend(subhogs)

    single_copy = [s for s in all_subhogs if s.is_single_copy]
    multi_copy = [s for s in all_subhogs if not s.is_single_copy]

    print(f"\n=== {args.dataset.upper()} OMA sub-HOG Splitting Summary ===")
    print(f"Input root HOGs (>=20 species): {len(target_roots):,}")
    print(f"Root HOGs split into >=2 sub-HOGs: {split_count:,}")
    print(f"Total terminal sub-HOGs (>=20 species): {len(all_subhogs):,}")
    print(f"  - Already single-copy (0 paralogs): {len(single_copy):,} ({len(single_copy)/len(all_subhogs)*100:.1f}%)")
    print(f"  - Still has shallow paralogs: {len(multi_copy):,} ({len(multi_copy)/len(all_subhogs)*100:.1f}%)")
    if all_subhogs:
        mem_counts = [s.member_count for s in all_subhogs]
        print(
            f"Sub-HOG member count: median={statistics.median(mem_counts):.1f}, "
            f"max={max(mem_counts):,}, total={sum(mem_counts):,}"
        )

    out_tsv = results_dir / f"{args.dataset}_subhog_splitting.tsv"
    lines = ["subhog_id\troot_hog_id\tspecies_count\tmember_count\tis_single_copy\n"]
    for s in all_subhogs:
        lines.append(
            f"{s.subhog_id}\t{s.root_hog_id}\t{s.species_count}\t"
            f"{s.member_count}\t{s.is_single_copy}\n"
        )
    out_tsv.write_text("".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()

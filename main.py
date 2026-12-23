"""Entrypoint for collecting and summarizing OMA HOGs under relaxed criteria."""

import argparse
from pathlib import Path
from typing import List

import matplotlib.pyplot as plt

from src.oma_hog_collector import (
    FilterStageStats,
    HogSummary,
    ProteinRecord,
    aggregate_hogs,
    evaluate_bacterial_filter_stages,
    evaluate_filter_stages,
    fetch_species_proteins,
    load_species_codes,
)


def write_stage_summary_tsv(
    stages: List[FilterStageStats],
    output_path: Path,
) -> None:
    """Write stage-by-stage HOG and sequence counts to a TSV file.

    Parameters
    ----------
    stages : List[FilterStageStats]
        Evaluated filtering stage statistics.
    output_path : Path
        Destination TSV path.
    """
    output_path.parent.mkdir(parents=True, exist_ok=True)
    header = (
        "stage_name\thog_count\ttotal_members\ttotal_unique_species_seqs\t"
        "median_members\tmax_members\tmedian_species\n"
    )
    lines = [header]
    for st in stages:
        lines.append(
            f"{st.stage_name}\t{st.hog_count}\t{st.total_members}\t"
            f"{st.total_unique_species_seqs}\t{st.median_members:.1f}\t"
            f"{st.max_members}\t{st.median_species:.1f}\n"
        )
    output_path.write_text("".join(lines), encoding="utf-8")


def write_filtered_hogs_tsv(
    hogs: List[HogSummary],
    output_path: Path,
) -> None:
    """Write filtered root HOG details to a TSV file.

    Parameters
    ----------
    hogs : List[HogSummary]
        Filtered root HOG summaries.
    output_path : Path
        Destination TSV path.
    """
    output_path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["root_hog_id\tspecies_count\tmember_count\tavg_length_aa\n"]
    for h in hogs:
        lines.append(
            f"{h.root_hog_id}\t{h.species_count}\t{h.member_count}\t"
            f"{h.avg_length:.2f}\n"
        )
    output_path.write_text("".join(lines), encoding="utf-8")


def plot_hog_distributions(
    hogs: List[HogSummary],
    output_path: Path,
    title_prefix: str = "",
) -> None:
    """Plot member-count and species-coverage distributions for filtered HOGs.

    Parameters
    ----------
    hogs : List[HogSummary]
        Root HOGs passing target criteria.
    output_path : Path
        Destination PNG path (saved at 300 DPI).
    title_prefix : str, optional
        Prefix for plot titles (e.g., ``"Bacteria: "``).
    """
    output_path.parent.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.size": 11, "axes.titlesize": 12, "axes.labelsize": 11})

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), dpi=300)

    species_counts = [h.species_count for h in hogs]
    axes[0].hist(species_counts, bins=range(20, 52), color="#2b6cb0", edgecolor="white")
    axes[0].set_title(f"{title_prefix}Species Coverage (n = {len(hogs):,} HOGs)")
    axes[0].set_xlabel("Number of Reference Species")
    axes[0].set_ylabel("Number of Root HOGs")

    member_counts = [min(h.member_count, 200) for h in hogs]
    axes[1].hist(member_counts, bins=40, color="#2f855a", edgecolor="white")
    axes[1].axvline(100, color="#c53030", linestyle="--", linewidth=1.5, label="PDF limit (<100)")
    axes[1].set_title(f"{title_prefix}Member Count in 50 Species (capped at 200)")
    axes[1].set_xlabel("Number of Members (sequences)")
    axes[1].set_ylabel("Number of Root HOGs")
    axes[1].legend()

    plt.tight_layout()
    fig.savefig(output_path, dpi=300)
    plt.close(fig)


def run_dataset(dataset: str) -> None:
    """Run the OMA HOG collection and summary pipeline for ``euk`` or ``bac``.

    Parameters
    ----------
    dataset : str
        Dataset identifier: ``"euk"`` or ``"bac"``.
    """
    repo_root = Path(__file__).resolve().parent.parent
    more_seqs_dir = Path(__file__).resolve().parent

    if dataset == "euk":
        taxa_tsv = more_seqs_dir / "taxa" / "euk_taxa.tsv"
        if not taxa_tsv.exists():
            taxa_tsv = repo_root / "euk_taxa.tsv"
        prefix = ""
        title_prefix = "Eukaryota: "
    elif dataset == "bac":
        taxa_tsv = more_seqs_dir / "taxa" / "bac_taxa.tsv"
        if not taxa_tsv.exists():
            taxa_tsv = repo_root / "bac_taxa.tsv"
        prefix = "bac_"
        title_prefix = "Bacteria: "
    else:
        raise ValueError(f"Unsupported dataset: {dataset}")

    cache_dir = more_seqs_dir / "data" / f"oma_cache_{dataset}"
    if dataset == "euk" and (more_seqs_dir / "data" / "oma_cache").exists():
        cache_dir = more_seqs_dir / "data" / "oma_cache"
    results_dir = more_seqs_dir / "results"

    species_codes = load_species_codes(taxa_tsv)
    print(f"Loaded {len(species_codes)} reference species from {taxa_tsv.name}")

    all_records: List[ProteinRecord] = []
    for idx, code in enumerate(species_codes, start=1):
        recs = fetch_species_proteins(code, cache_dir=cache_dir)
        all_records.extend(recs)
        print(f"[{idx:02d}/{len(species_codes)}] {code}: {len(recs):,} proteins")

    summaries = aggregate_hogs(all_records)
    if dataset == "euk":
        stages = evaluate_filter_stages(summaries)
        target_hogs = [
            h for h in summaries if h.has_human_main_isoform and h.species_count >= 20
        ]
    else:
        stages = evaluate_bacterial_filter_stages(summaries)
        target_hogs = [h for h in summaries if h.species_count >= 20]

    write_stage_summary_tsv(stages, results_dir / f"{prefix}hog_filtering_summary.tsv")
    write_filtered_hogs_tsv(
        target_hogs, results_dir / f"{prefix}filtered_hogs_ge20_species.tsv"
    )
    plot_hog_distributions(
        target_hogs,
        results_dir / f"{prefix}hog_size_distribution.png",
        title_prefix=title_prefix,
    )

    print(f"\n=== {title_prefix}Filtering Summary ===")
    for st in stages:
        print(
            f"{st.stage_name}: {st.hog_count:,} HOGs | "
            f"{st.total_members:,} total seqs | "
            f"{st.total_unique_species_seqs:,} 1-per-species seqs | "
            f"median members={st.median_members:.1f}, max={st.max_members}"
        )


def main() -> None:
    """Parse CLI arguments and run OMA HOG collection."""
    parser = argparse.ArgumentParser(description="Collect and summarize OMA root HOGs.")
    parser.add_argument(
        "--dataset",
        choices=["euk", "bac"],
        default="euk",
        help="Target dataset ('euk' or 'bac').",
    )
    args = parser.parse_args()
    run_dataset(args.dataset)


if __name__ == "__main__":
    main()

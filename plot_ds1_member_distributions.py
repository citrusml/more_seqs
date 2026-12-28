"""Plot member-count distributions for Dataset 1 (<= 500 members): Euk (4,009) and Bac (1,003)."""

from pathlib import Path
import statistics
from typing import List

import matplotlib.pyplot as plt


def load_member_counts(tsv_path: Path, max_members: int = 500) -> List[int]:
    """Load member counts <= ``max_members`` from ``*filtered_hogs_ge20_species.tsv``.

    Parameters
    ----------
    tsv_path : Path
        Path to TSV file with columns ``root_hog_id, species_count, member_count, avg_length_aa``.
    max_members : int, optional
        Maximum member count to retain (``sequences``), by default 500.

    Returns
    -------
    List[int]
        Member counts (``sequences``) for retained HOGs.
    """
    counts: List[int] = []
    with tsv_path.open("r", encoding="utf-8") as handle:
        next(handle)  # skip header
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            mem = int(parts[2])
            if mem <= max_members:
                counts.append(mem)
    return counts


def plot_ds1_distributions(
    euk_tsv: Path,
    bac_tsv: Path,
    output_path: Path,
    max_members: int = 500,
) -> None:
    """Create a 2-panel 300-DPI histogram of Dataset 1 member counts.

    Parameters
    ----------
    euk_tsv : Path
        Path to Eukaryota filtered HOGs TSV.
    bac_tsv : Path
        Path to Bacteria filtered HOGs TSV.
    output_path : Path
        Destination PNG file path (300 DPI).
    max_members : int, optional
        Upper member-count threshold (``sequences``), by default 500.
    """
    plt.rcParams.update(
        {
            "font.size": 11,
            "axes.titlesize": 12.5,
            "axes.labelsize": 11,
            "legend.fontsize": 9.5,
        }
    )

    euk_counts = load_member_counts(euk_tsv, max_members=max_members)
    bac_counts = load_member_counts(bac_tsv, max_members=max_members)

    fig, axes = plt.subplots(1, 2, figsize=(12.5, 4.8), dpi=300)
    bins = list(range(0, max_members + 20, 20))

    specs = [
        (f"Eukaryota DS1 (n = {len(euk_counts):,} HOGs)", euk_counts, "#2b6cb0", axes[0]),
        (f"Bacteria DS1 (n = {len(bac_counts):,} HOGs)", bac_counts, "#2f855a", axes[1]),
    ]

    for title, counts, color, ax in specs:
        med = statistics.median(counts)
        mean = statistics.mean(counts)
        ax.hist(counts, bins=bins, color=color, edgecolor="white", alpha=0.88)
        ax.axvline(med, color="#c53030", linestyle="--", linewidth=1.6, label=f"Median = {med:.1f}")
        ax.axvline(mean, color="#dd6b20", linestyle=":", linewidth=1.8, label=f"Mean = {mean:.1f}")
        ax.axvline(100, color="#4a5568", linestyle="-.", linewidth=1.1, alpha=0.8, label="100 seqs")
        ax.set_title(title)
        ax.set_xlabel("Number of Members (sequences)")
        ax.set_ylabel("Number of Root HOGs")
        ax.set_xlim(0, max_members)
        ax.grid(axis="y", linestyle=":", alpha=0.5)
        ax.legend(loc="upper right")

        print(
            f"{title}: min={min(counts)}, median={med:.1f}, mean={mean:.1f}, "
            f"max={max(counts)}, <=50={sum(c <= 50 for c in counts)}, "
            f"<=100={sum(c <= 100 for c in counts)}, <=200={sum(c <= 200 for c in counts)}, "
            f">200={sum(c > 200 for c in counts)}"
        )

    plt.tight_layout()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=300)
    plt.close(fig)
    print(f"Saved: {output_path}")


def main() -> None:
    """Generate the Dataset 1 member-count distribution plot."""
    results_dir = Path(__file__).resolve().parent / "results"
    plot_ds1_distributions(
        euk_tsv=results_dir / "filtered_hogs_ge20_species.tsv",
        bac_tsv=results_dir / "bac_filtered_hogs_ge20_species.tsv",
        output_path=results_dir / "ds1_member_distribution.png",
    )


if __name__ == "__main__":
    main()

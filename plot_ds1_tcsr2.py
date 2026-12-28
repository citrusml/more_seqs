"""Plot violin comparisons of TCSur (TCSr2) for Dataset 1 (Euk n=4,006, Bac n=1,002)."""

from pathlib import Path
from typing import List, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

MethodSpec = Tuple[str, str, str]

METHODS_3: List[MethodSpec] = [
    ("tcsr2_msa_ml", "MSA+ML", "#2980b9"),
    ("tcsr2_msa_nj_poisson", "MSA+NJ", "#e67e22"),
    ("tcsr2_psa_nj_poisson", "PSA+NJ", "#27ae60"),
]

METHODS_ALL: List[MethodSpec] = [
    ("tcsr2_msa_ml", "MSA+ML\n(IQ-TREE2)", "#2980b9"),
    ("tcsr2_msa_fasttree", "MSA+\nFastTree", "#5dade2"),
    ("tcsr2_msa_nj_poisson", "MSA+NJ\n(Poisson)", "#e67e22"),
    ("tcsr2_msa_nj_sss_linear", "MSA+NJ\n(SSS lin.)", "#f39c12"),
    ("tcsr2_psa_nj_poisson", "PSA+NJ\n(Poisson)", "#27ae60"),
    ("tcsr2_psa_nj_sss_linear", "PSA+NJ\n(SSS lin.)", "#16a085"),
    ("tcsr2_gs", "GS", "#c0392b"),
]


def _draw_violin_panel(
    ax: plt.Axes,
    df: pd.DataFrame,
    title: str,
    methods: List[MethodSpec],
    ylabel: str,
) -> None:
    """Draw violin plots with inner IQR bar, median line, and mean diamond."""
    cols = [m[0] for m in methods]
    paired = df.dropna(subset=cols)
    data = [paired[c].to_numpy(dtype=float) for c in cols]
    labels = [m[1] for m in methods]
    colors = [m[2] for m in methods]

    positions = np.arange(1, len(methods) + 1)
    vp = ax.violinplot(
        data,
        positions=positions,
        widths=0.72,
        showmeans=False,
        showmedians=False,
        showextrema=False,
    )
    for body, color in zip(vp["bodies"], colors):
        body.set_facecolor(color)
        body.set_edgecolor("#2d3748")
        body.set_alpha(0.62)
        body.set_linewidth(1.0)

    # Draw inner IQR thick bar, 5–95% thin whisker, and median tick
    for x, arr in zip(positions, data):
        q05, q25, med, q75, q95 = np.percentile(arr, [5, 25, 50, 75, 95])
        ax.plot([x, x], [q05, q95], color="#2d3748", linewidth=1.1, zorder=3)
        ax.plot([x, x], [q25, q75], color="#1a202c", linewidth=5.0, solid_capstyle="butt", zorder=3)
        ax.plot([x - 0.13, x + 0.13], [med, med], color="white", linewidth=1.8, zorder=4)

    means = [float(np.mean(arr)) for arr in data]
    ax.scatter(
        positions,
        means,
        marker="D",
        s=38,
        color="#f6e05e",
        edgecolor="#1a202c",
        linewidth=1.1,
        zorder=5,
        label="Mean",
    )

    ax.set_ylim(0.0, 1.09)
    for x, mu in zip(positions, means):
        ax.text(
            x,
            1.025,
            f"{mu:.3f}",
            ha="center",
            va="bottom",
            fontsize=8.5,
            fontweight="bold",
            color="#1a202c",
        )

    ax.set_xticks(positions)
    ax.set_xticklabels(labels)
    ax.set_ylabel(ylabel)
    ax.set_title(f"{title} (n = {len(paired):,} HOGs)")
    ax.grid(axis="y", linestyle=":", alpha=0.5)
    ax.legend(loc="lower left", fontsize=9)


def plot_violin_comparison(
    euk_csv: Path,
    bac_csv: Path,
    out_path: Path,
    methods: List[MethodSpec],
    figsize: Tuple[float, float],
) -> None:
    """Save a 2-panel (Eukaryota | Bacteria) TCSur (TCSr2) violin plot at 300 DPI."""
    plt.rcParams.update(
        {
            "font.size": 10.5,
            "axes.titlesize": 12,
            "axes.labelsize": 11,
        }
    )
    euk_df = pd.read_csv(euk_csv)
    bac_df = pd.read_csv(bac_csv)

    fig, axes = plt.subplots(1, 2, figsize=figsize, dpi=300)
    _draw_violin_panel(axes[0], euk_df, "Eukaryota DS1", methods, "TCSur (TCSr2)")
    _draw_violin_panel(axes[1], bac_df, "Bacteria DS1", methods, "TCSur (TCSr2)")

    plt.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    print(f"Saved: {out_path}")


def main() -> None:
    """Generate both 3-method and 7-method Dataset 1 TCSur (TCSr2) violin plots."""
    results_dir = Path(__file__).resolve().parent / "results"
    euk_csv = results_dir / "ds1_euk" / "dataset_tcsr_summary.csv"
    bac_csv = results_dir / "ds1_bac" / "dataset_tcsr_summary.csv"

    plot_violin_comparison(
        euk_csv,
        bac_csv,
        results_dir / "ds1_tcsr2_3methods_violin.png",
        METHODS_3,
        figsize=(9.5, 4.9),
    )
    plot_violin_comparison(
        euk_csv,
        bac_csv,
        results_dir / "ds1_tcsr2_all_methods_violin.png",
        METHODS_ALL,
        figsize=(13.5, 5.2),
    )


if __name__ == "__main__":
    main()

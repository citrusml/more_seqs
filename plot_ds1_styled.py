"""Generate slide-styled TCSur violin plots and 2D win-rate heatmaps for Dataset 1.

Matches the visual style of ``PhyloTree_Methods_Comparison/graph/plots/``:
  - ``real_4datasets_tcsur_2x2_no_gs.png`` (bounded KDE [0,1], IQR bar, median marker,
    paired Wilcoxon Holm-corrected brackets, Segoe UI / Cambria Math, #282828)
  - ``sss_seqlen_winrate_heatmap_2col.png`` (viridis 0–100%, % and W-T-L, All marginals)
"""

from __future__ import annotations

import itertools
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde, wilcoxon

METHODS_3: List[Tuple[str, str, str, str]] = [
    ("tcsr2_msa_ml", "MSA+ML", "#03AF7A", "s"),
    ("tcsr2_msa_nj_poisson", "MSA+NJ", "#005AFF", "^"),
    ("tcsr2_psa_nj_poisson", "PSA+NJ", "#FF4B00", "o"),
]

SEQLEN_BINS: List[Tuple[float, float, str]] = [
    (0.0, 200.0, "<200 aa"),
    (200.0, 350.0, "200–350 aa"),
    (350.0, 500.0, "350–500 aa"),
    (500.0, 1e9, "≥500 aa"),
]

SSS_BINS: List[Tuple[float, float, str]] = [
    (0.0, 0.2, "[0.0, 0.2)"),
    (0.2, 0.4, "[0.2, 0.4)"),
    (0.4, 0.6, "[0.4, 0.6)"),
    (0.6, 0.8, "[0.6, 0.8)"),
    (0.8, 1.0001, "[0.8, 1.0]"),
]

MEMBER_BINS: List[Tuple[float, float, str]] = [
    (20.0, 30.0, "[20, 30)"),
    (30.0, 50.0, "[30, 50)"),
    (50.0, 100.0, "[50, 100)"),
    (100.0, 200.0, "[100, 200)"),
    (200.0, 1e9, "≥200"),
]

R2T_BINS: List[Tuple[float, float, str]] = [
    (0.0, 0.5, "[0, 0.5)"),
    (0.5, 1.0, "[0.5, 1)"),
    (1.0, 1.5, "[1, 1.5)"),
    (1.5, 2.0, "[1.5, 2)"),
    (2.0, 1e9, "≥2"),
]


def _register_slide_fonts() -> bool:
    """Register cached Segoe UI / Cambria fonts matching PhyloTree_Methods_Comparison."""
    cache_dir = Path.home() / ".cache" / "phylotree_fonts"
    font_paths = [
        cache_dir / "Segoe_UI_Regular.ttf",
        cache_dir / "Cambria.ttf",
        cache_dir / "Cambria_Math.ttf",
        Path("/Applications/Microsoft PowerPoint.app/Contents/Resources/DFonts/Cambriai.ttf"),
        Path("/Applications/Microsoft PowerPoint.app/Contents/Resources/DFonts/Cambriab.ttf"),
    ]
    loaded_segoe = False
    for fp in font_paths:
        if fp.exists():
            fm.fontManager.addfont(str(fp))
            if "Segoe_UI" in fp.name:
                loaded_segoe = True
    return loaded_segoe


def _setup_style() -> None:
    """Apply slide-ready font and color defaults."""
    has_segoe = _register_slide_fonts()
    text_color = "#282828"
    rc = {
        "font.size": 15,
        "axes.titlesize": 24,
        "axes.labelsize": 20,
        "xtick.labelsize": 16,
        "ytick.labelsize": 16,
        "text.color": text_color,
        "axes.labelcolor": text_color,
        "axes.edgecolor": text_color,
        "xtick.color": text_color,
        "ytick.color": text_color,
        "figure.dpi": 300,
        "savefig.dpi": 300,
    }
    if has_segoe:
        rc.update(
            {
                "font.family": ["Segoe UI", "Cambria Math", "DejaVu Sans"],
                "mathtext.fontset": "custom",
                "mathtext.default": "regular",
                "mathtext.rm": "Cambria Math",
                "mathtext.it": "Cambria:italic",
                "mathtext.bf": "Cambria:bold",
                "mathtext.sf": "Segoe UI",
            }
        )
    plt.rcParams.update(rc)


def _bounded_kde(values: np.ndarray, y_grid: np.ndarray) -> np.ndarray:
    """Compute reflection-bounded KDE on ``[0, 1]``."""
    reflected = np.concatenate([-values, values, 2.0 - values])
    kde = gaussian_kde(reflected)
    dens = kde(y_grid) * 3.0
    return dens


def _holm_correct(pvals: List[float]) -> List[float]:
    """Apply Holm-Bonferroni correction to a list of p-values."""
    m = len(pvals)
    order = np.argsort(pvals)
    adj = np.empty(m, dtype=float)
    running_max = 0.0
    for rank, idx in enumerate(order):
        val = min(1.0, pvals[idx] * (m - rank))
        running_max = max(running_max, val)
        adj[idx] = running_max
    return adj.tolist()


def _sig_label(p: float) -> str:
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return ""


def _draw_styled_violin(ax: plt.Axes, df: pd.DataFrame, title: str, seed: int = 42) -> None:
    """Draw a single violin panel matching ``real_4datasets_tcsur_2x2_no_gs.png``."""
    cols = [m[0] for m in METHODS_3]
    paired = df.dropna(subset=cols)
    rng = np.random.default_rng(seed)
    positions = np.array([1.0, 2.0, 3.0])

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", linestyle="--", alpha=0.35, color="#b0b0b0")
    ax.grid(axis="x", linestyle="--", alpha=0.25, color="#b0b0b0")

    all_vals = np.concatenate([paired[c].to_numpy(dtype=float) for c in cols])
    y_lo = max(0.0, float(np.floor(all_vals.min() * 4) / 4))
    y_grid = np.linspace(0.0, 1.0, 300)

    for pos, (col, label, color, marker) in zip(positions, METHODS_3):
        vals = paired[col].to_numpy(dtype=float)
        dens = _bounded_kde(vals, y_grid)
        mask = (y_grid >= max(0.0, vals.min() - 0.02)) & (y_grid <= min(1.0, vals.max() + 0.02))
        half_w = dens / dens.max() * 0.36
        ax.fill_betweenx(
            y_grid[mask],
            pos - half_w[mask],
            pos + half_w[mask],
            facecolor=color,
            alpha=0.28,
            edgecolor=color,
            linewidth=1.5,
            zorder=2,
        )

        # Subtle jittered scatter (subsample max 450 points for clarity at high N)
        idx = rng.choice(len(vals), size=min(len(vals), 450), replace=False)
        pts = vals[idx]
        jit = rng.uniform(-0.14, 0.14, size=len(pts))
        ax.scatter(
            pos + jit,
            pts,
            marker=marker,
            s=14,
            color=color,
            alpha=0.24,
            linewidths=0,
            zorder=1,
        )

        q25, med, q75 = np.percentile(vals, [25, 50, 75])
        mean = float(np.mean(vals))
        ax.plot([pos, pos], [q25, q75], color="#282828", linewidth=5.5, solid_capstyle="round", zorder=3)
        ax.scatter(
            [pos],
            [med],
            marker=marker,
            s=115,
            facecolor="white",
            edgecolor="#282828",
            linewidth=1.8,
            zorder=4,
        )
        ax.text(
            pos,
            1.045,
            f"Med: {med:.3f}\nMean: {mean:.3f}",
            ha="center",
            va="bottom",
            fontsize=12.5,
            linespacing=1.25,
            color="#282828",
        )

    # Paired Wilcoxon signed-rank test (Holm-corrected across 3 pairs)
    pairs = list(itertools.combinations(range(len(METHODS_3)), 2))
    raw_p: List[float] = []
    for i, j in pairs:
        a = paired[METHODS_3[i][0]].to_numpy(dtype=float)
        b = paired[METHODS_3[j][0]].to_numpy(dtype=float)
        diff = a - b
        if np.all(diff == 0):
            raw_p.append(1.0)
        else:
            raw_p.append(float(wilcoxon(a, b).pvalue))
    adj_p = _holm_correct(raw_p)

    # Draw significance brackets for p < 0.05
    sig_pairs = [(pairs[k], adj_p[k]) for k in range(len(pairs)) if adj_p[k] < 0.05]
    # Order shorter span first
    sig_pairs.sort(key=lambda item: (item[0][1] - item[0][0], item[0][0]))
    bracket_y = 1.185
    step_y = 0.075 if y_lo < 0.3 else 0.06
    for (i, j), pval in sig_pairs:
        x1, x2 = positions[i], positions[j]
        lbl = _sig_label(pval)
        ax.plot([x1, x1, x2, x2], [bracket_y - 0.015, bracket_y, bracket_y, bracket_y - 0.015], color="#282828", linewidth=1.2)
        ax.text((x1 + x2) / 2.0, bracket_y + 0.004, lbl, ha="center", va="bottom", fontsize=14, color="#282828")
        bracket_y += step_y

    top_lim = max(1.26, bracket_y + 0.03)
    ax.set_ylim(max(0.0, y_lo - 0.05), top_lim)
    ax.set_yticks([v for v in [0.0, 0.25, 0.50, 0.75, 1.00] if v >= y_lo - 0.02])
    ax.set_xlim(0.45, 3.55)
    ax.set_xticks(positions)
    ax.set_xticklabels([m[1] for m in METHODS_3])
    ax.set_ylabel(r"$TCSur$", fontsize=20)
    ax.set_title(f"{title} (n = {len(paired):,})", pad=10, fontsize=22)


def make_styled_violin(euk_df: pd.DataFrame, bac_df: pd.DataFrame, out_path: Path) -> None:
    """Create 1x2 styled violin plot for Eukaryota DS1 and Bacteria DS1."""
    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.8), dpi=300)
    _draw_styled_violin(axes[0], euk_df, "Eukaryota DS1", seed=42)
    _draw_styled_violin(axes[1], bac_df, "Bacteria DS1", seed=43)

    fig.text(
        0.5,
        0.012,
        "Paired Wilcoxon signed-rank test (Holm-corrected across 3 pairs): * p < 0.05, ** p < 0.01, *** p < 0.001  |  "
        "Violin: bounded KDE [0, 1]; bar: IQR; marker: Median",
        ha="center",
        va="bottom",
        fontsize=12.5,
        color="#282828",
    )
    plt.tight_layout(rect=[0.0, 0.05, 1.0, 1.0])
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    print(f"Saved: {out_path}")


def _compute_winrate_cell(sub: pd.DataFrame, nj_col: str, ml_col: str) -> Tuple[float, int, int, int]:
    """Compute win rate (%) excluding ties and (W, T, L) counts."""
    valid = sub.dropna(subset=[nj_col, ml_col])
    if valid.empty:
        return np.nan, 0, 0, 0
    nj = valid[nj_col].to_numpy(dtype=float)
    ml = valid[ml_col].to_numpy(dtype=float)
    w = int(np.sum(nj > ml))
    l = int(np.sum(nj < ml))
    t = int(np.sum(nj == ml))
    denom = w + l
    wr = (100.0 * w / denom) if denom > 0 else np.nan
    return wr, w, t, l


def make_winrate_heatmap(
    euk_df: pd.DataFrame,
    bac_df: pd.DataFrame,
    x_col: str,
    x_bins: List[Tuple[float, float, str]],
    x_label: str,
    out_path: Path,
) -> None:
    """Create a 2x3 win-rate heatmap (MSA+NJ/ML, PSA+NJ/ML, PSA+NJ/MSA+NJ)."""
    fig, axes = plt.subplots(2, 3, figsize=(20.2, 9.6), dpi=300)
    cmap = plt.get_cmap("viridis").copy()
    cmap.set_bad(color="#f2f2f2")

    row_specs = [
        ("Eukaryota DS1", euk_df),
        ("Bacteria DS1", bac_df),
    ]
    col_specs = [
        ("MSA+NJ over MSA+ML", "tcsr2_msa_nj_poisson", "tcsr2_msa_ml"),
        ("PSA+NJ over MSA+ML", "tcsr2_psa_nj_poisson", "tcsr2_msa_ml"),
        ("PSA+NJ over MSA+NJ", "tcsr2_psa_nj_poisson", "tcsr2_msa_nj_poisson"),
    ]

    # Display highest seqlen at top, "All" at bottom
    y_order = list(reversed(SEQLEN_BINS)) + [None]
    y_labels = [b[2] for b in reversed(SEQLEN_BINS)] + ["All"]
    x_order = list(x_bins) + [None]
    x_labels = [b[2] for b in x_bins] + ["All"]

    n_rows = len(y_order)
    n_cols = len(x_order)
    im_ref = None

    for r_idx, (ds_name, df) in enumerate(row_specs):
        for c_idx, (col_title, nj_col, ml_col) in enumerate(col_specs):
            ax = axes[r_idx, c_idx]
            wr_mat = np.full((n_rows, n_cols), np.nan, dtype=float)
            txt_mat: List[List[str]] = [[""] * n_cols for _ in range(n_rows)]

            for yi, yb in enumerate(y_order):
                y_sub = df if yb is None else df[(df["avg_length_aa"] >= yb[0]) & (df["avg_length_aa"] < yb[1])]
                for xi, xb in enumerate(x_order):
                    sub = y_sub if xb is None else y_sub[(y_sub[x_col] >= xb[0]) & (y_sub[x_col] < xb[1])]
                    wr, w, t, l = _compute_winrate_cell(sub, nj_col, ml_col)
                    if w + t + l == 0:
                        txt_mat[yi][xi] = "—"
                    elif np.isnan(wr):
                        txt_mat[yi][xi] = f"tie\n(N={t})"
                    else:
                        wr_mat[yi, xi] = wr
                        txt_mat[yi][xi] = f"{wr:.0f}%\n({w}-{t}-{l})"

            im_ref = ax.imshow(wr_mat, cmap=cmap, vmin=0, vmax=100, aspect="auto")

            # White cell gridlines matching reference
            ax.set_xticks(np.arange(n_cols + 1) - 0.5, minor=True)
            ax.set_yticks(np.arange(n_rows + 1) - 0.5, minor=True)
            ax.grid(which="minor", color="white", linestyle="-", linewidth=2.2)
            ax.tick_params(which="minor", bottom=False, left=False)

            # Slightly thicker separator before "All" row & column
            ax.axhline(n_rows - 1.5, color="white", linewidth=5.0)
            ax.axvline(n_cols - 1.5, color="white", linewidth=5.0)

            for yi in range(n_rows):
                for xi in range(n_cols):
                    txt = txt_mat[yi][xi]
                    val = wr_mat[yi, xi]
                    if np.isnan(val):
                        tcol = "#555555"
                    elif val >= 68:
                        tcol = "#1f2933"
                    else:
                        tcol = "white"
                    if len(txt.splitlines()) == 2:
                        second_len = len(txt.splitlines()[1])
                    else:
                        second_len = len(txt)
                    if second_len >= 15:
                        fs = 8.0
                    elif second_len >= 13:
                        fs = 8.9
                    elif second_len >= 11:
                        fs = 9.8
                    else:
                        fs = 11.2
                    ax.text(xi, yi, txt, ha="center", va="center", color=tcol, fontsize=fs, linespacing=1.18)

            ax.set_xticks(np.arange(n_cols))
            ax.set_yticks(np.arange(n_rows))
            if r_idx == 0:
                ax.set_title(col_title, pad=12, fontsize=20)
                ax.set_xticklabels([])
            else:
                ax.set_xticklabels(x_labels, rotation=22, ha="right", fontsize=14)
            if c_idx == 0:
                ax.set_yticklabels(y_labels, fontsize=14)
                ax.set_ylabel(f"{ds_name}\nMean Sequence Length (aa)", fontsize=16)
            else:
                ax.set_yticklabels([])

    fig.subplots_adjust(left=0.095, right=0.905, top=0.92, bottom=0.125, wspace=0.055, hspace=0.08)
    cbar_ax = fig.add_axes([0.92, 0.14, 0.017, 0.75])
    assert im_ref is not None
    cbar = fig.colorbar(im_ref, cax=cbar_ax)
    cbar.set_label("Win Rate (%, excluding ties; W-T-L)", fontsize=15)
    cbar_ax.text(0.5, 1.03, "Row/1st\nwin", ha="center", va="bottom", transform=cbar_ax.transAxes, fontsize=12.5)
    cbar_ax.text(0.5, -0.05, "2nd\nwin", ha="center", va="top", transform=cbar_ax.transAxes, fontsize=12.5)

    fig.text(0.50, 0.025, x_label, ha="center", va="bottom", fontsize=19, color="#282828")
    fig.savefig(out_path, dpi=300)
    plt.close(fig)
    print(f"Saved: {out_path}")


def _load_merged(tcsr_csv: Path, meta_tsv: Path) -> pd.DataFrame:
    """Merge ``dataset_tcsr_summary.csv`` with ``*filtered_hogs_ge20_species.tsv``."""
    df = pd.read_csv(tcsr_csv)
    meta = pd.read_csv(meta_tsv, sep="\t")
    meta["hog_id"] = meta["root_hog_id"].str.replace(":", "_", regex=False)
    merged = df.merge(
        meta[["hog_id", "species_count", "member_count", "avg_length_aa"]],
        on="hog_id",
        how="left",
    )
    return merged


def main() -> None:
    """Generate styled violin plot and win-rate heatmaps for Dataset 1."""
    _setup_style()
    results_dir = Path(__file__).resolve().parent / "results"
    euk_df = _load_merged(
        results_dir / "ds1_euk" / "dataset_tcsr_summary.csv",
        results_dir / "filtered_hogs_ge20_species.tsv",
    )
    bac_df = _load_merged(
        results_dir / "ds1_bac" / "dataset_tcsr_summary.csv",
        results_dir / "bac_filtered_hogs_ge20_species.tsv",
    )

    make_styled_violin(euk_df, bac_df, results_dir / "ds1_tcsr2_violin_styled.png")
    make_winrate_heatmap(
        euk_df,
        bac_df,
        x_col="mean_sss",
        x_bins=SSS_BINS,
        x_label="Mean SSS",
        out_path=results_dir / "ds1_sss_seqlen_winrate_heatmap.png",
    )
    make_winrate_heatmap(
        euk_df,
        bac_df,
        x_col="member_count",
        x_bins=MEMBER_BINS,
        x_label="Number of Members (sequences)",
        out_path=results_dir / "ds1_members_seqlen_winrate_heatmap.png",
    )

    euk_r2t_path = results_dir / "ds1_euk" / "r2t_stats.csv"
    bac_r2t_path = results_dir / "ds1_bac" / "r2t_stats.csv"
    if euk_r2t_path.exists() and bac_r2t_path.exists():
        euk_r2t = pd.read_csv(euk_r2t_path)
        bac_r2t = pd.read_csv(bac_r2t_path)
        euk_merged = euk_df.merge(euk_r2t[["hog_id", "mean_r2t"]], on="hog_id", how="left")
        bac_merged = bac_df.merge(bac_r2t[["hog_id", "mean_r2t"]], on="hog_id", how="left")
        make_winrate_heatmap(
            euk_merged,
            bac_merged,
            x_col="mean_r2t",
            x_bins=R2T_BINS,
            x_label="Mean Root-to-Tip Evolutionary Distance",
            out_path=results_dir / "ds1_r2t_seqlen_winrate_heatmap.png",
        )
    else:
        print("Skipping R2T heatmap (r2t_stats.csv not found in ds1_euk/ and ds1_bac/).")


if __name__ == "__main__":
    main()

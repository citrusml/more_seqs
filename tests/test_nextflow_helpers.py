"""Unit tests for Nextflow helper scripts in more_seqs/nextflow/bin/."""

import sys
from pathlib import Path

BIN_DIR = Path(__file__).resolve().parent.parent / "nextflow" / "bin"
sys.path.insert(0, str(BIN_DIR))

from prepare_fasta import format_ppp_header  # noqa: E402
from run_nj import build_distance_matrix, poisson_distance, sss_linear_distance  # noqa: E402


def test_format_ppp_header() -> None:
    """Headers should be formatted as SPECIES@SEQID for PhyloPyPruner."""
    assert format_ppp_header("HUMAN00001 taxon_id=9606") == "HUMAN@HUMAN00001"
    assert format_ppp_header("HUMAN@HUMAN00001") == "HUMAN@HUMAN00001"
    assert format_ppp_header("NEIMB122586") == "NEIMB@NEIMB122586"


def test_distances_and_matrix() -> None:
    """Poisson and SSS linear distances should be symmetric and zero on diagonal."""
    assert poisson_distance("ACDE", "ACDE") == 0.0
    assert poisson_distance("ACDE", "ACDF") > 0.0
    assert sss_linear_distance(20.0, 20.0, 20.0) == 0.0
    assert 0.0 < sss_linear_distance(10.0, 20.0, 20.0) < 1.0

    seqs = ["ACDEFGHIK", "ACDEFGHIL", "WWWWWWWWW"]
    mat_msa = build_distance_matrix(seqs, mode="msa", dist="poisson", gap_open=10.0, gap_extend=1.0)
    assert mat_msa[0][0] == 0.0
    assert mat_msa[0][1] == mat_msa[1][0]
    assert mat_msa[0][2] > mat_msa[0][1]

    mat_psa = build_distance_matrix(seqs, mode="psa", dist="sss_linear", gap_open=10.0, gap_extend=1.0)
    assert mat_psa[0][0] == 0.0
    assert mat_psa[0][1] == mat_psa[1][0]
    assert mat_psa[0][2] > mat_psa[0][1]


from compute_sss import compute_hog_sss_stats  # noqa: E402
from evaluate_hog import compute_tree_tcs, compute_tree_tcsr_metrics  # noqa: E402


def test_compute_hog_sss_stats(tmp_path: Path) -> None:
    """SSS summary should compute pairwise BLOSUM62 SSS and identity."""
    fa = tmp_path / "HOG_TEST.fa"
    fa.write_text(">HUMAN@HUMAN001\nACDEFGHIK\n>MOUSE@MOUSE001\nACDEFGHIL\n", encoding="utf-8")
    stats = compute_hog_sss_stats(fa, dataset="euk", hog_id="HOG_TEST")
    assert stats["num_taxa"] == 2
    assert stats["num_pairs"] == 1
    assert 0.0 < float(stats["mean_sss"]) < 1.0
    assert abs(float(stats["mean_identity"]) - 8 / 9) < 1e-6


def test_tcs_and_tcsr2_evaluation() -> None:
    """TCS and TCSr2 should evaluate congruence on a simple 4-taxon tree."""
    taxa_map = {
        "HUMAN": {"Eukaryota", "Mammalia", "Vertebrata"},
        "MOUSE": {"Eukaryota", "Mammalia", "Vertebrata"},
        "DANRE": {"Eukaryota", "Actinopterygii", "Vertebrata"},
        "YEAST": {"Eukaryota", "Fungi"},
    }
    good_tree = "(((HUMAN@H1:0.1,MOUSE@M1:0.1):0.1,DANRE@D1:0.2):0.3,YEAST@Y1:1.5);"
    tcs = compute_tree_tcs(good_tree, taxa_map, method="msa_ml")
    neg_tree = "(((HUMAN@H1:-0.001,MOUSE@M1:0.1):0.1,DANRE@D1:0.2):0.3,YEAST@Y1:1.5);"
    tcs_neg = compute_tree_tcs(neg_tree, taxa_map, method="msa_nj_poisson")
    raw_r, norm_r, tcsr2, max_pen = compute_tree_tcsr_metrics(good_tree, taxa_map)
    assert tcs > 0.0
    assert tcs_neg > 0.0
    assert raw_r == 0.0
    assert norm_r == 0.0
    assert tcsr2 == 1.0
    assert max_pen > 0

    # Broken clade test: HUMAN and MOUSE split by DANRE and YEAST
    bad_tree = "((HUMAN@H1:0.1,DANRE@D1:0.1):0.2,(MOUSE@M1:0.1,YEAST@Y1:0.1):0.2);"
    bad_raw, bad_norm, bad_tcsr2, bad_max = compute_tree_tcsr_metrics(bad_tree, taxa_map)
    assert bad_raw > 0.0
    assert bad_norm > 0.0
    assert 0.0 <= bad_tcsr2 < 1.0
    assert bad_max > 0

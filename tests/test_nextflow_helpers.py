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

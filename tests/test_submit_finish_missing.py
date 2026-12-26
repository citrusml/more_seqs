"""Unit tests for more_seqs/nextflow/submit_finish_missing.py."""

import sys
from pathlib import Path

NF_DIR = Path(__file__).resolve().parent.parent / "nextflow"
sys.path.insert(0, str(NF_DIR))

from submit_finish_missing import chunk_hogs, find_missing_hogs  # noqa: E402


def test_find_missing_hogs_and_chunk(tmp_path: Path) -> None:
    """find_missing_hogs should detect missing IQ-TREE and eval-only HOGs accurately."""
    (tmp_path / "msa_linsi").mkdir(parents=True)
    (tmp_path / "trees" / "msa_iqtree2_mfp").mkdir(parents=True)
    (tmp_path / "eval_per_hog").mkdir(parents=True)

    for hog in ["H1", "H2", "H3", "H4", "H5"]:
        (tmp_path / "msa_linsi" / f"{hog}.msa.fa").write_text(">A\nAC\n", encoding="utf-8")

    # H1: done both
    (tmp_path / "trees" / "msa_iqtree2_mfp" / "H1.nwk").write_text("(A:0.1);", encoding="utf-8")
    (tmp_path / "eval_per_hog" / "H1.eval.json").write_text("{}", encoding="utf-8")

    # H2: IQ-TREE done, eval missing
    (tmp_path / "trees" / "msa_iqtree2_mfp" / "H2.nwk").write_text("(A:0.1);", encoding="utf-8")

    # H3, H4, H5: IQ-TREE missing
    missing_iq, missing_eval_only = find_missing_hogs(tmp_path)
    assert missing_iq == ["H3", "H4", "H5"]
    assert missing_eval_only == ["H2"]
    assert chunk_hogs(missing_iq + missing_eval_only, 2) == [["H3", "H4"], ["H5", "H2"]]

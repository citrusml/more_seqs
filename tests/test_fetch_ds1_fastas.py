"""Unit tests for more_seqs/fetch_ds1_fastas.py."""

import sys
from pathlib import Path
from typing import List

MORE_SEQS_DIR = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(MORE_SEQS_DIR))

from fetch_ds1_fastas import chunk_list, select_ds1_hogs, write_hog_fastas  # noqa: E402
from src.oma_hog_collector import ProteinRecord  # noqa: E402


def test_chunk_list() -> None:
    """List should be split into chunks of at most batch_size."""
    assert list(chunk_list(["a", "b", "c", "d", "e"], 2)) == [["a", "b"], ["c", "d"], ["e"]]


def test_select_ds1_hogs_and_write_fastas(tmp_path: Path) -> None:
    """select_ds1_hogs should enforce min_species, max_seqs, and HUMAN main isoform."""
    records: List[ProteinRecord] = []
    # HOG:OK has 20 species incl. HUMAN main, 20 seqs -> selected
    records.append(ProteinRecord("HUMAN001", "HUMAN", "HOG:OK", 300, True))
    for i in range(1, 20):
        records.append(ProteinRecord(f"SP{i:02d}_1", f"SP{i:02d}", "HOG:OK", 300, True))

    # HOG:BIG has 20 species, 25 seqs -> excluded when max_seqs=20
    records.append(ProteinRecord("HUMAN002", "HUMAN", "HOG:BIG", 300, True))
    for i in range(1, 25):
        records.append(ProteinRecord(f"SP{i % 20:02d}_{i}", f"SP{i % 20:02d}", "HOG:BIG", 300, True))

    selected = select_ds1_hogs(records, require_human_main=True, min_species=20, max_seqs=20)
    assert list(selected.keys()) == ["HOG:OK"]

    seqs = {m.omaid: "MKTLL" for m in selected["HOG:OK"]}
    n_files, n_seqs = write_hog_fastas(selected, seqs, tmp_path)
    assert n_files == 1
    assert n_seqs == 20
    content = (tmp_path / "HOG_OK.fa").read_text(encoding="utf-8")
    assert ">HUMAN@HUMAN001\nMKTLL\n" in content

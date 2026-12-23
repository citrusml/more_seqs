"""Unit tests for more_seqs.src.oma_hog_collector."""

from pathlib import Path
from typing import List

from src.oma_hog_collector import (
    ProteinRecord,
    aggregate_hogs,
    evaluate_bacterial_filter_stages,
    evaluate_filter_stages,
    extract_root_hog_id,
    load_species_codes,
    split_root_hog_by_subhogs,
)


def test_extract_root_hog_id() -> None:
    """Root HOG ID should strip sub-HOG suffixes and handle empty/None inputs."""
    assert extract_root_hog_id("HOG:F1075792.1bj.27aa.134b") == "HOG:F1075792"
    assert extract_root_hog_id("HOG:E0736661") == "HOG:E0736661"
    assert extract_root_hog_id("") == ""
    assert extract_root_hog_id(None) == ""


def test_load_species_codes(tmp_path: Path) -> None:
    """Species codes should be loaded uniquely in order from column 1."""
    tsv = tmp_path / "taxa.tsv"
    tsv.write_text("DANRE\t7955\tline\nCHICK\t9031\tline\nDANRE\t7955\tdup\n", encoding="utf-8")
    assert load_species_codes(tsv) == ["DANRE", "CHICK"]


def test_aggregate_and_evaluate_stages() -> None:
    """Filtering stages should correctly distinguish species, member, and length filters."""
    records: List[ProteinRecord] = []

    # HOG1: HUMAN main isoform, 20 species, 20 members, avg_len=500 -> passes all
    records.append(ProteinRecord("HUMAN001", "HUMAN", "HOG:H1", 500, True))
    for i in range(1, 20):
        records.append(ProteinRecord(f"SP{i:02d}_1", f"SP{i:02d}", "HOG:H1", 500, True))

    # HOG2: HUMAN main isoform, 20 species, 120 members (paralogs), avg_len=400
    # Passes no-member-limit stages, excluded by <100 members stages
    records.append(ProteinRecord("HUMAN002", "HUMAN", "HOG:H2", 400, True))
    for i in range(1, 20):
        for p in range(6):
            records.append(ProteinRecord(f"SP{i:02d}_{p}", f"SP{i:02d}", "HOG:H2", 400, True))
    # Total in HOG2 = 1 + 19*6 = 115 members

    # HOG3: HUMAN non-main isoform only, 20 species -> excluded from stage 1+
    records.append(ProteinRecord("HUMAN003", "HUMAN", "HOG:H3", 300, False))
    for i in range(1, 20):
        records.append(ProteinRecord(f"SP{i:02d}_x", f"SP{i:02d}", "HOG:H3", 300, True))

    # HOG4: HUMAN main isoform, 20 species, 20 members, avg_len=1500 -> excluded by avg_len<=1000
    records.append(ProteinRecord("HUMAN004", "HUMAN", "HOG:H4", 1500, True))
    for i in range(1, 20):
        records.append(ProteinRecord(f"SP{i:02d}_y", f"SP{i:02d}", "HOG:H4", 1500, True))

    summaries = aggregate_hogs(records)
    stages = {s.stage_name: s for s in evaluate_filter_stages(summaries)}

    assert stages["0_all_root_hogs_in_50_species"].hog_count == 4
    assert stages["1_contains_HUMAN_main_isoform"].hog_count == 3
    assert stages["2_HUMAN_main_and_species>=20_(no_member_limit)"].hog_count == 3
    assert stages["2_HUMAN_main_and_species>=20_(no_member_limit)"].total_members == 20 + 115 + 20
    assert stages["2_HUMAN_main_and_species>=20_(no_member_limit)"].total_unique_species_seqs == 60
    assert stages["3_HUMAN_main_and_species>=20_and_avglen<=1000"].hog_count == 2
    assert stages["4_PDF_SecondTry_members<100"].hog_count == 2
    assert stages["5_PDF_SecondTry_members<100_and_avglen<=1000"].hog_count == 1


def test_evaluate_bacterial_filter_stages() -> None:
    """Bacterial stages should filter by species >= 20, < 100 members, and avg_len <= 1000."""
    records: List[ProteinRecord] = []

    # HOG1: 20 species, 20 members, avg_len=300
    for i in range(20):
        records.append(ProteinRecord(f"B{i:02d}_1", f"BAC{i:02d}", "HOG:B1", 300, True))

    # HOG2: 20 species, 120 members (6 paralogs each), avg_len=1200
    for i in range(20):
        for p in range(6):
            records.append(ProteinRecord(f"B{i:02d}_{p}", f"BAC{i:02d}", "HOG:B2", 1200, True))

    # HOG3: 12 species, 12 members, avg_len=300 -> only passes >=10 species stage
    for i in range(12):
        records.append(ProteinRecord(f"B{i:02d}_x", f"BAC{i:02d}", "HOG:B3", 300, True))

    summaries = aggregate_hogs(records)
    stages = {s.stage_name: s for s in evaluate_bacterial_filter_stages(summaries)}

    assert stages["0_all_root_hogs_in_50_species"].hog_count == 3
    assert stages["1_species>=20_(no_member_limit)"].hog_count == 2
    assert stages["2_species>=20_and_avglen<=1000"].hog_count == 1
    assert stages["3_species>=20_members<100"].hog_count == 1
    assert stages["4_species>=20_members<100_and_avglen<=1000"].hog_count == 1
    assert stages["5_ref_species>=10_(no_member_limit)"].hog_count == 3


def test_split_root_hog_by_subhogs() -> None:
    """Sub-HOG splitting should separate deep paralogs into single-copy sub-HOGs."""
    records: List[ProteinRecord] = []
    # 20 species each have 1a (single copy) and 1b (with 1 in-paralog in SP00)
    for i in range(20):
        records.append(ProteinRecord(f"A_{i}", f"SP{i:02d}", "HOG:R1", 300, True, "HOG:R1.1a"))
        records.append(ProteinRecord(f"B_{i}", f"SP{i:02d}", "HOG:R1", 300, True, "HOG:R1.1b"))
    records.append(ProteinRecord("B_0_dup", "SP00", "HOG:R1", 300, True, "HOG:R1.1b.2a"))

    res = split_root_hog_by_subhogs("HOG:R1", records, min_species=20)
    assert len(res) == 2
    by_id = {r.subhog_id: r for r in res}
    assert by_id["HOG:R1.1a"].is_single_copy is True
    assert by_id["HOG:R1.1a"].member_count == 20
    assert by_id["HOG:R1.1b"].is_single_copy is False
    assert by_id["HOG:R1.1b"].member_count == 21


def test_split_root_hog_inherits_ancestral() -> None:
    """Pre-duplication ancestral sequences should be inherited by each valid child sub-HOG."""
    records: List[ProteinRecord] = []
    # 5 basal species assigned directly to root HOG:R2
    for i in range(5):
        records.append(ProteinRecord(f"BASAL_{i}", f"BAS{i:02d}", "HOG:R2", 300, True, "HOG:R2"))
    # 16 derived species have both .1a and .1b (16 + 5 = 21 >= 20 species each)
    for i in range(16):
        records.append(ProteinRecord(f"A_{i}", f"DER{i:02d}", "HOG:R2", 300, True, "HOG:R2.1a"))
        records.append(ProteinRecord(f"B_{i}", f"DER{i:02d}", "HOG:R2", 300, True, "HOG:R2.1b"))

    res = split_root_hog_by_subhogs("HOG:R2", records, min_species=20, inherit_ancestral=True)
    assert len(res) == 2
    for r in res:
        assert r.species_count == 21
        assert r.member_count == 21
        assert r.is_single_copy is True

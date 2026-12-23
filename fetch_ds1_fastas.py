#!/usr/bin/env python3
"""Fetch Dataset 1 (<= max_seqs) FASTA files from scratch via OMA REST API."""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import gzip
import json
from pathlib import Path
from typing import Dict, Iterable, List, Sequence, Set, Tuple

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from src.oma_hog_collector import (
    OMA_API_BASE,
    ProteinRecord,
    fetch_species_proteins,
    load_species_codes,
)


def chunk_list(items: Sequence[str], batch_size: int) -> Iterable[List[str]]:
    """Yield slices of ``items`` of length at most ``batch_size``."""
    for start in range(0, len(items), batch_size):
        yield list(items[start : start + batch_size])


def _build_session() -> requests.Session:
    """Create a requests Session with retry/backoff for bulk_retrieve."""
    session = requests.Session()
    retry = Retry(
        total=5,
        backoff_factor=1.0,
        status_forcelist=[429, 500, 502, 503, 504],
        allowed_methods=["POST"],
    )
    adapter = HTTPAdapter(max_retries=retry, pool_connections=16, pool_maxsize=16)
    session.mount("https://", adapter)
    session.headers.update({"Content-Type": "application/json", "Accept": "application/json"})
    return session


def fetch_sequences_bulk(
    omaids: Sequence[str],
    cache_path: Path,
    batch_size: int = 200,
    workers: int = 4,
    timeout: int = 60,
) -> Dict[str, str]:
    """Fetch amino acid sequences for ``omaids`` via OMA ``bulk_retrieve`` API.

    Parameters
    ----------
    omaids : Sequence[str]
        List of OMA protein IDs (e.g., ``HUMAN00001``).
    cache_path : Path
        Gzipped JSON cache file mapping ``omaid`` -> amino acid sequence.
    batch_size : int, optional
        Number of IDs per POST request (``entries``), by default 200.
    workers : int, optional
        Number of concurrent POST workers (``threads``), by default 4.
    timeout : int, optional
        HTTP request timeout in seconds (``s``), by default 60.

    Returns
    -------
    Dict[str, str]
        Mapping from ``omaid`` to amino acid sequence.
    """
    seqs: Dict[str, str] = {}
    if cache_path.exists():
        with gzip.open(cache_path, "rt", encoding="utf-8") as gz_in:
            seqs = json.load(gz_in)

    missing = [oid for oid in omaids if oid not in seqs]
    if not missing:
        return seqs

    session = _build_session()
    url = f"{OMA_API_BASE}/protein/bulk_retrieve/"
    batches = list(chunk_list(missing, batch_size))

    def _post_batch(batch: List[str]) -> Dict[str, str]:
        resp = session.post(url, json={"ids": batch}, timeout=timeout)
        resp.raise_for_status()
        out: Dict[str, str] = {}
        for item in resp.json():
            target = item.get("target") or {}
            oid = target.get("omaid")
            seq = target.get("sequence")
            if oid and seq:
                out[str(oid)] = str(seq)
        return out

    with ThreadPoolExecutor(max_workers=workers) as executor:
        futures = [executor.submit(_post_batch, b) for b in batches]
        for idx, future in enumerate(as_completed(futures), start=1):
            seqs.update(future.result())
            if idx % 50 == 0 or idx == len(batches):
                print(f"  bulk_retrieve batches: {idx}/{len(batches)} ({len(seqs):,} seqs cached)")

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(cache_path, "wt", encoding="utf-8") as gz_out:
        json.dump(seqs, gz_out)

    return seqs


def select_ds1_hogs(
    records: Sequence[ProteinRecord],
    require_human_main: bool,
    min_species: int = 20,
    max_seqs: int = 500,
) -> Dict[str, List[ProteinRecord]]:
    """Filter root HOGs for Dataset 1 criteria.

    Parameters
    ----------
    records : Sequence[ProteinRecord]
        Protein records across the 50 reference species.
    require_human_main : bool
        If True (Eukaryota), require at least one ``HUMAN`` main isoform.
    min_species : int, optional
        Minimum unique reference species required (``species``), by default 20.
    max_seqs : int, optional
        Maximum member count allowed (``sequences``), by default 500.

    Returns
    -------
    Dict[str, List[ProteinRecord]]
        Mapping from ``root_hog_id`` to its member ``ProteinRecord`` list.
    """
    grouped: Dict[str, List[ProteinRecord]] = {}
    for rec in records:
        if rec.root_hog_id:
            grouped.setdefault(rec.root_hog_id, []).append(rec)

    selected: Dict[str, List[ProteinRecord]] = {}
    for rid, members in sorted(grouped.items()):
        if len(members) > max_seqs:
            continue
        if len({m.species_code for m in members}) < min_species:
            continue
        if require_human_main and not any(
            m.species_code == "HUMAN" and m.is_main_isoform for m in members
        ):
            continue
        selected[rid] = members
    return selected


def write_hog_fastas(
    selected_hogs: Dict[str, List[ProteinRecord]],
    sequences: Dict[str, str],
    out_dir: Path,
) -> Tuple[int, int]:
    """Write one PhyloPyPruner-ready FASTA (``>SPECIES@OMAID``) per HOG.

    Parameters
    ----------
    selected_hogs : Dict[str, List[ProteinRecord]]
        Filtered root HOGs and their member records.
    sequences : Dict[str, str]
        Mapping from ``omaid`` to amino acid sequence.
    out_dir : Path
        Destination directory for ``*.fa`` files.

    Returns
    -------
    Tuple[int, int]
        ``(files_written, total_sequences_written)``.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    files_written = 0
    seqs_written = 0
    for rid, members in selected_hogs.items():
        safe_name = rid.replace(":", "_")
        lines: List[str] = []
        for m in members:
            seq = sequences.get(m.omaid)
            if seq:
                lines.append(f">{m.species_code}@{m.omaid}\n{seq}\n")
                seqs_written += 1
        if lines:
            (out_dir / f"{safe_name}.fa").write_text("".join(lines), encoding="utf-8")
            files_written += 1
    return files_written, seqs_written


def main() -> None:
    """Download metadata and sequences from OMA and write Dataset 1 FASTAs."""
    parser = argparse.ArgumentParser(description="Fetch Dataset 1 FASTAs from OMA REST API.")
    parser.add_argument("--dataset", choices=["euk", "bac"], required=True)
    parser.add_argument("--max-seqs", type=int, default=500)
    parser.add_argument("--min-species", type=int, default=20)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()

    more_seqs_dir = Path(__file__).resolve().parent
    taxa_tsv = more_seqs_dir / "taxa" / f"{args.dataset}_taxa.tsv"
    if not taxa_tsv.exists():
        taxa_tsv = more_seqs_dir.parent / f"{args.dataset}_taxa.tsv"

    meta_cache_dir = more_seqs_dir / "data" / f"oma_cache_{args.dataset}_subhog"
    seq_cache_path = more_seqs_dir / "data" / f"oma_seqs_{args.dataset}.json.gz"
    out_fasta_dir = more_seqs_dir / "data" / f"ds1_{args.dataset}_fasta"

    species_codes = load_species_codes(taxa_tsv)
    print(f"[1/3] Fetching metadata for {len(species_codes)} species ({args.dataset})...")
    all_records: List[ProteinRecord] = []
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        futures = {
            executor.submit(fetch_species_proteins, code, meta_cache_dir): code
            for code in species_codes
        }
        for idx, future in enumerate(as_completed(futures), start=1):
            all_records.extend(future.result())
            if idx % 10 == 0 or idx == len(species_codes):
                print(f"  species metadata: {idx}/{len(species_codes)}")

    selected = select_ds1_hogs(
        all_records,
        require_human_main=(args.dataset == "euk"),
        min_species=args.min_species,
        max_seqs=args.max_seqs,
    )
    needed_omaids: List[str] = sorted(
        {m.omaid for members in selected.values() for m in members}
    )
    print(
        f"[2/3] Selected {len(selected):,} HOGs ({len(needed_omaids):,} unique proteins). "
        "Fetching sequences..."
    )
    sequences = fetch_sequences_bulk(needed_omaids, cache_path=seq_cache_path, workers=args.workers)

    print(f"[3/3] Writing FASTAs to {out_fasta_dir}...")
    n_files, n_seqs = write_hog_fastas(selected, sequences, out_fasta_dir)
    print(f"Done: {n_files:,} FASTA files ({n_seqs:,} sequences) written.")


if __name__ == "__main__":
    main()

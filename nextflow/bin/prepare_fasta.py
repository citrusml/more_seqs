#!/usr/bin/env python3
"""Sanitize FASTA headers into PhyloPyPruner-compatible `SPECIES@SEQID` format."""

import argparse
from pathlib import Path
from typing import List, Tuple


def format_ppp_header(raw_header: str, species_code_len: int = 5) -> str:
    """Format a raw FASTA header into ``SPECIES@SEQID`` for PhyloPyPruner.

    Parameters
    ----------
    raw_header : str
        Header line without leading ``>``.
    species_code_len : int, optional
        Length of leading species mnemonic (``chars``), by default 5.

    Returns
    -------
    str
        Sanitized identifier formatted as ``SPECIES@SEQID``.
    """
    token = raw_header.strip().split()[0]
    if "@" in token:
        return token
    species = token[:species_code_len]
    return f"{species}@{token}"


def parse_fasta(path: Path) -> List[Tuple[str, str]]:
    """Read sequences from a FASTA file."""
    entries: List[Tuple[str, str]] = []
    header = ""
    seq_parts: List[str] = []
    with path.open("r", encoding="utf-8") as handle:
        for line in handle:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if header:
                    entries.append((header, "".join(seq_parts)))
                header = s[1:]
                seq_parts = []
            else:
                seq_parts.append(s)
        if header:
            entries.append((header, "".join(seq_parts)))
    return entries


def main() -> None:
    """Sanitize FASTA headers and skip files exceeding ``--max-seqs``."""
    parser = argparse.ArgumentParser(description="Prepare FASTA for Nextflow & PhyloPyPruner.")
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--max-seqs", type=int, default=500)
    args = parser.parse_args()

    entries = parse_fasta(args.input)
    if not entries or len(entries) > args.max_seqs:
        # Exit 0 without creating output so Nextflow `optional: true` skips >max_seqs cleanly
        return

    lines: List[str] = []
    for raw_hdr, seq in entries:
        clean_id = format_ppp_header(raw_hdr)
        lines.append(f">{clean_id}\n{seq}\n")
    args.output.write_text("".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()

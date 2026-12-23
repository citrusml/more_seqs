#!/usr/bin/env python3
"""Compute per-HOG pairwise sequence similarity (SSS) and identity statistics."""

import argparse
import json
from pathlib import Path
import statistics
from typing import Dict, List

from Bio import Align, SeqIO
from Bio.Align import substitution_matrices

from run_nj import score_aligned_pair


def compute_hog_sss_stats(
    fasta_path: Path,
    dataset: str,
    hog_id: str,
    gap_open: float = 10.0,
    gap_extend: float = 1.0,
) -> Dict[str, object]:
    """Compute pairwise SSS (BLOSUM62 normalized score) and identity for one HOG.

    Parameters
    ----------
    fasta_path : Path
        Input FASTA file for a single HOG.
    dataset : str
        Dataset label (e.g., ``"euk"`` or ``"bac"``).
    hog_id : str
        HOG identifier (e.g., ``"HOG_F0847679"``).
    gap_open : float, optional
        Affine gap open penalty, by default 10.0.
    gap_extend : float, optional
        Affine gap extension penalty, by default 1.0.

    Returns
    -------
    Dict[str, object]
        Dictionary matching ``hog_similarity_summary.csv`` columns.
    """
    records = list(SeqIO.parse(str(fasta_path), "fasta"))
    seqs = [str(rec.seq).replace("-", "") for rec in records]
    n = len(seqs)
    lengths = [len(s) for s in seqs]

    blosum62 = substitution_matrices.load("BLOSUM62")
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = blosum62
    aligner.open_gap_score = -gap_open
    aligner.extend_gap_score = -gap_extend

    self_scores = [
        score_aligned_pair(s, s, blosum62, gap_open, gap_extend) for s in seqs
    ]

    sss_vals: List[float] = []
    id_vals: List[float] = []

    for i in range(n):
        for j in range(i + 1, n):
            aln = aligner.align(seqs[i], seqs[j])[0]
            al1, al2 = aln[0], aln[1]
            s_ij = aln.score
            if self_scores[i] > 0 and self_scores[j] > 0:
                w_ij = 0.5 * ((s_ij / self_scores[i]) + (s_ij / self_scores[j]))
                w_ij = max(0.0, min(1.0, w_ij))
            else:
                w_ij = 0.0
            sss_vals.append(w_ij)

            aligned_cols = 0
            matches = 0
            for a, b in zip(al1, al2):
                if a != "-" or b != "-":
                    aligned_cols += 1
                    if a == b and a != "-":
                        matches += 1
            id_vals.append(matches / aligned_cols if aligned_cols > 0 else 0.0)

    return {
        "dataset": dataset,
        "hog_id": hog_id,
        "fasta_file": fasta_path.name,
        "num_taxa": n,
        "num_pairs": len(sss_vals),
        "mean_seq_len": round(statistics.mean(lengths), 2) if lengths else 0.0,
        "min_seq_len": min(lengths) if lengths else 0,
        "max_seq_len": max(lengths) if lengths else 0,
        "mean_sss": statistics.mean(sss_vals) if sss_vals else 0.0,
        "median_sss": statistics.median(sss_vals) if sss_vals else 0.0,
        "min_sss": min(sss_vals) if sss_vals else 0.0,
        "max_sss": max(sss_vals) if sss_vals else 0.0,
        "std_sss": statistics.stdev(sss_vals) if len(sss_vals) > 1 else 0.0,
        "mean_identity": statistics.mean(id_vals) if id_vals else 0.0,
        "median_identity": statistics.median(id_vals) if id_vals else 0.0,
        "min_identity": min(id_vals) if id_vals else 0.0,
        "max_identity": max(id_vals) if id_vals else 0.0,
        "std_identity": statistics.stdev(id_vals) if len(id_vals) > 1 else 0.0,
    }


def main() -> None:
    """CLI entrypoint for per-HOG SSS computation."""
    parser = argparse.ArgumentParser(description="Compute per-HOG SSS statistics.")
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--dataset", type=str, required=True)
    parser.add_argument("--hog-id", type=str, required=True)
    parser.add_argument("--gap-open", type=float, default=10.0)
    parser.add_argument("--gap-extend", type=float, default=1.0)
    args = parser.parse_args()

    stats = compute_hog_sss_stats(
        fasta_path=args.input,
        dataset=args.dataset,
        hog_id=args.hog_id,
        gap_open=args.gap_open,
        gap_extend=args.gap_extend,
    )
    args.output.write_text(json.dumps(stats, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()

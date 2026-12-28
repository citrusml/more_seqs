#!/usr/bin/env python3
"""Compute MSA-NJ or PSA-NJ trees (Poisson / SSS linear) using RapidNJ."""

import argparse
import math
from pathlib import Path
import shutil
import subprocess
import tempfile
from typing import List, Optional, Tuple

from Bio import Align, SeqIO
from Bio.Align import substitution_matrices


def poisson_distance(seq1: str, seq2: str) -> float:
    """Compute Poisson-corrected evolutionary distance between two aligned sequences.

    Parameters
    ----------
    seq1 : str
        First aligned amino acid sequence.
    seq2 : str
        Second aligned amino acid sequence.

    Returns
    -------
    float
        Poisson distance ``-ln(max(1 - p, 1e-6))`` (``substitutions/site``).
    """
    valid = 0
    diff = 0
    for a, b in zip(seq1, seq2):
        if a != "-" and b != "-":
            valid += 1
            if a != b:
                diff += 1
    if valid == 0:
        return 5.0
    p = diff / valid
    return -math.log(max(1.0 - p, 1e-6))


def sss_linear_distance(
    score_ij: float,
    score_ii: float,
    score_jj: float,
) -> float:
    """Compute SSS linear distance ``1 - w_ij`` from BLOSUM62 alignment scores.

    Parameters
    ----------
    score_ij : float
        Pairwise alignment score between sequence i and j.
    score_ii : float
        Self-alignment score of sequence i.
    score_jj : float
        Self-alignment score of sequence j.

    Returns
    -------
    float
        Bounded similarity distance in ``[0.0, 1.0]`` (``unitless``).
    """
    if score_ii <= 0.0 or score_jj <= 0.0:
        return 1.0
    w_ij = 0.5 * ((score_ij / score_ii) + (score_ij / score_jj))
    w_ij = max(0.0, min(1.0, w_ij))
    return 1.0 - w_ij


def score_aligned_pair(seq1: str, seq2: str, matrix: substitution_matrices.Array, gap_open: float, gap_extend: float) -> float:
    """Score two already-aligned sequences with BLOSUM62 and affine gaps."""
    score = 0.0
    in_gap = False
    for a, b in zip(seq1, seq2):
        if a == "-" and b == "-":
            continue
        if a == "-" or b == "-":
            score -= gap_extend if in_gap else gap_open
            in_gap = True
        else:
            in_gap = False
            aa = a if a in matrix.alphabet else "X"
            bb = b if b in matrix.alphabet else "X"
            score += float(matrix[aa, bb])
    return score


def build_distance_matrix(
    seqs: List[str],
    mode: str,
    dist: str,
    gap_open: float,
    gap_extend: float,
) -> List[List[float]]:
    """Build an N x N symmetric distance matrix for RapidNJ."""
    n = len(seqs)
    mat = [[0.0] * n for _ in range(n)]
    blosum62 = substitution_matrices.load("BLOSUM62")

    aligner = None
    if mode == "psa":
        aligner = Align.PairwiseAligner()
        aligner.mode = "global"
        aligner.substitution_matrix = blosum62
        aligner.open_gap_score = -gap_open
        aligner.extend_gap_score = -gap_extend

    self_scores: List[float] = []
    if dist == "sss_linear":
        for s in seqs:
            ungapped = s.replace("-", "")
            self_scores.append(score_aligned_pair(ungapped, ungapped, blosum62, gap_open, gap_extend))

    for i in range(n):
        for j in range(i + 1, n):
            if mode == "msa":
                al1, al2 = seqs[i], seqs[j]
            else:
                assert aligner is not None
                aln = aligner.align(seqs[i].replace("-", ""), seqs[j].replace("-", ""))[0]
                al1, al2 = aln[0], aln[1]

            if dist == "poisson":
                d = poisson_distance(al1, al2)
            else:
                s_ij = aln.score if mode == "psa" else score_aligned_pair(al1, al2, blosum62, gap_open, gap_extend)
                d = sss_linear_distance(s_ij, self_scores[i], self_scores[j])

            mat[i][j] = d
            mat[j][i] = d
    return mat


def write_phylip_and_run_rapidnj(
    names: List[str],
    mat: List[List[float]],
    out_tree: Path,
    fastme_out: Optional[Path] = None,
) -> None:
    """Write a relaxed PHYLIP distance matrix and run RapidNJ (and optionally FastME NNI+SPR)."""
    n = len(names)
    lines = [f"   {n}\n"]
    for i in range(n):
        row = (
            f"{names[i]:<10}"
            + "".join(f"  {max(0.0, mat[i][j]):.6f}" for j in range(n))
            + "\n"
        )
        lines.append(row)

    with tempfile.TemporaryDirectory() as tmpdir:
        phylip_path = Path(tmpdir) / "dist.phylip"
        phylip_path.write_text("".join(lines), encoding="utf-8")
        res = subprocess.run(
            ["rapidnj", "-i", "pd", "-o", "t", str(phylip_path)],
            capture_output=True,
            text=True,
            check=True,
        )
        nwk = res.stdout.replace("'", "").strip()
        out_tree.write_text(nwk + "\n", encoding="utf-8")

        if fastme_out is not None:
            fastme_bin = shutil.which("fastme")
            if not fastme_bin:
                raise RuntimeError("fastme binary not found in PATH.")
            fm_tmp = Path(tmpdir) / "fastme.nwk"
            fm_res = subprocess.run(
                [
                    fastme_bin,
                    "-i", str(phylip_path),
                    "-u", str(out_tree),
                    "-o", str(fm_tmp),
                    "-nB",
                    "-s",
                ],
                capture_output=True,
                text=True,
            )
            if fm_res.returncode != 0 or not fm_tmp.exists() or fm_tmp.stat().st_size == 0:
                prior_err = fm_res.stderr.strip()
                fm_res = subprocess.run(
                    [
                        fastme_bin,
                        "-i", str(phylip_path),
                        "-o", str(fm_tmp),
                        "-m", "N",
                        "-nB",
                        "-s",
                    ],
                    capture_output=True,
                    text=True,
                )
                if fm_res.returncode != 0 or not fm_tmp.exists() or fm_tmp.stat().st_size == 0:
                    raise RuntimeError(
                        f"FastME failed (exit {fm_res.returncode}). "
                        f"-u stderr: {prior_err}; -m N stderr: {fm_res.stderr.strip()}"
                    )
            fm_nwk = fm_tmp.read_text(encoding="utf-8").replace("'", "").strip()
            fastme_out.write_text(fm_nwk + "\n", encoding="utf-8")


def main() -> None:
    """CLI entrypoint for MSA-NJ and PSA-NJ tree reconstruction."""
    parser = argparse.ArgumentParser(description="Run MSA-NJ or PSA-NJ with RapidNJ (+ optional FastME NNI+SPR).")
    parser.add_argument("--mode", choices=["msa", "psa"], required=True)
    parser.add_argument("--dist", choices=["poisson", "sss_linear"], required=True)
    parser.add_argument("--gap-open", type=float, default=10.0)
    parser.add_argument("--gap-extend", type=float, default=1.0)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--fastme-out", type=Path, default=None, help="Optional output path for FastME NNI+SPR (-n B -s) tree.")
    args = parser.parse_args()

    records = list(SeqIO.parse(str(args.input), "fasta"))
    names = [rec.id for rec in records]
    seqs = [str(rec.seq) for rec in records]

    mat = build_distance_matrix(seqs, args.mode, args.dist, args.gap_open, args.gap_extend)
    write_phylip_and_run_rapidnj(names, mat, args.output, fastme_out=args.fastme_out)


if __name__ == "__main__":
    main()

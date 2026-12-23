#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -N ds1_bench_nf
#$ -l s_vmem=8G
#$ -l mem_req=8G

set -euo pipefail

# Example NIGSC submission script for Dataset 1 Benchmark
# Adjust PATH / micromamba / module loads according to your NIGSC environment.

FASTA_DIR="${1:-../data/ds1_euk_fasta}"
OUTDIR="${2:-../results/ds1_euk_benchmark}"
PPP_GUIDE="${3:-fasttree}"

nextflow run main.nf \
    -profile nigsc \
    --fasta_dir "${FASTA_DIR}" \
    --outdir "${OUTDIR}" \
    --ppp_guide "${PPP_GUIDE}" \
    --max_seqs 500 \
    -resume

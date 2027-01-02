#!/bin/bash
#BSUB -J r2t_ds3
#BSUB -q mafft
#BSUB -n 8
#BSUB -M 16GB
#BSUB -W 6:00
#BSUB -o logs/r2t_ds3.out
#BSUB -e logs/r2t_ds3.err

set -euo pipefail

export PATH="$HOME/bin:$PATH"
eval "$(micromamba shell hook --shell bash)"
micromamba activate phylomethod_env
export PATH="$CONDA_PREFIX/bin:$HOME/bin:$PATH"

if [ -n "${LS_SUBCWD:-}" ] && [ -f "${LS_SUBCWD}/compute_r2t_stats.py" ]; then
    NF_DIR="${LS_SUBCWD}"
elif [ -f "/lustre10/home/citrusml2004/more_seqs/nextflow/compute_r2t_stats.py" ]; then
    NF_DIR="/lustre10/home/citrusml2004/more_seqs/nextflow"
elif [ -f "${HOME}/more_seqs/nextflow/compute_r2t_stats.py" ]; then
    NF_DIR="${HOME}/more_seqs/nextflow"
else
    NF_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
fi
MORE_SEQS_ROOT="$(cd "${NF_DIR}/.." && pwd)"

DATASET="${DATASET:-euk}"
BENCH_DIR="${BENCH_DIR:-${MORE_SEQS_ROOT}/results/ds3_${DATASET}_benchmark}"
WORKERS="${WORKERS:-8}"

echo "=== Computing MAD R2T stats for DS3 (${DATASET}) ==="
echo "BENCH_DIR=${BENCH_DIR}"

python3 "${NF_DIR}/compute_r2t_stats.py" \
    --trees-dir "${BENCH_DIR}/trees/msa_iqtree2_mfp" \
    --output    "${BENCH_DIR}/r2t_stats.csv" \
    --workers   "${WORKERS}" \
    --mad

echo "=== Completed MAD R2T stats for DS3 (${DATASET}) ==="

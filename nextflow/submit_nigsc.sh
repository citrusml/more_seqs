#!/bin/bash
#BSUB -J ds1_bench_nf
#BSUB -q mafft
#BSUB -n 4
#BSUB -M 16GB
#BSUB -W 24:00
#BSUB -o logs/ds1_bench_bsub.out
#BSUB -e logs/ds1_bench_bsub.err

set -euo pipefail

export PATH="$HOME/bin:$PATH"
eval "$(micromamba shell hook --shell bash)"
micromamba activate phylomethod_env
export PATH="$CONDA_PREFIX/bin:$HOME/bin:$PATH"

if [ -n "${LS_SUBCWD:-}" ] && [ -f "${LS_SUBCWD}/main.nf" ]; then
    NF_DIR="${LS_SUBCWD}"
elif [ -n "${LS_SUBCWD:-}" ] && [ -f "${LS_SUBCWD}/nextflow/main.nf" ]; then
    NF_DIR="${LS_SUBCWD}/nextflow"
elif [ -f "/lustre10/home/citrusml2004/more_seqs/nextflow/main.nf" ]; then
    NF_DIR="/lustre10/home/citrusml2004/more_seqs/nextflow"
elif [ -f "${HOME}/more_seqs/nextflow/main.nf" ]; then
    NF_DIR="${HOME}/more_seqs/nextflow"
else
    NF_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
fi
MORE_SEQS_ROOT="$(cd "${NF_DIR}/.." && pwd)"

DATASET="${DATASET:-euk}"
RUN_NAME="${RUN_NAME:-ds1_${DATASET}}"
TAXA_TSV="${TAXA_TSV:-${MORE_SEQS_ROOT}/taxa/${DATASET}_taxa.tsv}"
FASTA_DIR="${FASTA_DIR:-${MORE_SEQS_ROOT}/data/ds1_${DATASET}_fasta}"
OUTDIR="${OUTDIR:-${MORE_SEQS_ROOT}/results/${RUN_NAME}_benchmark}"
PPP_GUIDE="${PPP_GUIDE:-fasttree}"
LAUNCH_DIR="${MORE_SEQS_ROOT}/work/${RUN_NAME}"
LOG_DIR="${NF_DIR}/logs"

mkdir -p "${OUTDIR}" "${LAUNCH_DIR}" "${LOG_DIR}"
export NXF_OPTS="-Xms2g -Xmx12g"

echo "=== Running ${RUN_NAME} Benchmark (${DATASET}, guide=${PPP_GUIDE}) ==="
echo "NF_DIR=${NF_DIR}"
echo "FASTA_DIR=${FASTA_DIR}"
echo "OUTDIR=${OUTDIR}"
echo "LOG_FILE=${LOG_DIR}/${RUN_NAME}.log"

(
    cd "${LAUNCH_DIR}"
    nextflow run "${NF_DIR}/main.nf" \
        -c "${NF_DIR}/nextflow.config" \
        -work-dir "${LAUNCH_DIR}/work" \
        -profile nigsc \
        -ansi-log true \
        --dataset "${DATASET}" \
        --taxa_tsv "${TAXA_TSV}" \
        --fasta_dir "${FASTA_DIR}" \
        --outdir "${OUTDIR}" \
        --ppp_guide "${PPP_GUIDE}" \
        --max_seqs 500 \
        -with-trace "${OUTDIR}/trace.tsv" \
        -resume
) > "${LOG_DIR}/${RUN_NAME}.log" 2>&1

echo "=== ${RUN_NAME} Benchmark (${DATASET}) completed ==="

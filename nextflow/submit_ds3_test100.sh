#!/bin/bash
#BSUB -J ds3_test100
#BSUB -q mafft
#BSUB -n 4
#BSUB -M 16GB
#BSUB -W 24:00
#BSUB -o logs/ds3_test100_bsub.out
#BSUB -e logs/ds3_test100_bsub.err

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
N_SAMPLE="${N_SAMPLE:-100}"
SEED="${SEED:-42}"
PPP_BASE="${MORE_SEQS_ROOT}/results/ds3_${DATASET}_ppp_ls_clean"

if [ -d "${PPP_BASE}/phylopypruner_output/output_alignments" ]; then
    SRC_DIR="${PPP_BASE}/phylopypruner_output/output_alignments"
elif [ -d "${PPP_BASE}/output_alignments" ]; then
    SRC_DIR="${PPP_BASE}/output_alignments"
else
    echo "ERROR: output_alignments not found under ${PPP_BASE}" >&2
    exit 1
fi

TAXA_TSV="${MORE_SEQS_ROOT}/taxa/${DATASET}_taxa.tsv"
FASTA_DIR="${MORE_SEQS_ROOT}/data/ds3_${DATASET}_test${N_SAMPLE}_fasta"
OUTDIR="${MORE_SEQS_ROOT}/results/ds3_${DATASET}_test${N_SAMPLE}_benchmark"
LAUNCH_DIR="${MORE_SEQS_ROOT}/work/ds3_${DATASET}_test${N_SAMPLE}"
LOG_DIR="${NF_DIR}/logs"

mkdir -p "${FASTA_DIR}" "${OUTDIR}" "${LAUNCH_DIR}" "${LOG_DIR}"

# Reproducibly sample N_SAMPLE FASTA files via symlinks (only if directory is empty)
if [ -z "$(ls -A "${FASTA_DIR}" 2>/dev/null)" ]; then
    python3 - "${SRC_DIR}" "${FASTA_DIR}" "${N_SAMPLE}" "${SEED}" <<'PYEOF'
import random
import sys
from pathlib import Path

src_dir = Path(sys.argv[1])
dst_dir = Path(sys.argv[2])
n_sample = int(sys.argv[3])
seed = int(sys.argv[4])

files = sorted(
    p for p in src_dir.iterdir()
    if p.is_file() and p.suffix.lower() in {".fa", ".fas", ".fasta"}
)
if len(files) < n_sample:
    raise SystemExit(f"Not enough files in {src_dir}: {len(files)} < {n_sample}")

rng = random.Random(seed)
chosen = sorted(rng.sample(files, n_sample))
for p in chosen:
    (dst_dir / p.name).symlink_to(p.resolve())
print(f"Linked {len(chosen)} files from {src_dir} -> {dst_dir} (seed={seed})")
PYEOF
else
    echo "Reusing existing sampled FASTAs in ${FASTA_DIR} ($(ls -1 "${FASTA_DIR}" | wc -l) files)"
fi

export NXF_OPTS="-Xms2g -Xmx12g"

echo "=== Running Dataset 3 (Pattern A) Test (${DATASET}, n=${N_SAMPLE}, seed=${SEED}) ==="
echo "SRC_DIR=${SRC_DIR}"
echo "FASTA_DIR=${FASTA_DIR}"
echo "OUTDIR=${OUTDIR}"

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
        --ppp_guide fasttree \
        --chunk_size 5 \
        --max_seqs 500 \
        -with-trace "${OUTDIR}/trace.tsv" \
        -resume
) > "${LOG_DIR}/ds3_${DATASET}_test${N_SAMPLE}.log" 2>&1

echo "=== Dataset 3 Test (${DATASET}, n=${N_SAMPLE}) completed ==="

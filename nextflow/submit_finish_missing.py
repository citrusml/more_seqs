#!/usr/bin/env python3
"""Find missing IQ-TREE2/MFP trees or eval JSONs and submit them in 4-HOG LSF jobs."""

import argparse
from pathlib import Path
import subprocess
from typing import List, Tuple


def find_missing_hogs(outdir: Path) -> Tuple[List[str], List[str]]:
    """Return HOG IDs missing IQ-TREE output or evaluation JSON.

    Parameters
    ----------
    outdir : Path
        Nextflow benchmark output directory (e.g., ``results/ds1_euk_benchmark``).

    Returns
    -------
    Tuple[List[str], List[str]]
        ``(missing_iqtree_hogs, missing_eval_only_hogs)``.
    """
    msa_dir = outdir / "msa_linsi"
    iq_dir = outdir / "trees" / "msa_iqtree2_mfp"
    eval_dir = outdir / "eval_per_hog"

    all_hogs = sorted(p.name.replace(".msa.fa", "") for p in msa_dir.glob("*.msa.fa"))
    missing_iq: List[str] = []
    missing_eval_only: List[str] = []

    for hog in all_hogs:
        iq_path = iq_dir / f"{hog}.nwk"
        ev_path = eval_dir / f"{hog}.eval.json"
        has_iq = iq_path.exists() and iq_path.stat().st_size > 0
        has_ev = ev_path.exists() and ev_path.stat().st_size > 0
        if not has_iq:
            missing_iq.append(hog)
        elif not has_ev:
            missing_eval_only.append(hog)
    return missing_iq, missing_eval_only


def chunk_hogs(hogs: List[str], chunk_size: int) -> List[List[str]]:
    """Split a list of HOG IDs into chunks of at most ``chunk_size``."""
    return [hogs[i : i + chunk_size] for i in range(0, len(hogs), chunk_size)]


def build_batch_script(
    dataset: str,
    outdir: Path,
    taxa_tsv: Path,
    eval_script: Path,
    hogs: List[str],
    job_name: str,
    log_dir: Path,
    queue: str = "mafft",
    cpus: int = 4,
    mem_gb: int = 16,
    walltime: str = "24:00",
) -> str:
    """Build an LSF submission script for a batch of HOGs."""
    hog_args = " ".join(hogs)
    return f"""#!/bin/bash
#BSUB -J {job_name}
#BSUB -q {queue}
#BSUB -n {cpus}
#BSUB -M {mem_gb}GB
#BSUB -W {walltime}
#BSUB -o {log_dir}/{job_name}.out
#BSUB -e {log_dir}/{job_name}.err

set -uo pipefail
export PATH="$HOME/bin:$PATH"
eval "$(micromamba shell hook --shell bash)"
micromamba activate phylomethod_env
export PATH="$CONDA_PREFIX/bin:$HOME/bin:$PATH"

if command -v iqtree2 >/dev/null 2>&1; then
    IQBIN=iqtree2
elif command -v iqtree3 >/dev/null 2>&1; then
    IQBIN=iqtree3
elif command -v iqtree >/dev/null 2>&1; then
    IQBIN=iqtree
else
    echo "ERROR: iqtree2/iqtree3/iqtree not found" >&2
    exit 127
fi

OUTDIR="{outdir}"
TAXA_TSV="{taxa_tsv}"
EVAL_PY="{eval_script}"
TMPBASE=$(mktemp -d)
trap 'rm -rf "$TMPBASE"' EXIT

mkdir -p "$OUTDIR/trees/msa_iqtree2_mfp" "$OUTDIR/eval_per_hog"

for hog in {hog_args}; do
    echo "=== Processing $hog ($(date)) ==="
    msa="$OUTDIR/msa_linsi/${{hog}}.msa.fa"
    iq_out="$OUTDIR/trees/msa_iqtree2_mfp/${{hog}}.nwk"
    ev_out="$OUTDIR/eval_per_hog/${{hog}}.eval.json"

    if [ ! -s "$iq_out" ]; then
        prefix="$TMPBASE/iq_${{hog}}"
        if ! $IQBIN -s "$msa" -m MFP -alrt 1000 -T {cpus} --prefix "$prefix" --redo; then
            echo "WARN: -m MFP failed for $hog; falling back to -m TEST (no FreeRate)" >&2
            rm -f "${{prefix}}"*
            $IQBIN -s "$msa" -m TEST -alrt 1000 -T {cpus} --prefix "$prefix" --redo
        fi
        if [ -s "${{prefix}}.treefile" ]; then
            cp "${{prefix}}.treefile" "$iq_out"
        fi
    fi

    if [ -s "$iq_out" ] && [ ! -s "$ev_out" ]; then
        python3 "$EVAL_PY" \
            --dataset {dataset} \
            --hog-id "$hog" \
            --taxa-tsv "$TAXA_TSV" \
            --sss-json "$OUTDIR/sss_per_hog/${{hog}}.sss.json" \
            --output "$ev_out" \
            --tree "msa_ml=$iq_out" \
            --tree "msa_fasttree=$OUTDIR/trees/msa_fasttree/${{hog}}.nwk" \
            --tree "msa_nj_poisson=$OUTDIR/trees/msa_nj_poisson/${{hog}}.nwk" \
            --tree "msa_nj_sss_linear=$OUTDIR/trees/msa_nj_sss_linear/${{hog}}.nwk" \
            --tree "psa_nj_poisson=$OUTDIR/trees/psa_nj_poisson/${{hog}}.nwk" \
            --tree "psa_nj_sss_linear=$OUTDIR/trees/psa_nj_sss_linear/${{hog}}.nwk" \
            --tree "gs=$OUTDIR/trees/gs/${{hog}}.nwk"
    fi
done
echo "=== Batch {job_name} finished ($(date)) ==="
"""


def main() -> None:
    """Detect missing HOGs and generate (or submit) 4-HOG LSF batch scripts."""
    parser = argparse.ArgumentParser(description="Finish missing IQ-TREE & eval HOGs in small LSF batches.")
    parser.add_argument("--dataset", choices=["euk", "bac"], required=True)
    parser.add_argument("--chunk-size", type=int, default=4)
    parser.add_argument("--cpus", type=int, default=4)
    parser.add_argument("--mem-gb", type=int, default=16)
    parser.add_argument("--walltime", type=str, default="24:00")
    parser.add_argument("--outdir", type=Path, default=None)
    parser.add_argument("--submit", action="store_true", help="Immediately submit scripts via bsub.")
    args = parser.parse_args()

    nf_dir = Path(__file__).resolve().parent
    more_seqs_root = nf_dir.parent
    outdir = args.outdir or (more_seqs_root / "results" / f"ds1_{args.dataset}_benchmark")
    taxa_tsv = more_seqs_root / "taxa" / f"{args.dataset}_taxa.tsv"
    eval_script = nf_dir / "bin" / "evaluate_hog.py"
    log_dir = nf_dir / "logs" / f"rescue_{args.dataset}"
    script_dir = nf_dir / "logs" / f"rescue_{args.dataset}_scripts"
    log_dir.mkdir(parents=True, exist_ok=True)
    script_dir.mkdir(parents=True, exist_ok=True)

    missing_iq, missing_eval_only = find_missing_hogs(outdir)
    all_missing = missing_iq + missing_eval_only
    print(f"[{args.dataset}] missing IQ-TREE: {len(missing_iq)}, missing eval only: {len(missing_eval_only)}, total: {len(all_missing)}")

    if not all_missing:
        print("Nothing to run! Ready for aggregate_results.py.")
        return

    batches = chunk_hogs(all_missing, args.chunk_size)
    print(f"Created {len(batches)} batch scripts (chunk_size={args.chunk_size}) in {script_dir}")

    for idx, batch in enumerate(batches, start=1):
        job_name = f"rs_{args.dataset}_{idx:03d}"
        sh_path = script_dir / f"{job_name}.sh"
        content = build_batch_script(
            dataset=args.dataset,
            outdir=outdir,
            taxa_tsv=taxa_tsv,
            eval_script=eval_script,
            hogs=batch,
            job_name=job_name,
            log_dir=log_dir,
            cpus=args.cpus,
            mem_gb=args.mem_gb,
            walltime=args.walltime,
        )
        sh_path.write_text(content, encoding="utf-8")
        sh_path.chmod(0o755)
        if args.submit:
            with sh_path.open("r", encoding="utf-8") as fh:
                res = subprocess.run(["bsub"], stdin=fh, capture_output=True, text=True)
                print(f"  [{idx}/{len(batches)}] {job_name}: {res.stdout.strip() or res.stderr.strip()}")

    if not args.submit:
        print("Dry-run complete. Re-run with --submit to submit all batches via bsub.")


if __name__ == "__main__":
    main()

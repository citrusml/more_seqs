#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * Dataset 1 Phylogenetic Benchmark Pipeline (NIGSC / Nextflow DSL2, chunked)
 *
 * Processes bundle `params.chunk_size` (default 20) HOGs per LSF job to
 * minimize scheduler overhead.
 */

process PREPARE_FASTA {
    tag "${chunk_id}"
    publishDir "${params.outdir}/clean_fasta", pattern: "*.clean.fa", mode: 'copy'

    input:
    tuple val(chunk_id), path(raw_fastas)

    output:
    tuple val(chunk_id), path("*.clean.fa"), optional: true

    script:
    """
    for fa in ${raw_fastas}; do
        base=\$(basename "\$fa")
        hog="\${base%.*}"
        prepare_fasta.py \
            --input "\$fa" \
            --output "\${hog}.clean.fa" \
            --max-seqs ${params.max_seqs}
    done
    """
}

process COMPUTE_SSS {
    tag "${chunk_id}"
    publishDir "${params.outdir}/sss_per_hog", pattern: "*.sss.json", mode: 'copy'

    input:
    tuple val(chunk_id), path(clean_fastas)

    output:
    tuple val(chunk_id), path("*.sss.json")

    script:
    """
    for fa in ${clean_fastas}; do
        hog=\$(basename "\$fa" .clean.fa)
        compute_sss.py \
            --input "\$fa" \
            --output "\${hog}.sss.json" \
            --dataset ${params.dataset} \
            --hog-id "\$hog" \
            --gap-open ${params.gap_open} \
            --gap-extend ${params.gap_extend}
    done
    """
}

process MAFFT_LINSI {
    tag "${chunk_id}"
    publishDir "${params.outdir}/msa_linsi", pattern: "*.msa.fa", mode: 'copy'

    input:
    tuple val(chunk_id), path(clean_fastas)

    output:
    tuple val(chunk_id), path("*.msa.fa")

    script:
    """
    for fa in ${clean_fastas}; do
        hog=\$(basename "\$fa" .clean.fa)
        mafft --localpair --maxiterate 1000 --thread ${task.cpus} "\$fa" > "\${hog}.msa.fa"
    done
    """
}

process IQTREE2_MFP {
    tag "${chunk_id}"
    publishDir "${params.outdir}/trees/msa_iqtree2_mfp", pattern: "*.iq.nwk", mode: 'copy', saveAs: { fn -> fn.replace('.iq.nwk', '.nwk') }

    input:
    tuple val(chunk_id), path(msa_fastas)

    output:
    tuple val(chunk_id), path("*.iq.nwk")

    script:
    """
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
    for msa in ${msa_fastas}; do
        hog=\$(basename "\$msa" .msa.fa)
        if ! \$IQBIN -s "\$msa" -m MFP -alrt 1000 -T ${task.cpus} --prefix "iq_\${hog}" --redo; then
            echo "WARN: -m MFP failed for \${hog}; falling back to -m TEST" >&2
            rm -f "iq_\${hog}"*
            \$IQBIN -s "\$msa" -m TEST -alrt 1000 -T ${task.cpus} --prefix "iq_\${hog}" --redo
        fi
        cp "iq_\${hog}.treefile" "\${hog}.iq.nwk"
    done
    """
}

process FASTTREE {
    tag "${chunk_id}"
    publishDir "${params.outdir}/trees/msa_fasttree", pattern: "*.ft.nwk", mode: 'copy', saveAs: { fn -> fn.replace('.ft.nwk', '.nwk') }

    input:
    tuple val(chunk_id), path(msa_fastas)

    output:
    tuple val(chunk_id), path("*.ft.nwk")

    script:
    """
    for msa in ${msa_fastas}; do
        hog=\$(basename "\$msa" .msa.fa)
        FastTree -gamma "\$msa" > "\${hog}.ft.nwk"
    done
    """
}

process MSA_NJ {
    tag "${chunk_id}"
    publishDir "${params.outdir}/trees/msa_nj_poisson", pattern: "*.msa_nj_p.nwk", mode: 'copy', saveAs: { fn -> fn.replace('.msa_nj_p.nwk', '.nwk') }
    publishDir "${params.outdir}/trees/msa_nj_poisson_nni_spr", pattern: "*.msa_nj_p_fm.nwk", mode: 'copy', saveAs: { fn -> fn.replace('.msa_nj_p_fm.nwk', '.nwk') }
    publishDir "${params.outdir}/trees/msa_nj_sss_linear", pattern: "*.msa_nj_s.nwk", mode: 'copy', saveAs: { fn -> fn.replace('.msa_nj_s.nwk', '.nwk') }
    publishDir "${params.outdir}/trees/msa_nj_sss_linear_nni_spr", pattern: "*.msa_nj_s_fm.nwk", mode: 'copy', saveAs: { fn -> fn.replace('.msa_nj_s_fm.nwk', '.nwk') }

    input:
    tuple val(chunk_id), path(msa_fastas)

    output:
    tuple val(chunk_id), path("*.msa_nj_p.nwk"), path("*.msa_nj_p_fm.nwk"), path("*.msa_nj_s.nwk"), path("*.msa_nj_s_fm.nwk")

    script:
    """
    for msa in ${msa_fastas}; do
        hog=\$(basename "\$msa" .msa.fa)
        run_nj.py --mode msa --dist poisson    --input "\$msa" --output "\${hog}.msa_nj_p.nwk" --fastme-out "\${hog}.msa_nj_p_fm.nwk"
        run_nj.py --mode msa --dist sss_linear --input "\$msa" --output "\${hog}.msa_nj_s.nwk" --fastme-out "\${hog}.msa_nj_s_fm.nwk"
    done
    """
}

process PSA_NJ {
    tag "${chunk_id}"
    publishDir "${params.outdir}/trees/psa_nj_poisson", pattern: "*.psa_nj_p.nwk", mode: 'copy', saveAs: { fn -> fn.replace('.psa_nj_p.nwk', '.nwk') }
    publishDir "${params.outdir}/trees/psa_nj_poisson_nni_spr", pattern: "*.psa_nj_p_fm.nwk", mode: 'copy', saveAs: { fn -> fn.replace('.psa_nj_p_fm.nwk', '.nwk') }
    publishDir "${params.outdir}/trees/psa_nj_sss_linear", pattern: "*.psa_nj_s.nwk", mode: 'copy', saveAs: { fn -> fn.replace('.psa_nj_s.nwk', '.nwk') }
    publishDir "${params.outdir}/trees/psa_nj_sss_linear_nni_spr", pattern: "*.psa_nj_s_fm.nwk", mode: 'copy', saveAs: { fn -> fn.replace('.psa_nj_s_fm.nwk', '.nwk') }

    input:
    tuple val(chunk_id), path(clean_fastas)

    output:
    tuple val(chunk_id), path("*.psa_nj_p.nwk"), path("*.psa_nj_p_fm.nwk"), path("*.psa_nj_s.nwk"), path("*.psa_nj_s_fm.nwk")

    script:
    """
    for fa in ${clean_fastas}; do
        hog=\$(basename "\$fa" .clean.fa)
        run_nj.py --mode psa --dist poisson    --gap-open ${params.gap_open} --gap-extend ${params.gap_extend} --input "\$fa" --output "\${hog}.psa_nj_p.nwk" --fastme-out "\${hog}.psa_nj_p_fm.nwk"
        run_nj.py --mode psa --dist sss_linear --gap-open ${params.gap_open} --gap-extend ${params.gap_extend} --input "\$fa" --output "\${hog}.psa_nj_s.nwk" --fastme-out "\${hog}.psa_nj_s_fm.nwk"
    done
    """
}

process GRAPH_SPLITTING {
    tag "${chunk_id}"
    publishDir "${params.outdir}/trees/gs", pattern: "*.gs.nwk", mode: 'copy', saveAs: { fn -> fn.replace('.gs.nwk', '.nwk') }

    input:
    tuple val(chunk_id), path(clean_fastas)

    output:
    tuple val(chunk_id), path("*.gs.nwk")

    script:
    """
    if command -v gs2 >/dev/null 2>&1; then
        GSBIN=gs2
    elif [ -x "\$HOME/bin/gs2" ]; then
        GSBIN="\$HOME/bin/gs2"
    elif [ -x "/lustre10/home/citrusml2004/PhyloTree_Methods_Comparison/bin/gs2" ]; then
        GSBIN="/lustre10/home/citrusml2004/PhyloTree_Methods_Comparison/bin/gs2"
    else
        echo "ERROR: gs2 not found" >&2
        exit 127
    fi
    for fa in ${clean_fastas}; do
        hog=\$(basename "\$fa" .clean.fa)
        \$GSBIN -s -l -t 1 -m ${params.gs_sens} "\$fa" | tr -d '"' > "\${hog}.gs.nwk"
    done
    """
}

process EVALUATE_HOG {
    tag "${chunk_id}"
    publishDir "${params.outdir}/eval_per_hog", pattern: "*.eval.json", mode: 'copy'

    input:
    tuple val(chunk_id), path(sss_jsons), path(iq_trees), path(ft_trees), path(msa_nj_p), path(msa_nj_p_fm), path(msa_nj_s), path(msa_nj_s_fm), path(psa_nj_p), path(psa_nj_p_fm), path(psa_nj_s), path(psa_nj_s_fm), path(gs_trees)
    path taxa_tsv

    output:
    path "*.eval.json"

    script:
    """
    for sss in ${sss_jsons}; do
        hog=\$(basename "\$sss" .sss.json)
        evaluate_hog.py \
            --dataset ${params.dataset} \
            --hog-id "\$hog" \
            --taxa-tsv ${taxa_tsv} \
            --sss-json "\$sss" \
            --output "\${hog}.eval.json" \
            --tree "msa_ml=\${hog}.iq.nwk" \
            --tree "msa_fasttree=\${hog}.ft.nwk" \
            --tree "msa_nj_poisson=\${hog}.msa_nj_p.nwk" \
            --tree "msa_nj_poisson_nni_spr=\${hog}.msa_nj_p_fm.nwk" \
            --tree "msa_nj_sss_linear=\${hog}.msa_nj_s.nwk" \
            --tree "msa_nj_sss_linear_nni_spr=\${hog}.msa_nj_s_fm.nwk" \
            --tree "psa_nj_poisson=\${hog}.psa_nj_p.nwk" \
            --tree "psa_nj_poisson_nni_spr=\${hog}.psa_nj_p_fm.nwk" \
            --tree "psa_nj_sss_linear=\${hog}.psa_nj_s.nwk" \
            --tree "psa_nj_sss_linear_nni_spr=\${hog}.psa_nj_s_fm.nwk" \
            --tree "gs=\${hog}.gs.nwk"
    done
    """
}

process AGGREGATE_RESULTS {
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path eval_jsons

    output:
    path "hog_similarity_summary.csv"
    path "dataset_tcs_summary.csv"
    path "dataset_tcsr_summary.csv"

    script:
    """
    aggregate_results.py --eval-dir . --outdir .
    """
}

process STAGE_PHYLOPYPRUNER {
    tag "${chunk_id}"
    publishDir "${params.outdir}/ppp_input", pattern: "*.ppp.fa", mode: 'copy', saveAs: { fn -> fn.replace('.ppp.fa', '.fa') }
    publishDir "${params.outdir}/ppp_input", pattern: "*.tre", mode: 'copy'

    input:
    tuple val(chunk_id), path(msa_fastas), path(guide_trees)

    output:
    tuple path("*.ppp.fa"), path("*.tre")

    script:
    """
    for msa in ${msa_fastas}; do
        hog=\$(basename "\$msa" .msa.fa)
        cp "\$msa" "\${hog}.ppp.fa"
        if [ -f "\${hog}.iq.nwk" ]; then
            cp "\${hog}.iq.nwk" "\${hog}.tre"
        elif [ -f "\${hog}.ft.nwk" ]; then
            cp "\${hog}.ft.nwk" "\${hog}.tre"
        fi
    done
    """
}

workflow {
    def step = params.chunk_size.toString().toInteger()
    def chunk_idx = 0
    raw_chunks = Channel
        .fromPath(["${params.fasta_dir}/*.fa", "${params.fasta_dir}/*.fas", "${params.fasta_dir}/*.fasta"])
        .toSortedList()
        .flatMap { all_files ->
            def groups = []
            for (int i = 0; i < all_files.size(); i += step) {
                int end = Math.min(i + step, all_files.size())
                groups << all_files.subList(i, end)
            }
            return groups
        }
        .map { files ->
            chunk_idx += 1
            tuple("chunk_${String.format('%04d', chunk_idx)}", files)
        }

    clean_chunks  = PREPARE_FASTA(raw_chunks)
    sss_chunks    = COMPUTE_SSS(clean_chunks)
    msa_chunks    = MAFFT_LINSI(clean_chunks)

    iq_chunks     = IQTREE2_MFP(msa_chunks)
    ft_chunks     = FASTTREE(msa_chunks)
    msa_nj_chunks = MSA_NJ(msa_chunks)
    psa_nj_chunks = PSA_NJ(clean_chunks)
    gs_chunks     = GRAPH_SPLITTING(clean_chunks)

    eval_inputs = sss_chunks
        .join(iq_chunks)
        .join(ft_chunks)
        .join(msa_nj_chunks)
        .join(psa_nj_chunks)
        .join(gs_chunks)

    taxa_ch    = Channel.fromPath(params.taxa_tsv).first()
    eval_jsons = EVALUATE_HOG(eval_inputs, taxa_ch)
    AGGREGATE_RESULTS(eval_jsons.collect())

    guide_chunks = (params.ppp_guide == 'iqtree2') ? iq_chunks : ft_chunks
    STAGE_PHYLOPYPRUNER(msa_chunks.join(guide_chunks))
}

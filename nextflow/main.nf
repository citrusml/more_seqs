#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * Dataset 1 Phylogenetic Benchmark Pipeline (NIGSC / Nextflow DSL2)
 *
 * Methods:
 *   1. MSA (MAFFT L-INS-i) + IQ-TREE2 (-m MFP -alrt 1000)
 *   2. MSA (MAFFT L-INS-i) + FastTree (-gamma)
 *   3. MSA (MAFFT L-INS-i) + NJ (Poisson & SSS linear via RapidNJ)
 *   4. PSA (BLOSUM62, 10/1) + NJ (Poisson & SSS linear via RapidNJ)
 *   5. GS (Graph Splitting: gs2 -s -l -t 1 -m 7.5)
 *
 * Evaluation & PhyloPyPruner compatibility:
 *   - PREPARE_FASTA formats headers as `>SPECIES@SEQID`.
 *   - COMPUTE_SSS records per-HOG SSS and sequence identity statistics.
 *   - EVALUATE_HOG computes TCS, TCSr, TCSr_norm, and TCSr2 across all 7 trees.
 *   - AGGREGATE_RESULTS writes hog_similarity_summary.csv, dataset_tcs_summary.csv,
 *     and dataset_tcsr_summary.csv matching RealData_Comparison format.
 *   - STAGE_PHYLOPYPRUNER prepares paired `<hog_id>.fa` + `<hog_id>.tre` in `ppp_input/`.
 */

process PREPARE_FASTA {
    tag "${hog_id}"
    publishDir "${params.outdir}/clean_fasta", mode: 'copy'

    input:
    tuple val(hog_id), path(raw_fasta)

    output:
    tuple val(hog_id), path("${hog_id}.clean.fa"), optional: true

    script:
    """
    prepare_fasta.py \
        --input ${raw_fasta} \
        --output ${hog_id}.clean.fa \
        --max-seqs ${params.max_seqs}
    """
}

process COMPUTE_SSS {
    tag "${hog_id}"
    publishDir "${params.outdir}/sss_per_hog", mode: 'copy'

    input:
    tuple val(hog_id), path(clean_fa)

    output:
    tuple val(hog_id), path("${hog_id}.sss.json")

    script:
    """
    compute_sss.py \
        --input ${clean_fa} \
        --output ${hog_id}.sss.json \
        --dataset ${params.dataset} \
        --hog-id ${hog_id} \
        --gap-open ${params.gap_open} \
        --gap-extend ${params.gap_extend}
    """
}

process MAFFT_LINSI {
    tag "${hog_id}"
    publishDir "${params.outdir}/msa_linsi", mode: 'copy'

    input:
    tuple val(hog_id), path(clean_fa)

    output:
    tuple val(hog_id), path("${hog_id}.msa.fa")

    script:
    """
    mafft --localpair --maxiterate 1000 --thread ${task.cpus} ${clean_fa} > ${hog_id}.msa.fa
    """
}

process IQTREE2_MFP {
    tag "${hog_id}"
    publishDir "${params.outdir}/trees/msa_iqtree2_mfp", mode: 'copy'

    input:
    tuple val(hog_id), path(msa_fa)

    output:
    tuple val(hog_id), path("${hog_id}.nwk")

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
    \$IQBIN -s ${msa_fa} -m MFP -alrt 1000 -T ${task.cpus} --prefix iq_${hog_id} --redo
    cp iq_${hog_id}.treefile ${hog_id}.nwk
    """
}

process FASTTREE {
    tag "${hog_id}"
    publishDir "${params.outdir}/trees/msa_fasttree", mode: 'copy'

    input:
    tuple val(hog_id), path(msa_fa)

    output:
    tuple val(hog_id), path("${hog_id}.nwk")

    script:
    """
    FastTree -gamma ${msa_fa} > ${hog_id}.nwk
    """
}

process MSA_NJ {
    tag "${hog_id}"
    publishDir "${params.outdir}/trees/msa_nj_poisson", pattern: "*.poisson.nwk", mode: 'copy', saveAs: { fn -> fn.replace('.poisson.nwk', '.nwk') }
    publishDir "${params.outdir}/trees/msa_nj_sss_linear", pattern: "*.sss_linear.nwk", mode: 'copy', saveAs: { fn -> fn.replace('.sss_linear.nwk', '.nwk') }

    input:
    tuple val(hog_id), path(msa_fa)

    output:
    tuple val(hog_id), path("${hog_id}.poisson.nwk"), path("${hog_id}.sss_linear.nwk")

    script:
    """
    run_nj.py --mode msa --dist poisson    --input ${msa_fa} --output ${hog_id}.poisson.nwk
    run_nj.py --mode msa --dist sss_linear --input ${msa_fa} --output ${hog_id}.sss_linear.nwk
    """
}

process PSA_NJ {
    tag "${hog_id}"
    publishDir "${params.outdir}/trees/psa_nj_poisson", pattern: "*.poisson.nwk", mode: 'copy', saveAs: { fn -> fn.replace('.poisson.nwk', '.nwk') }
    publishDir "${params.outdir}/trees/psa_nj_sss_linear", pattern: "*.sss_linear.nwk", mode: 'copy', saveAs: { fn -> fn.replace('.sss_linear.nwk', '.nwk') }

    input:
    tuple val(hog_id), path(clean_fa)

    output:
    tuple val(hog_id), path("${hog_id}.poisson.nwk"), path("${hog_id}.sss_linear.nwk")

    script:
    """
    run_nj.py --mode psa --dist poisson    --gap-open ${params.gap_open} --gap-extend ${params.gap_extend} --input ${clean_fa} --output ${hog_id}.poisson.nwk
    run_nj.py --mode psa --dist sss_linear --gap-open ${params.gap_open} --gap-extend ${params.gap_extend} --input ${clean_fa} --output ${hog_id}.sss_linear.nwk
    """
}

process GRAPH_SPLITTING {
    tag "${hog_id}"
    publishDir "${params.outdir}/trees/gs", mode: 'copy'

    input:
    tuple val(hog_id), path(clean_fa)

    output:
    tuple val(hog_id), path("${hog_id}.nwk")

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
    \$GSBIN -s -l -t 1 -m ${params.gs_sens} ${clean_fa} | tr -d '"' > ${hog_id}.nwk
    """
}

process EVALUATE_HOG {
    tag "${hog_id}"
    publishDir "${params.outdir}/eval_per_hog", mode: 'copy'

    input:
    tuple val(hog_id),
          path(sss_json),
          path(iq_tree,  stageAs: 'iq.nwk'),
          path(ft_tree,  stageAs: 'ft.nwk'),
          path(msa_nj_p, stageAs: 'msa_nj_p.nwk'),
          path(msa_nj_s, stageAs: 'msa_nj_s.nwk'),
          path(psa_nj_p, stageAs: 'psa_nj_p.nwk'),
          path(psa_nj_s, stageAs: 'psa_nj_s.nwk'),
          path(gs_tree,  stageAs: 'gs.nwk')
    path taxa_tsv

    output:
    path "${hog_id}.eval.json"

    script:
    """
    evaluate_hog.py \
        --dataset ${params.dataset} \
        --hog-id ${hog_id} \
        --taxa-tsv ${taxa_tsv} \
        --sss-json ${sss_json} \
        --output ${hog_id}.eval.json \
        --tree msa_ml=${iq_tree} \
        --tree msa_fasttree=${ft_tree} \
        --tree msa_nj_poisson=${msa_nj_p} \
        --tree msa_nj_sss_linear=${msa_nj_s} \
        --tree psa_nj_poisson=${psa_nj_p} \
        --tree psa_nj_sss_linear=${psa_nj_s} \
        --tree gs=${gs_tree}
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
    tag "${hog_id}"
    publishDir "${params.outdir}/ppp_input", mode: 'copy'

    input:
    tuple val(hog_id), path(msa_fa), path(guide_tree)

    output:
    tuple path("${hog_id}.fa"), path("${hog_id}.tre")

    script:
    """
    cp ${msa_fa} ${hog_id}.fa
    cp ${guide_tree} ${hog_id}.tre
    """
}

workflow {
    raw_fastas = Channel
        .fromPath("${params.fasta_dir}/*.fa")
        .map { f -> tuple(f.baseName, f) }

    clean_fastas = PREPARE_FASTA(raw_fastas)
    sss_jsons    = COMPUTE_SSS(clean_fastas)
    msas         = MAFFT_LINSI(clean_fastas)

    iq_trees     = IQTREE2_MFP(msas)
    ft_trees     = FASTTREE(msas)
    msa_nj_trees = MSA_NJ(msas)
    psa_nj_trees = PSA_NJ(clean_fastas)
    gs_trees     = GRAPH_SPLITTING(clean_fastas)

    eval_inputs = sss_jsons
        .join(iq_trees)
        .join(ft_trees)
        .join(msa_nj_trees)
        .join(psa_nj_trees)
        .join(gs_trees)

    taxa_ch   = Channel.fromPath(params.taxa_tsv).first()
    eval_jsons = EVALUATE_HOG(eval_inputs, taxa_ch)
    AGGREGATE_RESULTS(eval_jsons.collect())

    guide_trees = (params.ppp_guide == 'iqtree2') ? iq_trees : ft_trees
    STAGE_PHYLOPYPRUNER(msas.join(guide_trees))
}

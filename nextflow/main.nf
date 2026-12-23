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
 * PhyloPyPruner compatibility:
 *   - PREPARE_FASTA formats headers as `>SPECIES@SEQID` (e.g. `>HUMAN@HUMAN00001`).
 *   - MAFFT_LINSI publishes `.fa` MSAs and tree processes publish `.nwk` trees
 *     with matching tip labels and branch support values (IQ-TREE2 / FastTree).
 *   - `ppp_input/` collects paired `<hog_id>.fa` (MSA) and `<hog_id>.tre` (guide tree)
 *     ready for `phylopypruner --dir ppp_input --prune MI --min-taxa 20`.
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
    iqtree2 -s ${msa_fa} -m MFP -alrt 1000 -T ${task.cpus} --prefix iq_${hog_id} --redo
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
    publishDir "${params.outdir}/trees/msa_nj_poisson", pattern: "${hog_id}.poisson.nwk", mode: 'copy', saveAs: { "${hog_id}.nwk" }
    publishDir "${params.outdir}/trees/msa_nj_sss_linear", pattern: "${hog_id}.sss_linear.nwk", mode: 'copy', saveAs: { "${hog_id}.nwk" }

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
    publishDir "${params.outdir}/trees/psa_nj_poisson", pattern: "${hog_id}.poisson.nwk", mode: 'copy', saveAs: { "${hog_id}.nwk" }
    publishDir "${params.outdir}/trees/psa_nj_sss_linear", pattern: "${hog_id}.sss_linear.nwk", mode: 'copy', saveAs: { "${hog_id}.nwk" }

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
    gs2 -s -l -t 1 -m ${params.gs_sens} ${clean_fa} | tr -d '"' > ${hog_id}.nwk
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
    msas         = MAFFT_LINSI(clean_fastas)

    iq_trees     = IQTREE2_MFP(msas)
    ft_trees     = FASTTREE(msas)
    MSA_NJ(msas)
    PSA_NJ(clean_fastas)
    GRAPH_SPLITTING(clean_fastas)

    guide_trees = (params.ppp_guide == 'iqtree2') ? iq_trees : ft_trees
    ppp_pairs   = msas.join(guide_trees)
    STAGE_PHYLOPYPRUNER(ppp_pairs)
}

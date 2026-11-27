/*
 * SAIGE_SPARSE_GRM  (SAIGE step 0)
 * Builds the sparse genetic relationship matrix once per cohort.
 * Every phenotype's null model (step 1) reuses it.
 *
 * Input: a PLINK fileset of LD-pruned, common, high-quality autosomal variants.
 *        SAIGE samples numRandomMarkerforSparseKin markers from it.
 * Output: <prefix>_relatednessCutoff_<cutoff>_<n>_randomMarkersUsed.sparseGRM.mtx
 *         <same>.sparseGRM.mtx.sampleIDs.txt
 */

process SAIGE_SPARSE_GRM {
    tag "${cohort}"
    label 'process_grm'
    publishDir path: { "${params.outdir}/${cohort}/step0_sparse_grm" }, mode: 'copy'

    input:
    val  cohort
    path plink_files   // <prefix>.bed, .bim, .fam

    output:
    path "*.sparseGRM.mtx",                emit: grm
    path "*.sparseGRM.mtx.sampleIDs.txt",  emit: ids
    path "*.log",                          emit: log

    script:
    def bed    = plink_files.find { it.name.endsWith('.bed') }
    def prefix = bed.baseName
    """
    createSparseGRM.R \\
        --plinkFile=${prefix} \\
        --nThreads=${task.cpus} \\
        --outputPrefix=${cohort}_sparseGRM \\
        --numRandomMarkerforSparseKin=${params.grm_n_markers} \\
        --relatednessCutoff=${params.grm_relatedness_cutoff} \\
        2>&1 | tee ${cohort}_sparseGRM.log
    """

    stub:
    def tagname = "${cohort}_sparseGRM_relatednessCutoff_${params.grm_relatedness_cutoff}_${params.grm_n_markers}_randomMarkersUsed"
    """
    touch ${tagname}.sparseGRM.mtx
    touch ${tagname}.sparseGRM.mtx.sampleIDs.txt
    echo "stub" > ${cohort}_sparseGRM.log
    """
}

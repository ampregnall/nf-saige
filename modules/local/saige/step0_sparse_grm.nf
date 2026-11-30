/*
 * SAIGE_SPARSE_GRM  (SAIGE step 0)
 * Builds the sparse genetic relationship matrix once per population.
 * Every phenotype's null model (step 1) reuses it.
 *
 * Input:  [ meta, [<cohort>_<pop>_grm_markers.bed, .bim, .fam] ]   output of MERGE_GRM_MARKERS
 *         The set also holds rare variance-ratio markers; --minMAFforGRM keeps them
 *         out of the GRM, which samples numRandomMarkerforSparseKin common markers.
 * Output: [ meta, <id>_sparseGRM_relatednessCutoff_<cutoff>_<n>_randomMarkersUsed.sparseGRM.mtx,
 *                 <same>.sparseGRM.mtx.sampleIDs.txt ]
 */

process SAIGE_SPARSE_GRM {
    tag "${meta.id}"
    label 'process_grm'
    container "${params.saige_container}"

    input:
        tuple val(meta), path(plink_files)

    output:
        tuple val(meta), path("${prefix}_sparseGRM*.sparseGRM.mtx"), path("${prefix}_sparseGRM*.sparseGRM.mtx.sampleIDs.txt"), emit: grm
        tuple val(meta), path("${prefix}_sparseGRM.log"),                                                                       emit: log

    script:
    prefix    = task.ext.prefix ?: "${meta.id}"
    def bfile = plink_files.find { f -> f.name.endsWith('.bed') }.baseName
    """
    # Without pipefail, tee's exit status would hide a createSparseGRM.R failure
    set -o pipefail

    createSparseGRM.R \\
        --plinkFile=${bfile} \\
        --nThreads=${task.cpus} \\
        --outputPrefix=${prefix}_sparseGRM \\
        --numRandomMarkerforSparseKin=${params.grm_n_markers} \\
        --relatednessCutoff=${params.grm_relatedness_cutoff} \\
        --minMAFforGRM=${params.grm_min_maf} \\
        2>&1 | tee ${prefix}_sparseGRM.log
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    def tagname = "${prefix}_sparseGRM_relatednessCutoff_${params.grm_relatedness_cutoff}_${params.grm_n_markers}_randomMarkersUsed"
    """
    touch ${tagname}.sparseGRM.mtx ${tagname}.sparseGRM.mtx.sampleIDs.txt ${prefix}_sparseGRM.log
    """
}

/*
 * CHECK_CASE_COUNTS
 * Counts cases and controls for one population's binary analyses before step 1. The workflow skips
 * analyses with fewer than params.min_cases cases, or with no controls. SAIGE stops with an error
 * if there are no cases or no controls. The checks are in bin/check_case_counts.R.
 *
 * This is one task per population, so a PheWAS does not need a separate job for each phenotype.
 * It does not change step 1's inputs, so changing min_cases does not refit finished models.
 *
 * Input:  [ meta, sparse GRM sample IDs ]   meta: id (<cohort>_<pop>), cohort, population
 *         pheno_file                        phenotype table
 *         analyses                          binary analyses only, from readManifest
 * Output: [ meta, <id>.case_counts.tsv ]    one row per phenotype x stratum, with status run or skip
 */

process CHECK_CASE_COUNTS {
    tag "${meta.id}"
    label 'process_small'
    container "${params.saige_container}"

    input:
        tuple val(meta), path(sparse_grm_samples)
        path pheno_file
        val analyses

    output:
        tuple val(meta), path("${prefix}.case_counts.tsv"), emit: counts

    script:
    prefix   = task.ext.prefix ?: "${meta.id}"
    // readManifest only allows letters, numbers, '_' and '.' in names
    def jobs = analyses.collect { a -> "'${a.phenotype}:${a.stratum}:${a.covariates.join(',')}'" }.join(' ')
    """
    printf '%s\\n' ${jobs} > analyses.txt
    check_case_counts.R ${pheno_file} ${sparse_grm_samples} analyses.txt ${params.min_cases} ${prefix}.case_counts.tsv
    """

    stub:
    prefix   = task.ext.prefix ?: "${meta.id}"
    def rows = analyses.collect { a -> "'${a.phenotype}' '${a.stratum}' run" }.join(' ')
    """
    printf 'phenotype\\tstratum\\tstatus\\n' > ${prefix}.case_counts.tsv
    printf '%s\\t%s\\t%s\\n' ${rows} >> ${prefix}.case_counts.tsv
    """
}

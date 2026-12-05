/*
 * CHECK_ANALYSES
 * Checks one population's analyses before step 1, so that a model SAIGE cannot fit is skipped with a
 * reason instead of stopping the run. The checks are in bin/check_analyses.R:
 *   - binary traits: skip with fewer than params.min_cases cases, or no controls. SAIGE stops with an
 *     error if there are no cases or no controls.
 *   - every trait: skip if fewer than params.vr_min_expected variance-ratio markers are expected in any
 *     MAC category in the model's samples. SAIGE stops if a category has fewer than 30.
 *
 * This is one task per population, so a PheWAS does not need a separate job for each phenotype.
 * It does not change step 1's inputs, so changing min_cases or vr_min_expected does not refit
 * finished models.
 *
 * Input:  [ meta, sparse GRM sample IDs, <cohort>_<pop>.marker_macs.tsv ]   meta: id (<cohort>_<pop>), cohort, population
 *         pheno_file                        phenotype table
 *         analyses                          every analysis, from readManifest
 * Output: [ meta, <id>.analysis_checks.tsv ]   one row per phenotype x stratum, with status run or skip
 */

process CHECK_ANALYSES {
    tag "${meta.id}"
    label 'process_small'
    container "${params.saige_container}"

    input:
        tuple val(meta), path(sparse_grm_samples), path(marker_macs)
        path pheno_file
        val analyses

    output:
        tuple val(meta), path("${prefix}.analysis_checks.tsv"), emit: checks

    script:
    prefix   = task.ext.prefix ?: "${meta.id}"
    // readManifest only allows letters, numbers, '_' and '.' in names
    def jobs = analyses.collect { a -> "'${a.phenotype}:${a.stratum}:${a.trait_type}:${a.covariates.join(',')}'" }.join(' ')
    // The same cutoffs as SELECT_GRM_MARKERS and RUN_NULL_MODEL
    def mac_lower = [params.vr_mac_min_exclude].flatten().join(',')
    def mac_upper = [params.vr_mac_max_include].flatten().join(',')
    """
    printf '%s\\n' ${jobs} > analyses.txt
    check_analyses.R ${pheno_file} ${sparse_grm_samples} ${marker_macs} analyses.txt ${params.min_cases} \\
        '${mac_lower}' '${mac_upper}' ${params.vr_min_expected} ${prefix}.analysis_checks.tsv
    """

    stub:
    prefix   = task.ext.prefix ?: "${meta.id}"
    def rows = analyses.collect { a -> "'${a.phenotype}' '${a.stratum}' run" }.join(' ')
    """
    printf 'phenotype\\tstratum\\tstatus\\n' > ${prefix}.analysis_checks.tsv
    printf '%s\\t%s\\t%s\\n' ${rows} >> ${prefix}.analysis_checks.tsv
    """
}

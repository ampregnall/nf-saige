/*
 * RUN_NULL_MODEL  (SAIGE step 1)
 * Fits one null model per population x phenotype x stratum, using the population's sparse GRM.
 * SAIGE subsets the GRM to the samples in the analysis.
 *
 * Input:  [ meta, sparse GRM, its sample IDs, [bed, bim, fam], phenotype table, analysis ]
 *         meta: id (<cohort>_<pop>_<phenotype>_<stratum>), cohort, population, phenotype, trait_type, stratum
 *         analysis: one map from readManifest (functions/phenotype_manifest.nf)
 * Output: [ meta, <id>.rda, <id>.varianceRatio.txt ]
 *         [ meta, <id>.samples.txt, <id>.n_vr_markers.txt ]   for CHECK_NULL_MODEL (not published):
 *         the IIDs SAIGE used, from the .rda, and how many variance-ratio markers it kept, from its log.
 *         The log is not an output because it includes individual-level data.
 */

process RUN_NULL_MODEL {
    tag "${meta.id}"
    label 'process_null_model'
    container "${params.saige_container}"

    input:
        tuple val(meta), path(sparse_grm), path(sparse_grm_samples), path(plink_files), path(pheno_file), val(analysis)

    output:
        tuple val(meta), path("${prefix}.rda"), path("${prefix}.varianceRatio.txt"), emit: null_model
        tuple val(meta), path("${prefix}.samples.txt"), path("${prefix}.n_vr_markers.txt"), emit: samples

    script:
    prefix    = task.ext.prefix ?: "${meta.id}"
    def bfile = plink_files.find { f -> f.name.endsWith('.bed') }.baseName
    // Accept '10,20.5' or a YAML list [10, 20.5], as in SELECT_GRM_MARKERS
    def mac_lower = [params.vr_mac_min_exclude].flatten().join(',')
    def mac_upper = [params.vr_mac_max_include].flatten().join(',')

    // Flags that depend on the analysis. Those that do not apply are left out.
    def flags = ["--phenoCol=${analysis.phenotype}", "--traitType=${analysis.trait_type}"]
    if (analysis.inv_normalize) {
        flags << "--invNormalize=${analysis.inv_normalize}"
    }
    if (analysis.covariates) {
        flags << "--covarColList=${analysis.covariates.join(',')}"
    }
    if (analysis.cat_covariates) {
        flags << "--qCovarColList=${analysis.cat_covariates.join(',')}"
    }
    if (analysis.stratum == 'female') {
        flags << '--FemaleOnly=TRUE' << '--sexCol=sex'
    }
    if (analysis.stratum == 'male') {
        flags << '--MaleOnly=TRUE' << '--sexCol=sex'
    }
    def analysis_flags = flags.join(' \\\n        ')

    // With PLINK coding (1 = male, 2 = female), SAIGE would select the wrong sex without an error
    def check_sex = analysis.stratum == 'all' ? '' : """
    awk -F'\\t' '
        { sub(/\\r\$/, "") }
        NR == 1 { for (i = 1; i <= NF; i++) if (\$i == "sex") s = i; if (!s) { bad = "no sex column"; exit }; next }
        \$s != "0" && \$s != "1" && \$s != "NA" && \$s != "" { bad = "sex is \\"" \$s "\\" on line " NR; exit }
        END {
            if (bad != "") {
                print "ERROR: ${pheno_file}: " bad ". Sex-stratified analyses need 1 = female, 0 = male or NA, not PLINK coding" > "/dev/stderr"
                exit 1
            }
        }' ${pheno_file}
    """
    """
    # Without pipefail, tee's exit status would hide a SAIGE failure
    set -o pipefail
    ${check_sex}
    step1_fitNULLGLMM.R \\
        --sparseGRMFile=${sparse_grm} \\
        --sparseGRMSampleIDFile=${sparse_grm_samples} \\
        --plinkFile=${bfile} \\
        --useSparseGRMtoFitNULL=TRUE \\
        --phenoFile=${pheno_file} \\
        --sampleIDColinphenoFile=IID \\
        ${analysis_flags} \\
        --isCateVarianceRatio=TRUE \\
        --cateVarRatioMinMACVecExclude=${mac_lower} \\
        --cateVarRatioMaxMACVecInclude=${mac_upper} \\
        --outputPrefix=${prefix} \\
        --IsOverwriteVarianceRatioFile=TRUE \\
        2>&1 | tee step1.log

    Rscript -e 'load("${prefix}.rda"); writeLines(as.character(modglmm\$sampleID), "${prefix}.samples.txt")'
    awk '/^length\\(MACvector_forVarRatio\\):/ { print \$NF }' step1.log > ${prefix}.n_vr_markers.txt
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.rda ${prefix}.varianceRatio.txt ${prefix}.samples.txt ${prefix}.n_vr_markers.txt
    """
}

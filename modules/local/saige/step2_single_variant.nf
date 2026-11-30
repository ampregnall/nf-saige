/*
 * RUN_SINGLE_VARIANT_TEST  (SAIGE step 2, without a group file)
 * Single-variant tests for META-SAIGE: one null model and one chromosome, using only the variants
 * in the group file.
 *
 * META-SAIGE needs a result for every variant. The single-variant results from the set-based tests
 * cannot be used for this: SAIGE combines variants with MAC <= 10 into 'UR' rows there, and repeats
 * variants that are in more than one gene. META-SAIGE would not report either problem.
 * is_output_moreDetails adds the genotype counts that META-SAIGE needs for binary traits.
 *
 * Input:  the same as RUN_SET_BASED_TEST
 * Output: [ meta, <id>.single_variant.txt ]   one row per variant with MAC >= 0.5 in the model's samples
 */

include { genotypeFlags } from '../../../functions/step2_inputs'

process RUN_SINGLE_VARIANT_TEST {
    tag "${meta.id}"
    label 'process_set_test'
    container "${params.saige_container}"

    input:
        tuple val(meta), path(model), path(variance_ratio), path(sparse_grm), path(sparse_grm_samples), path(genotypes), path(group_file)

    output:
        tuple val(meta), path("${prefix}.single_variant.txt"), emit: single

    script:
    prefix        = task.ext.prefix ?: "${meta.id}"
    def mac_lower = [params.vr_mac_min_exclude].flatten().join(',')
    def mac_upper = [params.vr_mac_max_include].flatten().join(',')
    def firth     = meta.trait_type == 'binary' ? '--is_Firth_beta=TRUE --pCutoffforFirth=0.05' : '--is_Firth_beta=FALSE'
    """
    # Every variant in the group file, once each
    awk '\$2 == "var" { sub(/\\r\$/, ""); for (i = 3; i <= NF; i++) if (!seen[\$i]++) print \$i }' ${group_file} > variants.txt

    step2_SPAtests.R \\
        ${genotypeFlags(genotypes, params.step2_allele_order)} \\
        --idstoIncludeFile=variants.txt \\
        --minMAF=0 \\
        --minMAC=0.5 \\
        --GMMATmodelFile=${model} \\
        --varianceRatioFile=${variance_ratio} \\
        --cateVarRatioMinMACVecExclude=${mac_lower} \\
        --cateVarRatioMaxMACVecInclude=${mac_upper} \\
        --sparseGRMFile=${sparse_grm} \\
        --sparseGRMSampleIDFile=${sparse_grm_samples} \\
        --is_output_moreDetails=TRUE \\
        ${firth} \\
        --LOCO=FALSE \\
        --is_fastTest=TRUE \\
        --SAIGEOutputFile=${prefix}.single_variant.txt
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.single_variant.txt
    """
}

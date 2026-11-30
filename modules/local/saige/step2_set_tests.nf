/*
 * RUN_SET_BASED_TEST  (SAIGE step 2)
 * SAIGE-GENE+ set-based tests for one null model and one chromosome.
 *
 * Input:  [ meta, .rda, .varianceRatio.txt, sparse GRM, its sample IDs, genotype files, group file ]
 *         meta: step 1 meta + chromosome, with id <step 1 id>_chr<chr>
 * Output: [ meta, <id>.set_tests.txt ]     Burden, SKAT and SKAT-O for each gene, mask and MAF cutoff
 *         [ meta, <id>.markerList.txt ]    variants in each test
 *         [ meta, <id>.set_singleAssoc.txt ]   SAIGE's single-variant results, unchanged. Variants with
 *             MAC <= 10 are combined into 'UR' rows, and variants in more than one gene are repeated.
 *             Not for META-SAIGE: use RUN_SINGLE_VARIANT_TEST instead.
 */

include { genotypeFlags; settingList } from '../../../functions/step2_inputs'

process RUN_SET_BASED_TEST {
    tag "${meta.id}"
    label 'process_set_test'
    container "${params.saige_container}"

    input:
        tuple val(meta), path(model), path(variance_ratio), path(sparse_grm), path(sparse_grm_samples), path(genotypes), path(group_file)

    output:
        tuple val(meta), path("${prefix}.set_tests.txt"),       emit: set_tests
        tuple val(meta), path("${prefix}.set_singleAssoc.txt"), emit: set_single
        tuple val(meta), path("${prefix}.markerList.txt"),      emit: markers

    script:
    prefix        = task.ext.prefix ?: "${meta.id}"
    // The same cutoffs as step 1
    def mac_lower = [params.vr_mac_min_exclude].flatten().join(',')
    def mac_upper = [params.vr_mac_max_include].flatten().join(',')
    def masks     = settingList(params.step2_annotations).join(',')
    def max_maf   = settingList(params.step2_max_maf).join(',')
    // Firth only applies to binary traits. With SKAT-O, SAIGE uses it for single-variant effects only.
    def firth     = meta.trait_type == 'binary' ? '--is_Firth_beta=TRUE --pCutoffforFirth=0.05' : '--is_Firth_beta=FALSE'
    """
    # Without pipefail, tee's exit status would hide a SAIGE failure
    set -o pipefail

    step2_SPAtests.R \\
        ${genotypeFlags(genotypes, params.step2_allele_order)} \\
        --minMAF=0 \\
        --minMAC=0.5 \\
        --GMMATmodelFile=${model} \\
        --varianceRatioFile=${variance_ratio} \\
        --cateVarRatioMinMACVecExclude=${mac_lower} \\
        --cateVarRatioMaxMACVecInclude=${mac_upper} \\
        --sparseGRMFile=${sparse_grm} \\
        --sparseGRMSampleIDFile=${sparse_grm_samples} \\
        --groupFile=${group_file} \\
        --annotation_in_groupTest="${masks}" \\
        --maxMAF_in_groupTest=${max_maf} \\
        --is_output_markerList_in_groupTest=TRUE \\
        --is_single_in_groupTest=TRUE \\
        --is_output_moreDetails=TRUE \\
        ${firth} \\
        --LOCO=FALSE \\
        --is_fastTest=TRUE \\
        --SAIGEOutputFile=saige.txt \\
        2>&1 | tee step2.log

    # If no variants qualify for any test, SAIGE finishes but does not write all of its files.
    # In that case only, the missing files are published as empty files.
    if [ ! -e saige.txt ] || [ "\$(wc -l < saige.txt)" -le 1 ]; then
        grep -q 'Analysis done!' step2.log
        echo "No variants qualified for any set-based test"
        touch saige.txt saige.txt.markerList.txt saige.txt.singleAssoc.txt
    fi
    mv saige.txt ${prefix}.set_tests.txt
    mv saige.txt.markerList.txt ${prefix}.markerList.txt
    mv saige.txt.singleAssoc.txt ${prefix}.set_singleAssoc.txt
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.set_tests.txt ${prefix}.set_singleAssoc.txt ${prefix}.markerList.txt
    """
}

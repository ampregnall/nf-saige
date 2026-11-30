/*
 * CHECK_STEP2_INPUTS
 * Checks one chromosome's group file against its step 2 genotypes, the annotation labels in the
 * masks and the sample file. Steps 2 and 3 wait for this. The checks are in bin/check_step2_inputs.R.
 *
 * Input:  [ meta, genotype files, group file ]   meta: id (<cohort>_chr<chr>), cohort, chromosome
 *         samples                                sample file (FID, IID, POP)
 *         populations                            comma-separated
 * Output: [ meta, <id>.step2_inputs.tsv ]        counts, plus WARNING lines
 */

include { annotationLabels } from '../../../functions/step2_inputs'

process CHECK_STEP2_INPUTS {
    tag "${meta.id}"
    label 'process_small'
    container "${params.saige_container}"

    input:
        tuple val(meta), path(genotypes), path(group_file)
        path samples
        val populations

    output:
        tuple val(meta), path("${prefix}.step2_inputs.tsv"), emit: summary

    script:
    prefix           = task.ext.prefix ?: "${meta.id}"
    def variants     = genotypes.find { f -> f.name.endsWith('.bim') || f.name.endsWith('.bgi') }
    def geno_samples = genotypes.find { f -> f.name.endsWith('.fam') || f.name.endsWith('.sample') }
    def labels       = annotationLabels(params.step2_annotations).join(',')
    """
    check_step2_inputs.R ${group_file} ${variants} ${geno_samples} ${samples} \\
        "${populations}" "${labels}" ${params.step2_allele_order} ${prefix}.step2_inputs.tsv
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.step2_inputs.tsv
    """
}

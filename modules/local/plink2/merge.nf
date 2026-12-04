/*
 * MERGE_GRM_MARKERS
 * Merges one population's per-chromosome marker sets (EXTRACT_MARKERS) into a single
 * PLINK fileset: the input to SAIGE step 0 (createSparseGRM.R) and step 1.
 *
 * All chromosomes share the same samples and no variants overlap, so plink2 simply
 * concatenates them. --pmerge-list writes .pgen/.pvar/.psam; --make-bed converts.
 * A whole-genome input gives a single fileset, which is only renamed (rewritten by plink2).
 *
 * Input:  [ meta, [<cohort>_<pop>_chr*_grm_markers.bed, .bim, .fam ...] ]   meta: id, cohort, population
 * Output: [ meta, [<id>_grm_markers.bed, .bim, .fam] ]   (published: reused by every phenotype)
 */

process MERGE_GRM_MARKERS {
    tag "${meta.id}"
    label 'process_plink'
    container "${params.plink2_container}"

    input:
        tuple val(meta), path(plink_files)

    output:
        tuple val(meta), path("${prefix}_grm_markers.{bed,bim,fam}"), emit: grm_markers
        path "${prefix}_grm_markers.log",                              emit: log

    script:
    prefix     = task.ext.prefix ?: "${meta.id}"
    def memory = task.memory ? "--memory ${(task.memory.toMega() * 0.9) as long}" : ''
    """
    # One prefix per chromosome, in natural order (chr2 before chr10)
    ls *.bed | sed 's/\\.bed\$//' | sort -V > merge_list.txt

    if [ "\$(wc -l < merge_list.txt)" -eq 1 ]; then
        input="--bfile \$(cat merge_list.txt)"
    else
        input="--pmerge-list merge_list.txt bfile"
    fi

    plink2 \$input \\
        --threads ${task.cpus} \\
        ${memory} \\
        --make-bed \\
        --out ${prefix}_grm_markers
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_grm_markers.bed ${prefix}_grm_markers.bim ${prefix}_grm_markers.fam ${prefix}_grm_markers.log
    """
}

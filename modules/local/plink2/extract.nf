/*
 * EXTRACT_MARKERS
 * Extracts one population's selected markers (LD-pruned SNPs + variance-ratio markers,
 * from SELECT_GRM_MARKERS) from one chromosome's hard-called PLINK fileset.
 *
 * Input:  [ meta, [bed, bim, fam], <cohort>_<pop>.extract.txt ]   meta: id, cohort, population, chromosome
 * Output: [ meta, [<id>_grm_markers.bed, .bim, .fam] ]
 */

process EXTRACT_MARKERS {
    tag "${meta.id}"
    label 'process_plink'
    container "${params.plink2_container}"

    input:
        tuple val(meta), path(plink_files), path(markers)

    output:
        tuple val(meta), path("${prefix}_grm_markers.{bed,bim,fam}"), emit: grm_markers
        path "${prefix}_grm_markers.log",                              emit: log

    script:
    prefix     = task.ext.prefix ?: "${meta.id}"
    def bfile  = plink_files.find { f -> f.name.endsWith('.bed') }.baseName
    def memory = task.memory ? "--memory ${(task.memory.toMega() * 0.9) as long}" : ''
    """
    plink2 --bfile ${bfile} \\
        --threads ${task.cpus} \\
        ${memory} \\
        --extract "${markers}" \\
        --make-bed \\
        --out "${prefix}_grm_markers"
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_grm_markers.bed ${prefix}_grm_markers.bim ${prefix}_grm_markers.fam ${prefix}_grm_markers.log
    """
}

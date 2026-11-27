process EXTRACT_MARKERS {
    tag "${meta.id}"
    label 'process_plink'
    container "${params.plink2_container}"

    input:
        tuple val(meta), path(plink_files), path(markers)
    
    output:
        tuple val(meta), path("${prefix}_grm_markers.{bed,bim,fam}"), emit: grm_markers
    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def bfile = plink_files.find { f -> f.name.endsWith('.bed') }.baseName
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
    """
    touch ${prefix}_grm_markers.bed ${prefix}_grm_markers.bim ${prefix}_grm_markers.fam
    """
}
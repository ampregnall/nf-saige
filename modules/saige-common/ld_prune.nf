/*
 * LD_PRUNE
 * For one population x chromosome: allele counts (for the MAC bins used by the
 * variance-ratio markers) and the list of LD-pruned common SNPs (for the GRM).
 * Writes ID lists only; extraction happens after the lists are pooled per population.
 *
 * Input:  [ meta, [bed, bim, fam] ]   output of HARDCALL_GENOTYPES
 * Output: [ meta, <id>.prune.in, <id>.acount ]
 */

process LD_PRUNE {
    tag "${meta.id}"
    label 'process_plink'
    container "quay.io/biocontainers/plink2:2.0.0a7.post13--hea6131b_0"

    input:
        tuple val(meta), path(plink_files)

    output:
        tuple val(meta), path("${prefix}.prune.in"), path("${prefix}.acount"), emit: markers
        path "${prefix}*.log",                                                 emit: log

    script:
    prefix    = task.ext.prefix ?: "${meta.id}"
    def bfile = plink_files.find { f -> f.name.endsWith('.bed') }.baseName
    def memory = task.memory ? "--memory ${(task.memory.toMega() * 0.9) as long}" : ''
    """
    plink2 --bfile ${bfile} \\
        --threads ${task.cpus} \\
        ${memory} \\
        --freq counts \\
        --nonfounders \\
        --out ${prefix}

    plink2 --bfile ${bfile} \\
        --threads ${task.cpus} \\
        ${memory} \\
        --maf ${params.prune_maf} \\
        --indep-pairwise 50 5 ${params.prune_r2} \\
        --out ${prefix}_prune

    mv ${prefix}_prune.prune.in ${prefix}.prune.in
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.prune.in ${prefix}.acount ${prefix}.log
    """
}

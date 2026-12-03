/*
 * LD_PRUNE
 * For one population x chromosome: allele counts (for the MAC bins used by the
 * variance-ratio markers) and the list of LD-pruned common SNPs (for the GRM).
 * Writes ID lists only; extraction happens after the lists are pooled per population.
 *
 * Input:  [ meta, [pgen, pvar, psam] ]   output of HARDCALL_GENOTYPES
 * Output: [ meta, <id>.prune.in, <id>.acount ]
 */

process LD_PRUNE {
    tag "${meta.id}"
    label 'process_plink'
    container "${params.plink2_container}"

    input:
        tuple val(meta), path(pgen_files)

    output:
        tuple val(meta), path("${prefix}.prune.in"), path("${prefix}.acount"), emit: markers
        path "${prefix}*.log",                                                 emit: log

    script:
    prefix    = task.ext.prefix ?: "${meta.id}"
    def pfile = pgen_files.find { f -> f.name.endsWith('.pgen') }.baseName
    def memory = task.memory ? "--memory ${(task.memory.toMega() * 0.9) as long}" : ''
    """
    plink2 --pfile ${pfile} \\
        --threads ${task.cpus} \\
        ${memory} \\
        --freq counts \\
        --nonfounders \\
        --out ${prefix}

    plink2 --pfile ${pfile} \\
        --threads ${task.cpus} \\
        ${memory} \\
        --maf ${params.prune_maf} \\
        --indep-pairwise 50 5 ${params.prune_r2} \\
        --nonfounders \\
        --out ${prefix}_prune

    mv ${prefix}_prune.prune.in ${prefix}.prune.in
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.prune.in ${prefix}.acount ${prefix}.log
    """
}

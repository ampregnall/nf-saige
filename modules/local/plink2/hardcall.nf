/*
 * HARDCALL_GENOTYPES
 * Subsets one chromosome's PLINK fileset to one population and applies variant QC.
 *
 * Input:  [ meta, [bed, bim, fam] ]   meta: id, cohort, population, chromosome
 *         pheno                       table with FID, IID and POP columns (shared by all tasks)
 * Output: [ meta, [<id>.bed, <id>.bim, <id>.fam] ]
 */

process HARDCALL_GENOTYPES {
    tag "${meta.id}"
    label 'process_plink'
    container "${params.plink2_container}"

    input:
        tuple val(meta), path(plink_files)
        path pheno

    output:
        tuple val(meta), path("${prefix}.{bed,bim,fam}"), emit: plink
        path "${prefix}.log",                             emit: log

    script:
    prefix    = task.ext.prefix ?: "${meta.id}"
    def bfile = plink_files.find { f -> f.name.endsWith('.bed') }.baseName
    // Give plink2 ~90% of the task memory; it needs some headroom beyond its main workspace
    def memory = task.memory ? "--memory ${(task.memory.toMega() * 0.9) as long}" : ''
    """
    awk -F'\\t' 'NR == 1 { for (i=1; i<=NF; i++) col[\$i]=i; next } \$col["POP"] == "${meta.population}" { print \$col["FID"] "\\t" \$col["IID"] }' ${pheno} > ${meta.population}.keep.txt

    plink2 --bfile ${bfile} \\
        --threads ${task.cpus} \\
        ${memory} \\
        --keep ${meta.population}.keep.txt \\
        --autosome \\
        --snps-only just-acgt \\
        --max-alleles 2 \\
        --set-all-var-ids '@:#:\$r:\$a' \\
        --new-id-max-allele-len 1000 truncate \\
        --rm-dup exclude-all \\
        --geno ${params.qc_geno} \\
        --hwe ${params.qc_hwe} \\
        --nonfounders \\
        --make-bed \\
        --out ${prefix}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.bed ${prefix}.bim ${prefix}.fam ${prefix}.log
    """
}

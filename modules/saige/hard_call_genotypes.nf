process HARDCALL_GENOTYPES {
    tag "${population}"
    label 'process_plink'
    container "quay.io/biocontainers/plink2:2.0.0a7.post13--hea6131b_0"

    input:
        tuple path(infile), val(population), val(prefix), path(plink_files)

    output:
        tuple val(population), val("${population}_hc_genotypes"), path("${population}_hc_genotypes.{bed,bim,fam}"), emit: plink

    script:
    // Give plink2 ~90% of the task memory; it needs some headroom beyond its main workspace
    def mem_mb = task.memory ? "--memory ${(task.memory.toMega() * 0.9) as long}" : ''
    """
    awk -F'\\t' 'NR == 1 { for (i=1; i<=NF; i++) col[\$i]=i; next } \$col["POP"] == "${population}" { print \$col["FID"] "\\t" \$col["IID"] }' ${infile} > ${population}.txt

    plink2 --bfile ${prefix} \\
        --threads ${task.cpus} \\
        ${mem_mb} \\
        --keep ${population}.txt \\
        --set-all-var-ids '@:#:\$r:\$a' \\
        --autosome \\
        --snps-only \\
        --geno ${params.qc_geno} \\
        --hwe ${params.qc_hwe} \\
        --make-bed \\
        --out ${population}_hc_genotypes
    """

    stub:
    """
    touch ${population}_hc_genotypes.bed ${population}_hc_genotypes.bim ${population}_hc_genotypes.fam
    """
}
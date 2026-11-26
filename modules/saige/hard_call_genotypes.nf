process HARDCALL_GENOTYPES {
    tag "${population}"
    container "quay.io/biocontainers/plink2:2.0.0a7.post13--hea6131b_0"

    input:
        tuple path(infile), val(population), val(prefix), path(plink_files)
    
    output:
        tuple val(population), val("${population}_hc_genotypes"), path("${population}_hc_genotypes.{bed,bim,fam}"), emit: plink
    
    script:
    """
    awk -F'\t' 'NR == 1 { for (i=1; i<=NF; i++) col[\$i]=i; next } \$col["POP"] == "${population}" { print \$col["FID"] "\t" \$col["IID"] }' ${infile} > ${population}.txt

    plink2 --bfile ${prefix} \
        --keep ${population}.txt \
        --set-all-var-ids '@:#:\$r:\$a' \
        --autosome \
        --snps-only \
        --geno ${params.qc_geno} \
        --hwe ${params.qc_hwe} \
        --make-bed \
        --out ${population}_hc_genotypes
    """
}
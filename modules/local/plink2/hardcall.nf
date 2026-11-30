/*
 * HARDCALL_GENOTYPES
 * Subsets one chromosome's PLINK fileset to one population and applies variant QC.
 *
 * Input:  [ meta, [bed, bim, fam] ]   meta: id, cohort, population, chromosome
 *         samples                     tab-delimited, with FID, IID and POP columns (shared by all tasks)
 * Output: [ meta, [<id>.bed, <id>.bim, <id>.fam] ]
 */

process HARDCALL_GENOTYPES {
    tag "${meta.id}"
    label 'process_plink'
    container "${params.plink2_container}"

    input:
        tuple val(meta), path(plink_files)
        path samples

    output:
        tuple val(meta), path("${prefix}.{bed,bim,fam}"), emit: plink
        path "${prefix}.log",                             emit: log

    script:
    prefix    = task.ext.prefix ?: "${meta.id}"
    def bfile = plink_files.find { f -> f.name.endsWith('.bed') }.baseName
    // Give plink2 ~90% of the task memory; it needs some headroom beyond its main workspace
    def memory = task.memory ? "--memory ${(task.memory.toMega() * 0.9) as long}" : ''
    """
    # Windows line endings are removed. Stop if a column is missing or no samples match, because
    # plink2's own error for an empty keep list does not show the cause.
    awk -F'\\t' -v pop="${meta.population}" '
        { sub(/\\r\$/, "") }
        NR == 1 {
            for (i = 1; i <= NF; i++) col[\$i] = i
            n_req = split("FID IID POP", req, " ")
            for (i = 1; i <= n_req; i++) if (!(req[i] in col)) missing = missing " " req[i]
            if (missing != "") exit
            next
        }
        \$col["POP"] == pop { print \$col["FID"] "\\t" \$col["IID"]; n++ }
        END {
            if (missing != "") {
                print "ERROR: ${samples}: missing column(s):" missing ". The file must be tab-delimited with a header" > "/dev/stderr"
                exit 1
            }
            if (!n) {
                print "ERROR: ${samples}: no samples with POP = " pop ". Check --populations" > "/dev/stderr"
                exit 1
            }
        }' ${samples} > ${meta.population}.keep.txt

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

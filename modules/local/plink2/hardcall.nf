/*
 * HARDCALL_GENOTYPES
 * Subsets one chromosome's genotypes to one population and applies variant QC. A whole-genome
 * fileset (meta.chromosome 'genome', e.g. a microarray file) is restricted to params.chromosomes.
 * Reads PLINK 1 (.bed/.bim/.fam) or PLINK 2 (.pgen/.pvar or .pvar.zst/.psam), and always writes
 * PLINK 2, which stays small for sequencing data. EXTRACT_MARKERS writes PLINK 1 again for SAIGE.
 *
 * Input:  [ meta, [bed, bim, fam] or [pgen, pvar, psam] ]   meta: id, cohort, population, chromosome
 *         samples                     tab-delimited, with FID, IID and POP columns (shared by all tasks)
 * Output: [ meta, [<id>.pgen, <id>.pvar, <id>.psam] ]
 */

process HARDCALL_GENOTYPES {
    tag "${meta.id}"
    label 'process_plink'
    container "${params.plink2_container}"

    input:
        tuple val(meta), path(genotype_files)
        path samples

    output:
        tuple val(meta), path("${prefix}.{pgen,pvar,psam}"), emit: pgen
        path "${prefix}.log",                                emit: log

    script:
    prefix    = task.ext.prefix ?: "${meta.id}"
    def bed   = genotype_files.find { f -> f.name.endsWith('.bed') }
    def pgen  = genotype_files.find { f -> f.name.endsWith('.pgen') }
    def psam  = genotype_files.find { f -> f.name.endsWith('.psam') }
    // plink2 reads a zstd-compressed .pvar.zst only with the vzs modifier
    def vzs   = genotype_files.any { f -> f.name.endsWith('.pvar.zst') } ? ' vzs' : ''
    def input = bed ? "--bfile ${bed.baseName}" : "--pfile ${pgen.baseName}${vzs}"
    // A .psam with no FID column (as in All of Us) identifies samples by IID alone. plink2 then
    // matches nobody in a FID + IID keep list, so the keep list must use IID alone too.
    def iid_only = psam ? "if head -n 1 ${psam} | grep -qE '^#?IID([[:space:]]|\$)'; then id_cols=IID; fi" : ''
    // Whole-genome input: keep the chromosomes in params.chromosomes ('1-22', '21,22' or a list).
    // plink2 refuses --chr with --autosome; main.nf checks that these are all autosomes.
    def chr_filter = meta.chromosome == 'genome' ? "--chr ${[params.chromosomes].flatten().join(',')}" : '--autosome'
    // Give plink2 ~90% of the task memory; it needs some headroom beyond its main workspace
    def memory = task.memory ? "--memory ${(task.memory.toMega() * 0.9) as long}" : ''
    """
    id_cols="FID IID"
    ${iid_only}

    # Windows line endings are removed. Stop if a column is missing or no samples match, because
    # plink2's own error for an empty keep list does not show the cause.
    awk -F'\\t' -v pop="${meta.population}" -v id_cols="\$id_cols" '
        { sub(/\\r\$/, "") }
        NR == 1 {
            for (i = 1; i <= NF; i++) col[\$i] = i
            n_req = split("FID IID POP", req, " ")
            for (i = 1; i <= n_req; i++) if (!(req[i] in col)) missing = missing " " req[i]
            if (missing != "") exit
            next
        }
        \$col["POP"] == pop {
            print (id_cols == "IID" ? \$col["IID"] : \$col["FID"] "\\t" \$col["IID"]); n++
        }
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

    plink2 ${input} \\
        --threads ${task.cpus} \\
        ${memory} \\
        --keep ${meta.population}.keep.txt \\
        ${chr_filter} \\
        --snps-only just-acgt \\
        --max-alleles 2 \\
        --set-all-var-ids '@:#:\$r:\$a' \\
        --new-id-max-allele-len 1000 truncate \\
        --rm-dup exclude-all \\
        --geno ${params.qc_geno} \\
        --hwe ${params.qc_hwe} \\
        --nonfounders \\
        --make-pgen \\
        --out ${prefix}
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.pgen ${prefix}.pvar ${prefix}.psam ${prefix}.log
    """
}

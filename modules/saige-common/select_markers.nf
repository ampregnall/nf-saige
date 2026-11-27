/*
 * SELECT_GRM_MARKERS
 * For one population, pools the per-chromosome outputs of LD_PRUNE and builds the
 * list of variants for the step 0 / step 1 marker set:
 *   - every LD-pruned common SNP (GRM markers), plus
 *   - up to params.vr_n_markers random non-pruned variants per SAIGE MAC category
 *     (variance-ratio markers; createSparseGRM.R ignores them via --minMAFforGRM).
 *
 * Input:  [ meta, [<id>.prune.in ...], [<id>.acount ...] ]   meta: id, population
 * Output: [ meta, <id>.extract.txt ]    variant IDs to extract from each chromosome
 *         [ meta, <id>.summary.tsv ]    counts, plus WARNING lines if anything looks off
 */

process SELECT_GRM_MARKERS {
    tag "${meta.id}"
    label 'process_small'
    container "${params.plink2_container}"
    publishDir path: { "${params.outdir}/${params.cohort}/grm_markers" }, mode: 'copy', pattern: '*.summary.tsv'

    input:
        tuple val(meta), path(prune_ins), path(acounts)

    output:
        tuple val(meta), path("${prefix}.extract.txt"), emit: markers
        tuple val(meta), path("${prefix}.summary.tsv"), emit: summary

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    // Accept '10,20.5' or a YAML list [10, 20.5]
    def mac_lower = [params.vr_mac_min_exclude].flatten().join(',')
    def mac_upper = [params.vr_mac_max_include].flatten().join(',')
    def n_cat     = mac_lower.tokenize(',').size()
    def n_vr      = params.vr_n_markers
    """
    # Pool the per-chromosome lists (one header kept from the .acount files)
    cat ${prune_ins} > pruned.txt
    awk 'FNR == 1 && NR != 1 { next } { print }' ${acounts} > pooled.acount

    # Assign every non-pruned variant to a SAIGE MAC category:
    #   category k: MAC > lower[k] and MAC <= upper[k] (the last category has no upper bound)
    # Columns are found by name; plink2 versions differ in .acount layout.
    for k in \$(seq 1 ${n_cat}); do : > mac_cat\${k}.txt; done
    awk -v lower="${mac_lower}" -v upper="${mac_upper}" '
        BEGIN    { n_lo = split(lower, lo, ","); n_up = split(upper, up, ",") }
        FNR == NR { pruned[\$1] = 1; next }
        FNR == 1 {
            for (i = 1; i <= NF; i++) { if (\$i == "ID") id = i; if (\$i == "ALT_CTS") ac = i; if (\$i == "OBS_CT") ob = i }
            next
        }
        (\$id in pruned) { next }
        {
            mac = \$ac; if (\$ob - \$ac < mac) mac = \$ob - \$ac
            for (k = 1; k <= n_lo; k++) {
                if (mac > lo[k] && (k > n_up || mac <= up[k])) { print \$id > ("mac_cat" k ".txt"); break }
            }
        }' pruned.txt pooled.acount

    # Up to ${n_vr} random markers per category. --random-source makes the choice reproducible
    # (needs GNU shuf; BusyBox-based images lack it). An empty category is fine; any other error fails.
    for k in \$(seq 1 ${n_cat}); do
        shuf -n ${n_vr} --random-source=<(yes) mac_cat\${k}.txt > mac_cat\${k}.selected.txt
    done

    cat pruned.txt mac_cat*.selected.txt | sort -u > ${prefix}.extract.txt

    # Summary, with WARNING lines that the workflow reports via log.warn
    n_pruned=\$(wc -l < pruned.txt)
    {
        printf 'population\\t%s\\n' "${meta.population}"
        printf 'n_pruned_common\\t%s\\n' "\$n_pruned"
        for k in \$(seq 1 ${n_cat}); do
            n_avail=\$(wc -l < mac_cat\${k}.txt)
            n_sel=\$(wc -l < mac_cat\${k}.selected.txt)
            printf 'mac_cat%s_available\\t%s\\n' "\$k" "\$n_avail"
            printf 'mac_cat%s_selected\\t%s\\n' "\$k" "\$n_sel"
            if [ "\$n_sel" -lt ${n_vr} ]; then
                printf 'WARNING\\tMAC category %s: %s of %s variance-ratio markers selected (%s available)\\n' "\$k" "\$n_sel" "${n_vr}" "\$n_avail"
            fi
        done
        printf 'n_extract\\t%s\\n' "\$(wc -l < ${prefix}.extract.txt)"
        if [ "\$n_pruned" -lt ${params.prune_min_snps} ]; then
            printf 'WARNING\\t%s pruned common SNPs (< %s); consider a higher --prune_r2\\n' "\$n_pruned" "${params.prune_min_snps}"
        fi
    } > ${prefix}.summary.tsv
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.extract.txt
    printf 'population\\t%s\\n' "${meta.population}" > ${prefix}.summary.tsv
    """
}

/*
 * SELECT_GRM_MARKERS
 * For one population, pools the per-chromosome outputs of LD_PRUNE and builds the
 * list of variants for the step 0 / step 1 marker set:
 *   - every LD-pruned common SNP (GRM markers), plus
 *   - variance-ratio markers (createSparseGRM.R ignores them via --minMAFforGRM):
 *       * up to params.vr_n_markers random non-pruned variants in each MAC tier. Tier j covers
 *         MAC > base * 2^(j-1) and MAC <= base * 2^j, where base is the lowest MAC cutoff, up to
 *         the highest upper cutoff / params.vr_min_fraction.
 *       * up to params.vr_n_markers random non-pruned variants above the last lower cutoff,
 *         for SAIGE's open-ended last category.
 *
 * Why tiers: MAC is counted here in the whole population, but SAIGE counts it again in the samples of
 * each model (non-missing phenotype and covariates, one sex). In a model with a fraction f of the
 * population, a variant's MAC is about f times its population MAC. Equal numbers of markers per
 * doubling of MAC keep every SAIGE category filled for any f down to vr_min_fraction.
 * CHECK_ANALYSES then estimates the counts for each model before step 1.
 *
 * Input:  [ meta, [<id>.prune.in ...], [<id>.acount ...] ]   meta: id, cohort, population
 * Output: [ meta, <id>.extract.txt ]       variant IDs to extract from each chromosome
 *         [ meta, <id>.marker_macs.tsv ]   ID and population MAC of every extracted variant
 *                                          (for CHECK_ANALYSES; not published)
 *         [ meta, <id>.summary.tsv ]       counts, plus WARNING lines if anything looks off
 */

process SELECT_GRM_MARKERS {
    tag "${meta.id}"
    label 'process_small'
    container "${params.plink2_container}"

    input:
        tuple val(meta), path(prune_ins), path(acounts)

    output:
        tuple val(meta), path("${prefix}.extract.txt"),     emit: markers
        tuple val(meta), path("${prefix}.marker_macs.tsv"), emit: marker_macs
        tuple val(meta), path("${prefix}.summary.tsv"),     emit: summary

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    // Accept '10,20.5' or a YAML list [10, 20.5]
    def mac_lower = [params.vr_mac_min_exclude].flatten().join(',')
    def mac_upper = [params.vr_mac_max_include].flatten().join(',')
    def n_vr      = params.vr_n_markers
    """
    # Pool the per-chromosome lists (one header kept from the .acount files)
    cat ${prune_ins} > pruned.txt
    awk 'FNR == 1 && NR != 1 { next } { print }' ${acounts} > pooled.acount

    # Tier layout, from the SAIGE cutoffs: base, the tier limit and the number of tiers.
    #   base:   lowest lower cutoff (0.5 if it is 0 or less)
    #   limit:  highest upper cutoff / vr_min_fraction (no tiers if every category is open-ended)
    #   top:    the last lower cutoff, if the last category is open-ended (SAIGE's usual layout)
    read -r base limit n_tier top <<< "\$(awk -v lower="${mac_lower}" -v upper="${mac_upper}" -v frac="${params.vr_min_fraction}" 'BEGIN {
        n_lo = split(lower, lo, ","); n_up = split(upper, up, ",")
        base = lo[1] > 0 ? lo[1] : 0.5
        limit = n_up > 0 ? up[n_up] / frac : base
        # A tier needs a whole MAC above its lower bound, so none starts at or above int(limit)
        n = 0; for (b = base; b < int(limit); b *= 2) n++
        print base, limit, n, (n_lo > n_up ? lo[n_lo] : "none")
    }')"

    for j in \$(seq 1 \$n_tier); do : > vr_tier\${j}.txt; done
    : > vr_top.txt

    # Population MAC of every variant, and the pools of non-pruned variants.
    # Columns are found by name; plink2 versions differ in .acount layout.
    awk -v base="\$base" -v limit="\$limit" -v top="\$top" '
        FNR == NR { pruned[\$1] = 1; next }
        FNR == 1 {
            for (i = 1; i <= NF; i++) { if (\$i == "ID") id = i; if (\$i == "ALT_CTS") ac = i; if (\$i == "OBS_CT") ob = i }
            next
        }
        {
            mac = \$ac; if (\$ob - \$ac < mac) mac = \$ob - \$ac
            print \$id "\\t" mac > "population_macs.tsv"
            if (\$id in pruned) next
            # Tier j: MAC > base * 2^(j-1) and MAC <= base * 2^j (the last tier stops at limit).
            # Doubling in a loop avoids rounding errors at the tier boundaries.
            if (mac > base && mac <= limit) {
                j = 1; b = base * 2
                while (mac > b) { b *= 2; j++ }
                print \$id > ("vr_tier" j ".txt")
            }
            if (top != "none" && mac > top + 0) print \$id > "vr_top.txt"
        }' pruned.txt pooled.acount

    # Up to ${n_vr} random markers per pool. --random-source makes the choice reproducible
    # (needs GNU shuf; BusyBox-based images lack it). An empty pool is fine; any other error fails.
    for pool in \$(seq 1 \$n_tier | sed 's/^/vr_tier/') vr_top; do
        shuf -n ${n_vr} --random-source=<(yes) \${pool}.txt > \${pool}.selected.txt
    done

    cat pruned.txt vr_tier*.selected.txt vr_top.selected.txt | sort -u > ${prefix}.extract.txt

    # Population MAC of the extracted variants, for CHECK_ANALYSES
    awk 'FNR == NR { keep[\$1] = 1; next } (\$1 in keep)' ${prefix}.extract.txt population_macs.tsv \\
        > ${prefix}.marker_macs.tsv

    # Summary, with WARNING lines that the workflow reports via log.warn
    n_pruned=\$(wc -l < pruned.txt)
    {
        printf 'population\\t%s\\n' "${meta.population}"
        printf 'n_pruned_common\\t%s\\n' "\$n_pruned"
        printf 'vr_min_fraction\\t%s\\n' "${params.vr_min_fraction}"
        lo_j="\$base"
        for j in \$(seq 1 \$n_tier); do
            hi_j=\$(awk -v b="\$base" -v j="\$j" -v l="\$limit" 'BEGIN { h = b * 2 ^ j; print (h < l ? h : l) }')
            n_avail=\$(wc -l < vr_tier\${j}.txt)
            n_sel=\$(wc -l < vr_tier\${j}.selected.txt)
            printf 'vr_tier%s_mac\\t%s-%s\\n' "\$j" "\$lo_j" "\$hi_j"
            printf 'vr_tier%s_available\\t%s\\n' "\$j" "\$n_avail"
            printf 'vr_tier%s_selected\\t%s\\n' "\$j" "\$n_sel"
            if [ "\$n_sel" -lt ${n_vr} ]; then
                printf 'WARNING\\tMAC tier %s (%s < MAC <= %s): %s of %s variance-ratio markers selected (%s available)\\n' \\
                    "\$j" "\$lo_j" "\$hi_j" "\$n_sel" "${n_vr}" "\$n_avail"
            fi
            lo_j="\$hi_j"
        done
        if [ "\$top" != "none" ]; then
            n_avail=\$(wc -l < vr_top.txt)
            n_sel=\$(wc -l < vr_top.selected.txt)
            printf 'vr_top_mac\\t>%s\\n' "\$top"
            printf 'vr_top_available\\t%s\\n' "\$n_avail"
            printf 'vr_top_selected\\t%s\\n' "\$n_sel"
            if [ "\$n_sel" -lt ${n_vr} ]; then
                printf 'WARNING\\tMAC > %s: %s of %s variance-ratio markers selected (%s available)\\n' "\$top" "\$n_sel" "${n_vr}" "\$n_avail"
            fi
        fi
        printf 'n_extract\\t%s\\n' "\$(wc -l < ${prefix}.extract.txt)"
        if [ "\$n_pruned" -lt ${params.prune_min_snps} ]; then
            printf 'WARNING\\t%s pruned common SNPs (< %s); consider a higher --prune_r2\\n' "\$n_pruned" "${params.prune_min_snps}"
        fi
    } > ${prefix}.summary.tsv
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.extract.txt ${prefix}.marker_macs.tsv
    printf 'population\\t%s\\n' "${meta.population}" > ${prefix}.summary.tsv
    """
}

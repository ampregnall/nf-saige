/*
 * CHECK_NULL_MODEL
 * Summarises the samples SAIGE used for one null model:
 *   - their sex in the .fam file, to catch phenotype tables with the sex codes swapped
 *   - the variance-ratio markers available in each MAC category. Markers are selected using the
 *     whole population, but allele counts are lower in a smaller sample, such as one sex.
 *     SAIGE advises at least 200 per category, and step 1 fails below 30.
 * This runs after step 1, so it uses SAIGE's own sample list instead of repeating its filters.
 *
 * SAIGE keeps every marker from the lowest to the highest cutoff, but only some of those above it.
 * The open-ended last category is therefore SAIGE's total minus the markers in that range, not
 * every marker with a high enough MAC. This matched SAIGE 1.3.6's own counts on the test data, which
 * has no missing genotypes. plink2 counts called genotypes only, so missing genotypes can change
 * the counts slightly.
 *
 * Input:  [ meta, <id>.samples.txt, <id>.n_vr_markers.txt, [bed, bim, fam] ]
 *         from RUN_NULL_MODEL and MERGE_GRM_MARKERS
 * Output: [ meta, <id>.summary.tsv ]   counts, plus WARNING lines that the workflow reports
 */

process CHECK_NULL_MODEL {
    tag "${meta.id}"
    label 'process_plink'
    container "${params.plink2_container}"

    input:
        tuple val(meta), path(samples), path(n_vr_markers), path(plink_files)

    output:
        tuple val(meta), path("${prefix}.summary.tsv"), emit: summary

    script:
    prefix     = task.ext.prefix ?: "${meta.id}"
    def bfile  = plink_files.find { f -> f.name.endsWith('.bed') }.baseName
    def memory = task.memory ? "--memory ${(task.memory.toMega() * 0.9) as long}" : ''
    // The same cutoffs as RUN_NULL_MODEL
    def mac_lower = [params.vr_mac_min_exclude].flatten().join(',')
    def mac_upper = [params.vr_mac_max_include].flatten().join(',')
    """
    # SAIGE matches samples by IID only, but plink2 also needs the FID, so take it from the .fam
    awk 'FNR == NR { used[\$1] = 1; next } (\$2 in used) { print \$1 "\\t" \$2 }' ${samples} ${bfile}.fam > keep.txt
    if [ "\$(wc -l < keep.txt)" -ne "\$(wc -l < ${samples})" ]; then
        echo "ERROR: ${samples} and ${bfile}.fam do not match one to one by IID" >&2
        exit 1
    fi

    plink2 --bfile ${bfile} \\
        --threads ${task.cpus} \\
        ${memory} \\
        --keep keep.txt \\
        --freq counts \\
        --nonfounders \\
        --out counts

    {
        printf 'population\\t%s\\nphenotype\\t%s\\ntrait_type\\t%s\\nstratum\\t%s\\n' \\
            "${meta.population}" "${meta.phenotype}" "${meta.trait_type}" "${meta.stratum}"

        awk -v stratum="${meta.stratum}" '
            BEGIN { OFS = "\\t" }
            FNR == NR { used[\$1] = 1; next }
            (\$2 in used) { n++; if (\$5 == 1) male++; else if (\$5 == 2) female++; else unknown++ }
            END {
                print "n_samples", n + 0
                print "fam_female", female + 0
                print "fam_male", male + 0
                print "fam_unknown", unknown + 0
                other = (stratum == "female") ? male : (stratum == "male") ? female : 0
                if (other > 0) print "WARNING", other " of " n " samples in the " stratum " analysis have the other sex in the .fam file. Check that sex is coded 1 = female, 0 = male"
            }' ${samples} ${bfile}.fam

        # Category k: MAC > lower[k] and MAC <= upper[k] (the last category has no upper bound)
        awk -v lower="${mac_lower}" -v upper="${mac_upper}" -v total="\$(cat ${n_vr_markers})" '
            BEGIN { OFS = "\\t"; n_lo = split(lower, lo, ","); n_up = split(upper, up, ",") }
            FNR == 1 {
                for (i = 1; i <= NF; i++) { if (\$i == "ALT_CTS") ac = i; if (\$i == "OBS_CT") ob = i }
                next
            }
            {
                mac = \$ac; if (\$ob - \$ac < mac) mac = \$ob - \$ac
                if (mac >= lo[1] && mac <= up[n_up]) in_range++
                for (k = 1; k <= n_lo; k++) if (mac > lo[k] && (k > n_up || mac <= up[k])) { n[k]++; break }
            }
            END {
                if (total !~ /^[0-9]+\$/) {
                    print "WARNING", "SAIGE marker total not found in its log, so variance-ratio markers were not counted"
                    exit
                }
                if (n_lo > n_up) n[n_lo] = total - in_range
                for (k = 1; k <= n_lo; k++) {
                    print "mac_cat" k "_markers", n[k] + 0
                    if (n[k] < 200) print "WARNING", "MAC category " k ": " n[k] + 0 " variance-ratio markers in this analysis sample (SAIGE advises at least 200)"
                }
            }' counts.acount
    } > ${prefix}.summary.tsv
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    printf 'stratum\\t%s\\n' "${meta.stratum}" > ${prefix}.summary.tsv
    """
}

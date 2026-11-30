/*
 * RUN_LD_MATRIX  (SAIGE step 3)
 * LD matrices for META-SAIGE, for one population and one chromosome.
 *
 * They do not depend on the phenotype, so every phenotype in the population shares them. They use
 * all of the population's samples in the GRM genotypes, every annotation in the step 2 masks and
 * the highest step 2 MAF cutoff.
 *
 * Input:  [ meta, genotype files, group file, the population's .fam (from MERGE_GRM_MARKERS) ]
 *         meta: id (<cohort>_<pop>_chr<chr>), cohort, population, chromosome
 * Output: [ meta, <id>/ ]   <id>.marker_info.txt, and <id>_<gene>.txt for each gene with
 *         variants (rows: i j value)
 *         For META-SAIGE, info_path is <id>/<id>.marker_info.txt and gene_file_prefix is <id>/<id>_
 *
 * SAIGE 1.3.6 writes one file for all genes, with only the lower half of each matrix. META-SAIGE
 * reads one file per gene and needs both halves. It does not report an error if either is missing,
 * so the matrices are converted here. Anything unexpected in SAIGE's files stops the task.
 */

include { annotationLabels; genotypeFlags; settingList } from '../../../functions/step2_inputs'

process RUN_LD_MATRIX {
    tag "${meta.id}"
    label 'process_set_test'
    container "${params.saige_container}"

    input:
        tuple val(meta), path(genotypes), path(group_file), path(population_fam)

    output:
        tuple val(meta), path("${prefix}"), emit: ld_matrix

    script:
    prefix      = task.ext.prefix ?: "${meta.id}"
    // Unlike step 2, step 3 only accepts ';' between labels
    def labels  = annotationLabels(params.step2_annotations).join(';')
    def max_maf = settingList(params.step2_max_maf).max { maf -> maf.toBigDecimal() }
    """
    awk '{ print \$2 }' ${population_fam} > ld_samples.txt

    step3_LDmat.R \\
        ${genotypeFlags(genotypes, params.step2_allele_order)} \\
        --minMAF=0 \\
        --minMAC=0.5 \\
        --groupFile=${group_file} \\
        --annotation_in_groupTest="${labels}" \\
        --maxMAF_in_groupTest=${max_maf} \\
        --sample_include_inLDMat_File=ld_samples.txt \\
        --SAIGEOutputFile=saige

    mkdir ${prefix}
    mv saige.marker_info.txt ${prefix}/${prefix}.marker_info.txt

    # saige.index.txt gives each gene's first and last line in saige.LDmat.txt, counting from 0.
    # If a gene has no variants, its last line is its first line - 1 (4294967295 if that is -1).
    if [ -s saige.index.txt ]; then
        awk -v out="${prefix}/${prefix}_" '
            function fail(message) { print "ERROR: " message > "/dev/stderr"; failed = 1; exit 1 }
            FNR == NR {
                if (\$1 != next_line) fail("unexpected line numbers in saige.index.txt for " \$3)
                if (\$2 == \$1 - 1 || (\$1 == 0 && \$2 == 4294967295)) next
                last[++n] = \$2; gene[n] = \$3; next_line = \$2 + 1
                next
            }
            {
                line = FNR - 1
                while (k < 1 || line > last[k]) {
                    if (k >= n) fail("saige.LDmat.txt has more lines than saige.index.txt lists")
                    if (k) close(file)
                    file = out gene[++k] ".txt"
                }
                if (\$1 + 0 < \$2 + 0) fail("expected only the lower half of each matrix in saige.LDmat.txt")
                print \$1, \$2, \$3 > file
                if (\$1 != \$2) print \$2, \$1, \$3 > file
                lines++
            }
            END { if (!failed && lines != next_line) fail("saige.LDmat.txt has fewer lines than saige.index.txt lists") }
        ' saige.index.txt saige.LDmat.txt
    fi
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir ${prefix}
    touch ${prefix}/${prefix}.marker_info.txt
    """
}

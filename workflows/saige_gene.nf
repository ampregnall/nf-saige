/*
 * SAIGE_GENE
 * Rare-variant set-based tests with SAIGE-GENE+, plus LD matrices for META-SAIGE.
 *
 *   PREPARE_GRM   marker sets + sparse GRM per population      (shared with GWAS)
 *   step 1        null model per phenotype x population         (to do)
 *   step 2        set-based tests on exome data, per chromosome (to do)
 *   step 3        LD matrices for META-SAIGE                    (to do)
 *
 * take:  see PREPARE_GRM
 * emit:  grm_markers, sparse_grm (from PREPARE_GRM)
 */

include { PREPARE_GRM } from '../subworkflows/local/prepare_grm'

workflow SAIGE_GENE {

    take:
        ch_grm_genotypes   // [ chr, [bed, bim, fam] ]
        ch_pheno           // value channel: FID, IID, POP columns
        ch_populations     // one population label per item
        n_chr

    main:
        PREPARE_GRM(ch_grm_genotypes, ch_pheno, ch_populations, n_chr)

    emit:
        grm_markers = PREPARE_GRM.out.grm_markers
        sparse_grm  = PREPARE_GRM.out.sparse_grm
}

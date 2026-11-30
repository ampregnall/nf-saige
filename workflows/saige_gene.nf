/*
 * SAIGE_GENE
 * Rare-variant set-based tests with SAIGE-GENE+, plus LD matrices for META-SAIGE.
 *
 *   PREPARE_GRM   marker sets + sparse GRM per population      (shared with GWAS)
 *   step 1        null model per phenotype x population
 *   step 2        set-based tests on exome data, per chromosome (to do)
 *   step 3        LD matrices for META-SAIGE                    (to do)
 *
 * take:  see PREPARE_GRM
 *        ch_pheno_file and ch_phenotypes are only used by step 1
 * emit:  grm_markers, sparse_grm (from PREPARE_GRM)
 *        null_model  [ meta, <id>.rda, <id>.varianceRatio.txt ]   meta adds: phenotype
 */

include { PREPARE_GRM } from '../subworkflows/local/prepare_grm'
include { RUN_NULL_MODEL } from '../modules/local/saige/step1_null_model'

workflow SAIGE_GENE {

    take:
        ch_grm_genotypes   // [ chr, [bed, bim, fam] ]
        ch_samples         // value channel: sample file with FID, IID and POP columns
        ch_populations     // one population label per item
        n_chr
        ch_pheno_file      // value channel: phenotype table, with covariates
        ch_phenotypes      // one phenotype column name per item
        cohort        // cohort name, added to every meta map

    main:
        PREPARE_GRM(ch_grm_genotypes, ch_samples, ch_populations, n_chr, cohort)

        //PREPARE_GRM.out.sparse_grm.view()
        ch_null_model = PREPARE_GRM.out.sparse_grm
            .join(PREPARE_GRM.out.grm_markers)
            .combine(ch_pheno_file)
            .combine(ch_phenotypes)
            .map { meta, grm, ids, plink, pheno, phenotype ->
                [meta + [id: "${meta.id}_${phenotype}".toString(), phenotype: phenotype],
                grm, ids, plink, pheno, phenotype] }
        
        RUN_NULL_MODEL(ch_null_model)

    emit:
        grm_markers = PREPARE_GRM.out.grm_markers
        sparse_grm  = PREPARE_GRM.out.sparse_grm
        null_model = RUN_NULL_MODEL.out.null_model
}

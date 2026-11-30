/*
 * SAIGE_GENE
 * Rare-variant set-based tests with SAIGE-GENE+, plus LD matrices for META-SAIGE.
 *
 *   PREPARE_GRM   marker sets + sparse GRM per population      (shared with GWAS)
 *   step 1        null model per population x phenotype x stratum
 *                 (all, female or male), plus a summary of each analysis sample
 *   step 2        set-based tests on exome data, per chromosome (to do)
 *   step 3        LD matrices for META-SAIGE                    (to do)
 *
 * take:  see PREPARE_GRM
 *        ch_pheno_file and ch_analyses are only used by step 1
 * emit:  grm_markers, sparse_grm (from PREPARE_GRM)
 *        null_model  [ meta, <id>.rda, <id>.varianceRatio.txt ]   meta adds: phenotype, trait_type, stratum
 *        null_model_summary  [ meta, <id>.summary.tsv ]
 */

include { PREPARE_GRM } from '../subworkflows/local/prepare_grm'
include { RUN_NULL_MODEL } from '../modules/local/saige/step1_null_model'
include { CHECK_NULL_MODEL } from '../modules/local/plink2/check_null_model'

workflow SAIGE_GENE {

    take:
        ch_grm_genotypes   // [ chr, [bed, bim, fam] ]
        ch_samples         // value channel: sample file with FID, IID and POP columns
        ch_populations     // one population label per item
        n_chr
        ch_pheno_file      // value channel: phenotype table, with covariates
        ch_analyses        // one map per phenotype x stratum, from readManifest
        cohort        // cohort name, added to every meta map

    main:
        PREPARE_GRM(ch_grm_genotypes, ch_samples, ch_populations, n_chr, cohort)

        //PREPARE_GRM.out.sparse_grm.view()
        ch_null_model = PREPARE_GRM.out.sparse_grm
            .join(PREPARE_GRM.out.grm_markers)
            .combine(ch_pheno_file)
            .combine(ch_analyses)
            .map { meta, grm, ids, plink, pheno, analysis ->
                // The stratum is always in the ID: SAIGE does not add the sex to its output names
                def id = "${meta.id}_${analysis.phenotype}_${analysis.stratum}".toString()
                [meta + [id: id] + analysis.subMap(['phenotype', 'trait_type', 'stratum']),
                grm, ids, plink, pheno, analysis] }

        RUN_NULL_MODEL(ch_null_model)

        // Check the samples and markers SAIGE used against the population's marker set
        ch_check_input = RUN_NULL_MODEL.out.samples
            .join(ch_null_model.map { meta, _grm, _ids, plink, _pheno, _analysis -> [meta, plink] })

        CHECK_NULL_MODEL(ch_check_input)

        // Surface WARNING lines from each summary in the run log
        CHECK_NULL_MODEL.out.summary.subscribe { meta, summary ->
            summary.readLines()
                .findAll { line -> line.startsWith('WARNING') }
                .each { line -> log.warn "CHECK_NULL_MODEL (${meta.id}): ${line.tokenize('\t')[1]}" }
        }

    emit:
        grm_markers = PREPARE_GRM.out.grm_markers
        sparse_grm  = PREPARE_GRM.out.sparse_grm
        null_model  = RUN_NULL_MODEL.out.null_model
        null_model_summary = CHECK_NULL_MODEL.out.summary
}

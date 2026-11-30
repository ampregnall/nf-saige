/*
 * SAIGE_GENE
 * Rare-variant set-based tests with SAIGE-GENE+, plus LD matrices for META-SAIGE.
 *
 *   PREPARE_GRM   marker sets + sparse GRM per population      (shared with GWAS)
 *   step 1        null model per population x phenotype x stratum
 *                 (all, female or male), plus a summary of each analysis sample
 *   input check   group files against the step 2 genotypes, per chromosome
 *   step 2        set-based tests, and single-variant tests for META-SAIGE, per null model x chromosome
 *   step 3        LD matrices for META-SAIGE, per population x chromosome (shared by its phenotypes)
 *
 * The input check and steps 2 and 3 do not run if ch_step2_inputs is empty.
 *
 * take:  see PREPARE_GRM
 *        ch_pheno_file and ch_analyses are only used by step 1
 * emit:  grm_markers, sparse_grm (from PREPARE_GRM)
 *        null_model  [ meta, <id>.rda, <id>.varianceRatio.txt ]   meta adds: phenotype, trait_type, stratum
 *        null_model_summary  [ meta, <id>.summary.tsv ]
 *        set_tests, single   [ meta, file ]   meta adds: chromosome
 *        ld_matrix           [ meta, folder ]   meta: id, cohort, population, chromosome
 */

include { PREPARE_GRM } from '../subworkflows/local/prepare_grm'
include { RUN_NULL_MODEL } from '../modules/local/saige/step1_null_model'
include { CHECK_NULL_MODEL } from '../modules/local/plink2/check_null_model'
include { CHECK_STEP2_INPUTS } from '../modules/local/saige/check_step2_inputs'
include { RUN_SET_BASED_TEST } from '../modules/local/saige/step2_set_tests'
include { RUN_SINGLE_VARIANT_TEST } from '../modules/local/saige/step2_single_variant'
include { RUN_LD_MATRIX } from '../modules/local/saige/step3_ld_matrix'

workflow SAIGE_GENE {

    take:
        ch_grm_genotypes   // [ chr, [bed, bim, fam] ]
        ch_samples         // value channel: sample file with FID, IID and POP columns
        ch_populations     // one population label per item
        n_chr
        ch_pheno_file      // value channel: phenotype table, with covariates
        ch_analyses        // one map per phenotype x stratum, from readManifest
        ch_step2_inputs    // [ chr, genotype files, group file ], or empty
        populations        // comma-separated populations
        cohort             // cohort name, added to every meta map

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

        // Steps 2 and 3 only use chromosomes that pass this check
        ch_step2_keyed = ch_step2_inputs.map { chr, genotypes, group_file ->
            [[id: "${cohort}_chr${chr}".toString(), cohort: cohort, chromosome: chr], genotypes, group_file] }

        CHECK_STEP2_INPUTS(ch_step2_keyed, ch_samples, populations)

        CHECK_STEP2_INPUTS.out.summary.subscribe { meta, summary ->
            summary.readLines()
                .findAll { line -> line.startsWith('WARNING') }
                .each { line -> log.warn "CHECK_STEP2_INPUTS (${meta.id}): ${line.tokenize('\t')[1]}" }
        }

        ch_step2_checked = ch_step2_keyed
            .join(CHECK_STEP2_INPUTS.out.summary)
            .map { meta, genotypes, group_file, _summary -> [meta.chromosome, genotypes, group_file] }

        // Step 2: each model and its variance ratios, with its own population's GRM, per chromosome
        ch_grm_keyed = PREPARE_GRM.out.sparse_grm
            .map { meta, grm, ids -> [meta.population, grm, ids] }

        ch_step2 = RUN_NULL_MODEL.out.null_model
            .map { meta, model, variance_ratio -> [meta.population, meta, model, variance_ratio] }
            .combine(ch_grm_keyed, by: 0)
            .combine(ch_step2_checked)
            .map { _population, meta, model, variance_ratio, grm, ids, chr, genotypes, group_file ->
                [meta + [id: "${meta.id}_chr${chr}".toString(), chromosome: chr],
                model, variance_ratio, grm, ids, genotypes, group_file] }

        RUN_SET_BASED_TEST(ch_step2)
        RUN_SINGLE_VARIANT_TEST(ch_step2)

        // Step 3: the population's samples come from its merged GRM marker set
        ch_ld_matrix = PREPARE_GRM.out.grm_markers
            .map { meta, plink -> [meta, plink.find { f -> f.name.endsWith('.fam') }] }
            .combine(ch_step2_checked)
            .map { meta, fam, chr, genotypes, group_file ->
                [meta + [id: "${meta.id}_chr${chr}".toString(), chromosome: chr], genotypes, group_file, fam] }

        RUN_LD_MATRIX(ch_ld_matrix)

    emit:
        grm_markers = PREPARE_GRM.out.grm_markers
        sparse_grm  = PREPARE_GRM.out.sparse_grm
        null_model  = RUN_NULL_MODEL.out.null_model
        null_model_summary = CHECK_NULL_MODEL.out.summary
        set_tests   = RUN_SET_BASED_TEST.out.set_tests
        single      = RUN_SINGLE_VARIANT_TEST.out.single
        ld_matrix   = RUN_LD_MATRIX.out.ld_matrix
}

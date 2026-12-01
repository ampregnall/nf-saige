/*
 * SAIGE_GENE
 * Rare-variant set-based tests with SAIGE-GENE+, plus LD matrices for META-SAIGE.
 *
 *   PREPARE_GRM   marker sets + sparse GRM per population      (shared with GWAS)
 *   case counts   skips binary analyses with too few cases, per population
 *   step 1        null model per population x phenotype x stratum
 *                 (all, female or male), plus a summary of each analysis sample
 *   input check   group files against the step 2 genotypes, per chromosome
 *   step 2        set-based tests, and single-variant tests for META-SAIGE, per null model x chromosome
 *   step 3        LD matrices for META-SAIGE, per population x chromosome (shared by its phenotypes)
 *   collect       one table each for the case counts, step 1 summaries and set-based tests
 *
 * The input check and steps 2 and 3 do not run if ch_step2_inputs is empty.
 *
 * take:  see PREPARE_GRM
 *        ch_pheno_file and ch_analyses are only used by step 1
 * emit:  grm_markers, sparse_grm (from PREPARE_GRM)
 *        null_model  [ meta, <id>.rda, <id>.varianceRatio.txt ]   meta adds: phenotype, trait_type, stratum
 *        case_counts         [ meta, <cohort>_<pop>.case_counts.tsv ]   empty if there are no binary traits
 *        null_model_summary  [ meta, <id>.summary.tsv ]
 *        set_tests, single   [ meta, file ]   meta adds: chromosome
 *        ld_matrix           [ meta, folder ]   meta: id, cohort, population, chromosome
 *        combined            [ meta, <cohort>.<type>.tsv ]   meta: id, cohort
 *                            type: case_counts, null_model_summary or set_tests
 */

include { PREPARE_GRM } from '../subworkflows/local/prepare_grm'
include { CHECK_CASE_COUNTS } from '../modules/local/saige/check_case_counts'
include { RUN_NULL_MODEL } from '../modules/local/saige/step1_null_model'
include { CHECK_NULL_MODEL } from '../modules/local/plink2/check_null_model'
include { CHECK_STEP2_INPUTS } from '../modules/local/saige/check_step2_inputs'
include { RUN_SET_BASED_TEST } from '../modules/local/saige/step2_set_tests'
include { RUN_SINGLE_VARIANT_TEST } from '../modules/local/saige/step2_single_variant'
include { RUN_LD_MATRIX } from '../modules/local/saige/step3_ld_matrix'
include { COLLECT_RESULTS as COLLECT_CASE_COUNTS } from '../modules/local/saige/collect_results'
include { COLLECT_RESULTS as COLLECT_NULL_MODELS } from '../modules/local/saige/collect_results'
include { COLLECT_RESULTS as COLLECT_SET_TESTS } from '../modules/local/saige/collect_results'

// Row order in the combined tables, with chromosome 2 before 10
def sortKey(Map meta) {
    def chr = meta.chromosome ?: ''
    [meta.population, meta.phenotype ?: '', meta.stratum ?: '', chr.isInteger() ? chr.padLeft(2, '0') : "chr${chr}"].join(' ')
}

// [ meta, file ] for each task -> one [ cohort meta, metas, files ], or nothing if there are no files.
// Sorted so that -resume does not depend on the order in which tasks finish.
def collectResults(ch_results, cohort) {
    ch_results
        .toSortedList { a, b -> sortKey(a[0]) <=> sortKey(b[0]) }
        .filter { results -> results.size() > 0 }
        .map { results ->
            [[id: cohort, cohort: cohort], results.collect { r -> r[0] }, results.collect { r -> r[1] }] }
}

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
        ch_all_models = PREPARE_GRM.out.sparse_grm
            .join(PREPARE_GRM.out.grm_markers)
            .combine(ch_pheno_file)
            .combine(ch_analyses)
            .map { meta, grm, ids, plink, pheno, analysis ->
                // The stratum is always in the ID: SAIGE does not add the sex to its output names
                def id = "${meta.id}_${analysis.phenotype}_${analysis.stratum}".toString()
                [meta + [id: id] + analysis.subMap(['phenotype', 'trait_type', 'stratum']),
                grm, ids, plink, pheno, analysis] }

        // Skip binary analyses with too few cases. This does not run if there are no binary traits.
        CHECK_CASE_COUNTS(
            PREPARE_GRM.out.sparse_grm.map { meta, _grm, ids -> [meta, ids] },
            ch_pheno_file,
            ch_analyses.filter { analysis -> analysis.trait_type == 'binary' }.collect()
        )

        // [ population, [[phenotype, stratum], ...] ]: the analyses to skip
        ch_skipped = CHECK_CASE_COUNTS.out.counts.map { meta, counts ->
            def rows = counts.splitCsv(header: true, sep: '\t')
            def skip = rows.findAll { row -> row.status != 'run' }
            if (skip) {
                // Counts can be small, so they are only in the table
                def names = skip.take(5).collect { row -> "${row.phenotype} (${row.stratum}): ${row.reason}" }.join('; ')
                def more  = skip.size() > 5 ? "; and ${skip.size() - 5} more" : ''
                log.warn "CHECK_CASE_COUNTS (${meta.id}): skipped ${skip.size()} of ${rows.size()} binary analyses: ${names}${more}. See ${counts.name}"
            }
            [meta.population, skip.collect { row -> [row.phenotype, row.stratum] }]
        }

        ch_by_trait = ch_all_models.branch { meta, _grm, _ids, _plink, _pheno, _analysis ->
            binary: meta.trait_type == 'binary'
            other: true
        }

        ch_enough_cases = ch_by_trait.binary
            .map { meta, grm, ids, plink, pheno, analysis -> [meta.population, meta, grm, ids, plink, pheno, analysis] }
            .combine(ch_skipped, by: 0)
            .filter { _population, meta, _grm, _ids, _plink, _pheno, _analysis, skip -> !([meta.phenotype, meta.stratum] in skip) }
            .map { _population, meta, grm, ids, plink, pheno, analysis, _skip -> [meta, grm, ids, plink, pheno, analysis] }

        ch_null_model = ch_by_trait.other.mix(ch_enough_cases)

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

        // Combined tables. Only columns that the files do not already have are added.
        // Single-variant results and LD matrices stay separate, because META-SAIGE needs them that way.
        COLLECT_CASE_COUNTS(collectResults(CHECK_CASE_COUNTS.out.counts, cohort),
            'case_counts', 'table', ['cohort', 'population'])
        COLLECT_NULL_MODELS(collectResults(CHECK_NULL_MODEL.out.summary, cohort),
            'null_model_summary', 'summary', ['cohort'])
        COLLECT_SET_TESTS(collectResults(RUN_SET_BASED_TEST.out.set_tests, cohort),
            'set_tests', 'table', ['cohort', 'population', 'phenotype', 'stratum', 'chromosome'])

    emit:
        grm_markers = PREPARE_GRM.out.grm_markers
        sparse_grm  = PREPARE_GRM.out.sparse_grm
        case_counts = CHECK_CASE_COUNTS.out.counts
        null_model  = RUN_NULL_MODEL.out.null_model
        null_model_summary = CHECK_NULL_MODEL.out.summary
        set_tests   = RUN_SET_BASED_TEST.out.set_tests
        single      = RUN_SINGLE_VARIANT_TEST.out.single
        ld_matrix   = RUN_LD_MATRIX.out.ld_matrix
        combined    = COLLECT_CASE_COUNTS.out.combined
            .mix(COLLECT_NULL_MODELS.out.combined, COLLECT_SET_TESTS.out.combined)
}

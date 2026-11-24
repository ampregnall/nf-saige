#!/usr/bin/env nextflow
/*
 * nf-biobank-assoc
 * Cohort-agnostic association pipeline (SAIGE-GENE+ first; GWAS and PheWAS later).
 *
 * Built one stage at a time. Choose what to run with --run:
 *   --run smoke   check executor, container and bucket access (run this first)
 *   --run grm     SAIGE step 0: sparse GRM (once per cohort)
 *
 * Every stage can be skipped by pointing at outputs you already have
 * (for example --sparse_grm and --sparse_grm_ids skip step 0 in later stages).
 */

nextflow.enable.dsl = 2

include { SMOKE_TEST       } from './modules/smoke'
include { SAIGE_SPARSE_GRM } from './modules/saige/step0_sparse_grm'

def plinkFiles(String prefix) {
    ['bed', 'bim', 'fam'].collect { ext -> file("${prefix}.${ext}", checkIfExists: true) }
}

def requireParam(String name) {
    if (!params[name]) {
        error "Missing required parameter --${name} (needed for --run ${params.run})"
    }
}

workflow {

    log.info """
    nf-biobank-assoc
    ================
    run      : ${params.run}
    cohort   : ${params.cohort}
    outdir   : ${params.outdir}
    container: ${params.saige_container}
    """.stripIndent()

    if (params.run == 'smoke') {
        requireParam('grm_plink')
        def plink = plinkFiles(params.grm_plink)
        SMOKE_TEST(params.cohort, plink)
    }
    else if (params.run == 'grm') {
        requireParam('grm_plink')
        def plink = plinkFiles(params.grm_plink)
        SAIGE_SPARSE_GRM(params.cohort, plink)
    }
    else {
        error "Unknown --run '${params.run}'. Use one of: smoke, grm"
    }
}

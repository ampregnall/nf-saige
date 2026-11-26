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
include { HARDCALL_GENOTYPES } from './modules/saige/hard_call_genotypes'
include { SAIGE_SPARSE_GRM } from './modules/saige/step0_sparse_grm'
// include { LD_PRUNE } from './modules/saige/ld_prune'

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
    nf-saige
    ================
    run      : ${params.run}
    cohort   : ${params.cohort}
    outdir   : ${params.outdir}
    container: ${params.saige_container}
    """.stripIndent()

    input_ch = channel.fromPath(params.input, checkIfExists: true)
    populations_ch = channel.of(params.populations)
    geno_ch = channel.fromFilePairs("${params.genotypes}.{bed,bim,fam}", size: 3, checkIfExists: true)
    prune_ch = input_ch
        .combine(populations_ch)
        .combine(geno_ch)

    // Hardcall genotypes
    ch_hardcalled_genotypes = HARDCALL_GENOTYPES(prune_ch)
    ch_hardcalled_genotypes.view()

}

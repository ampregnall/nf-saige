#!/usr/bin/env nextflow
/*
 * nf-biobank-assoc
 * Cohort-agnostic association pipeline (SAIGE-GENE+ first; GWAS and PheWAS later).
 *
 * Built one stage at a time. Choose what to run with --run:
 *   --run grm     SAIGE step 0: sparse GRM (once per cohort)
 *
 * Every stage can be skipped by pointing at outputs you already have
 * (for example --sparse_grm and --sparse_grm_ids skip step 0 in later stages).
 *
 * Channels carry nf-core style tuples: [ meta, files ], where meta is a map such as
 *   [ id: 'AFR_chr21', population: 'AFR', chromosome: '21' ]
 */

nextflow.enable.dsl = 2

include { HARDCALL_GENOTYPES } from './modules/saige-common/hard_call_genotypes'
include { SAIGE_SPARSE_GRM   } from './modules/saige-common/step0_sparse_grm'
include { LD_PRUNE           } from './modules/saige-common/ld_prune'

def plinkFiles(String prefix) {
    ['bed', 'bim', 'fam'].collect { ext -> file("${prefix}.${ext}", checkIfExists: true) }
}

// Turn a param into a list of strings. Accepts a list or range from config/YAML
// (['EUR','AFR'], 1..22), or a comma-separated string from the command line,
// where 'a-b' expands to a numeric range: 'EUR,AFR', '21,22', '1-22'.
def paramList(value) {
    if (value instanceof List) {
        return value*.toString()*.trim()
    }
    value.toString().tokenize(',')*.trim().collectMany { item ->
        if (item ==~ /\d+-\d+/) {
            def (start, end) = item.tokenize('-')*.toInteger()
            return (start..end)*.toString()
        }
        [item]
    }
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

    // Phenotype / ancestry table: one file shared by every task, so a value channel
    ch_pheno = channel.value(file(params.input, checkIfExists: true))

    ch_populations = channel.fromList(paramList(params.populations))

    // One PLINK fileset per chromosome: params.genotypes is a prefix template with {chr}.
    // Files are checked here, before any task starts, so a bad path fails immediately.
    def genotypes = paramList(params.chromosomes).collect { chr ->
        [chr, plinkFiles(params.genotypes.replace('{chr}', chr))]
    }
    ch_genotypes = channel.fromList(genotypes)

    // Every population x chromosome becomes one [ meta, [bed, bim, fam] ] item
    ch_hardcall_input = ch_populations
        .combine(ch_genotypes)
        .map { population, chr, plink ->
            def meta = [id: "${population}_chr${chr}".toString(), population: population, chromosome: chr]
            [meta, plink]
        }

    // Hard-call QC per population x chromosome
    HARDCALL_GENOTYPES(ch_hardcall_input, ch_pheno)
    ch_hardcalled = HARDCALL_GENOTYPES.out.plink

    // LD pruning and allele counts per population x chromosome
    LD_PRUNE(ch_hardcalled)
    LD_PRUNE.out.markers.view()
}

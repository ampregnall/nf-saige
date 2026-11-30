#!/usr/bin/env nextflow
/*
 * nf-saige
 * Cohort-agnostic association pipeline (SAIGE-GENE+ first; GWAS and PheWAS later).
 *
 * Choose what to run with --analysis (comma-separated):
 *   gene   rare-variant set-based tests (SAIGE-GENE+) and META-SAIGE LD matrices
 *   gwas   single-variant GWAS (not implemented yet)
 *
 * Layout:
 *   main.nf               parses params into channels and calls the workflows
 *   workflows/            one file per analysis
 *   subworkflows/local/   steps shared between analyses (e.g. PREPARE_GRM)
 *   functions/            input parsing and checks (the phenotype manifest)
 *   modules/local/        one process per file, grouped by tool (plink2, saige, ...)
 *   conf/modules.config   publishDir and per-process tool flags
 *
 * Channels carry nf-core style tuples: [ meta, files ], where meta is a map such as
 *   [ id: 'aou_v8_AFR_chr21', cohort: 'aou_v8', population: 'AFR', chromosome: '21' ]
 */

nextflow.enable.dsl = 2

include { SAIGE_GENE   } from './workflows/saige_gene'
include { readManifest } from './functions/phenotype_manifest'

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

workflow {

    def analyses = paramList(params.analysis)
    def unknown  = analyses - ['gene', 'gwas']
    if (unknown) {
        error "Unknown --analysis ${unknown.join(', ')}. Use one or more of: gene, gwas"
    }
    if ('gwas' in analyses) {
        error "--analysis gwas is not implemented yet"
    }

    // Report every missing input at once, before any of them is used
    def missing = ['samples', 'phenotypes', 'pheno_file', 'grm_genotypes'].findAll { name -> !params[name] }
    if (missing) {
        error "Missing required parameter(s): ${missing.collect { name -> "--${name}" }.join(', ')}. See docs/contract.md"
    }

    // The cohort starts every meta.id, so it is used in filenames and shell commands
    def cohort = params.cohort.toString()
    if (!(cohort ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/)) {
        error "Invalid --cohort '${cohort}'. Start with a letter or number, then use only letters, numbers, '_', '.' or '-'"
    }

    log.info """
    nf-saige
    ================
    analysis : ${analyses.join(', ')}
    cohort   : ${cohort}
    outdir   : ${params.outdir}
    """.stripIndent()

    // Each file is shared by many tasks, so these are value channels. They are separate so that
    // editing phenotypes or covariates does not rerun the GRM steps, which only use the sample file.
    ch_samples    = channel.value(file(params.samples, checkIfExists: true))
    ch_pheno_file = channel.value(file(params.pheno_file, checkIfExists: true))

    ch_populations = channel.fromList(paramList(params.populations))

    // One item per phenotype x stratum. The manifest is checked here, before any task starts.
    ch_analyses = channel.fromList(readManifest(params.phenotypes.toString()))

    // GRM marker source, one PLINK fileset per chromosome: params.grm_genotypes is a prefix
    // template with {chr}. Files are checked here, before any task starts.
    def chromosomes = paramList(params.chromosomes)
    def grm_genotypes = chromosomes.collect { chr ->
        [chr, plinkFiles(params.grm_genotypes.replace('{chr}', chr))]
    }
    ch_grm_genotypes = channel.fromList(grm_genotypes)

    if ('gene' in analyses) {
        SAIGE_GENE(ch_grm_genotypes, ch_samples, ch_populations, chromosomes.size(), ch_pheno_file, ch_analyses, cohort)
    }
}

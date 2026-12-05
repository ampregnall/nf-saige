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
 *   functions/            input parsing and checks, and settings shared by steps 2 and 3
 *   bin/                  scripts used by processes
 *   modules/local/        one process per file, grouped by tool (plink2, saige, ...)
 *   conf/modules.config   publishDir and per-process tool flags
 *
 * Channels carry nf-core style tuples: [ meta, files ], where meta is a map such as
 *   [ id: 'aou_v8_AFR_chr21', cohort: 'aou_v8', population: 'AFR', chromosome: '21' ]
 */

nextflow.enable.dsl = 2

include { SAIGE_GENE   } from './workflows/saige_gene'
include { readManifest } from './functions/phenotype_manifest'
include { checkTables  } from './functions/table_checks'
include { readStep2Inputs } from './functions/step2_inputs'

def plinkFiles(String prefix) {
    ['bed', 'bim', 'fam'].collect { ext -> file("${prefix}.${ext}", checkIfExists: true) }
}

// PLINK 2 fileset: .pgen, .pvar (or zstd-compressed .pvar.zst) and .psam
def pgenFiles(String prefix) {
    def pvar = file("${prefix}.pvar").exists() ? file("${prefix}.pvar") : file("${prefix}.pvar.zst")
    if (!pvar.exists()) {
        error "Missing ${prefix}.pvar (or ${prefix}.pvar.zst)"
    }
    [file("${prefix}.pgen", checkIfExists: true), pvar, file("${prefix}.psam", checkIfExists: true)]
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

    // SAIGE cannot fit a binary trait with no cases, so the minimum is 1
    if (!(params.min_cases.toString() ==~ /[1-9][0-9]*/)) {
        error "--min_cases must be a whole number of at least 1, not '${params.min_cases}'"
    }

    // Variance-ratio markers: tiers reach the highest MAC cutoff / vr_min_fraction
    def vr_fraction = params.vr_min_fraction.toString()
    if (!(vr_fraction.isBigDecimal() && vr_fraction.toBigDecimal() > 0 && vr_fraction.toBigDecimal() <= 1)) {
        error "--vr_min_fraction must be a number above 0 and at most 1, not '${params.vr_min_fraction}'"
    }
    // SAIGE stops below 30 markers in a category, so a lower minimum would not prevent the error
    if (!(params.vr_min_expected.toString() ==~ /[0-9]+/ && params.vr_min_expected.toString().toInteger() >= 30)) {
        error "--vr_min_expected must be a whole number of at least 30, not '${params.vr_min_expected}'"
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
    def samples    = file(params.samples, checkIfExists: true)
    def pheno_file = file(params.pheno_file, checkIfExists: true)
    ch_samples     = channel.value(samples)
    ch_pheno_file  = channel.value(pheno_file)

    def populations = paramList(params.populations)
    ch_populations  = channel.fromList(populations)

    // One item per phenotype x stratum. The manifest, and the columns it needs in the input tables,
    // are checked here, before any task starts.
    def analyses_to_run = readManifest(params.phenotypes.toString())
    checkTables(samples, pheno_file, analyses_to_run)
    ch_analyses = channel.fromList(analyses_to_run)

    // GRM marker source, in PLINK 1 (bed) or PLINK 2 (pgen) format, set by params.grm_format.
    // params.grm_genotypes is either a prefix template with {chr} (one fileset per chromosome),
    // or a plain prefix for one whole-genome fileset, such as a microarray file. The whole-genome
    // fileset is one item, chromosome 'genome'; HARDCALL_GENOTYPES keeps only --chromosomes from it.
    // Files are checked here, before any task starts.
    def grm_format = params.grm_format.toString()
    if (!(grm_format in ['plink', 'pgen'])) {
        error "--grm_format must be plink or pgen, not '${grm_format}'"
    }
    def chromosomes = paramList(params.chromosomes)
    def grm_template = params.grm_genotypes.toString()
    def grm_prefixes = grm_template.contains('{chr}')
        ? chromosomes.collect { chr -> [chr, grm_template.replace('{chr}', chr)] }
        : [['genome', grm_template]]
    def grm_genotypes = grm_prefixes.collect { chr, prefix ->
        [chr, grm_format == 'pgen' ? pgenFiles(prefix) : plinkFiles(prefix)]
    }
    if (!grm_template.contains('{chr}')) {
        def not_autosomes = chromosomes.findAll { chr -> !(chr ==~ /[1-9]|1[0-9]|2[0-2]/) }
        if (not_autosomes) {
            error "--chromosomes must be autosomes (1-22) when --grm_genotypes is one whole-genome fileset. Not allowed: ${not_autosomes.join(', ')}"
        }
        log.info "--grm_genotypes has no {chr}: using one whole-genome fileset for the GRM (chromosomes ${chromosomes.join(',')})"
    }
    ch_grm_genotypes = channel.fromList(grm_genotypes)

    // Genotypes and group files for steps 2 and 3, per chromosome. Empty if neither input is set.
    // --step2_chromosomes limits these steps only: the GRM and step 1 always use every chromosome.
    def step2_chromosomes = params.step2_chromosomes == null ? chromosomes : paramList(params.step2_chromosomes).unique()
    if (!step2_chromosomes) {
        error "--step2_chromosomes is empty. Leave it unset to use every chromosome in --chromosomes"
    }
    def not_included = step2_chromosomes - chromosomes
    if (not_included) {
        error "--step2_chromosomes must also be in --chromosomes. Not found: ${not_included.join(', ')}"
    }
    def step2_inputs = readStep2Inputs(params, step2_chromosomes)
    if (!step2_inputs) {
        log.warn "--step2_genotypes and --group_files are not set, so the run will stop after step 1"
    }
    ch_step2_inputs = channel.fromList(step2_inputs)

    if ('gene' in analyses) {
        SAIGE_GENE(ch_grm_genotypes, ch_samples, ch_populations, grm_genotypes.size(), ch_pheno_file, ch_analyses,
            ch_step2_inputs, populations.join(','), cohort)
    }
}

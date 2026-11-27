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
include { SELECT_GRM_MARKERS } from './modules/saige-common/select_markers'
include { EXTRACT_MARKERS    } from './modules/saige-common/extract_markers'
include { MERGE_GRM_MARKERS  } from './modules/saige-common/merge'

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

    // How many chromosome files each population should wait for
    def n_chr = paramList(params.chromosomes).size()

    ch_markers = LD_PRUNE.out.markers
        .map { meta, prune_in, acount ->
            [groupKey(meta.population, n_chr), prune_in, acount]
        }
        .groupTuple(sort: { a, b -> a.name <=> b.name })
        .map { population, prune_ins, acounts ->
            def pop = population.toString()
            [[id: pop, population: pop], prune_ins, acounts]
        }

    // Pool per population: LD-pruned SNPs + variance-ratio markers to extract
    SELECT_GRM_MARKERS(ch_markers)

    // Surface WARNING lines from each population's summary in the run log
    SELECT_GRM_MARKERS.out.summary.subscribe { meta, summary ->
        summary.readLines()
            .findAll { line -> line.startsWith('WARNING') }
            .each { line -> log.warn "SELECT_GRM_MARKERS (${meta.id}): ${line.tokenize('\t')[1]}" }
    }

    // Send each population's marker list back to its per-chromosome hard-called files
    ch_markers_keyed = SELECT_GRM_MARKERS.out.markers
        .map { meta, ids -> [meta.population, ids] }

    ch_hardcalled_keyed = ch_hardcalled
        .map { meta, plink -> [meta.population, meta, plink] }

    ch_extract_input = ch_hardcalled_keyed
        .combine(ch_markers_keyed, by: 0)
        .map { _population, meta, plink, ids -> [meta, plink, ids] }

    // Extract the selected markers per population x chromosome
    EXTRACT_MARKERS(ch_extract_input)

    // Gather each population's chromosomes and merge them into one fileset
    ch_merge_input = EXTRACT_MARKERS.out.grm_markers
        .map { meta, plink -> [groupKey(meta.population, n_chr), plink] }
        .groupTuple()
        .map { population, plinks ->
            def pop = population.toString()
            [[id: pop, population: pop], plinks.flatten()]
        }

    MERGE_GRM_MARKERS(ch_merge_input)
    MERGE_GRM_MARKERS.out.grm_markers.view()
}
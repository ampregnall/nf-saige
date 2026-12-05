/*
 * PREPARE_GRM
 * Shared by every SAIGE analysis: builds one marker set and one sparse GRM per population.
 *
 *   HARDCALL_GENOTYPES (pop x chr)   subset to population, variant QC
 *   LD_PRUNE           (pop x chr)   LD-pruned SNP list + allele counts
 *   SELECT_GRM_MARKERS (pop)         pruned SNPs + variance-ratio markers per MAC tier
 *   EXTRACT_MARKERS    (pop x chr)   extract the selected markers
 *   MERGE_GRM_MARKERS  (pop)         one PLINK fileset: input to step 0 and step 1
 *   SAIGE_SPARSE_GRM   (pop)         step 0
 *
 * take:  ch_genotypes    [ chr, [bed, bim, fam] or [pgen, pvar, psam] ]   one item per chromosome, or
 *                        one item with chr 'genome' for a whole-genome fileset (e.g. microarray)
 *        ch_samples      value channel: sample file with FID, IID and POP columns. Do not pass the
 *                        phenotype table: every edit to it would rerun the GRM steps
 *        ch_populations  one population label per item
 *        n_chr           number of items in ch_genotypes (to release each population when complete)
 *        cohort          cohort name: meta.cohort, and the start of every meta.id
 * emit:  grm_markers     [ meta, [<cohort>_<pop>_grm_markers.bed, .bim, .fam] ]
 *        sparse_grm      [ meta, <...>.sparseGRM.mtx, <...>.sparseGRM.mtx.sampleIDs.txt ]
 *        marker_macs     [ meta, <cohort>_<pop>.marker_macs.tsv ]   population MAC of each marker, for CHECK_ANALYSES
 *        summary         [ meta, <cohort>_<pop>.summary.tsv ]
 *        meta here: id (<cohort>_<pop>), cohort, population
 */

include { HARDCALL_GENOTYPES } from '../../modules/local/plink2/hardcall'
include { LD_PRUNE           } from '../../modules/local/plink2/ld_prune'
include { SELECT_GRM_MARKERS } from '../../modules/local/grm_markers/select'
include { EXTRACT_MARKERS    } from '../../modules/local/plink2/extract'
include { MERGE_GRM_MARKERS  } from '../../modules/local/plink2/merge'
include { SAIGE_SPARSE_GRM   } from '../../modules/local/saige/step0_sparse_grm'

workflow PREPARE_GRM {

    take:
        ch_genotypes
        ch_samples
        ch_populations
        n_chr
        cohort

    main:
        // Every population x chromosome becomes one [ meta, genotype files ] item
        ch_hardcall_input = ch_populations
            .combine(ch_genotypes)
            .map { population, chr, genotypes ->
                def suffix = chr == 'genome' ? 'genome' : "chr${chr}"
                def meta = [id: "${cohort}_${population}_${suffix}".toString(), cohort: cohort, population: population, chromosome: chr]
                [meta, genotypes]
            }

        // Hard-call QC per population x chromosome. Writes PLINK 2 whatever the input format
        HARDCALL_GENOTYPES(ch_hardcall_input, ch_samples)
        ch_hardcalled = HARDCALL_GENOTYPES.out.pgen

        // LD pruning and allele counts per population x chromosome
        LD_PRUNE(ch_hardcalled)

        ch_markers = LD_PRUNE.out.markers
            .map { meta, prune_in, acount ->
                [groupKey(meta.population, n_chr), prune_in, acount]
            }
            .groupTuple(sort: { a, b -> a.name <=> b.name })
            .map { population, prune_ins, acounts ->
                def pop = population.toString()
                [[id: "${cohort}_${pop}".toString(), cohort: cohort, population: pop], prune_ins, acounts]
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
            .map { meta, pgen -> [meta.population, meta, pgen] }

        ch_extract_input = ch_hardcalled_keyed
            .combine(ch_markers_keyed, by: 0)
            .map { _population, meta, pgen, ids -> [meta, pgen, ids] }

        // Extract the selected markers per population x chromosome
        EXTRACT_MARKERS(ch_extract_input)

        // Gather each population's chromosomes and merge them into one fileset
        ch_merge_input = EXTRACT_MARKERS.out.grm_markers
            .map { meta, plink -> [groupKey(meta.population, n_chr), plink] }
            .groupTuple()
            .map { population, plinks ->
                def pop = population.toString()
                [[id: "${cohort}_${pop}".toString(), cohort: cohort, population: pop], plinks.flatten()]
            }

        MERGE_GRM_MARKERS(ch_merge_input)

        // Step 0: sparse GRM per population
        SAIGE_SPARSE_GRM(MERGE_GRM_MARKERS.out.grm_markers)

    emit:
        grm_markers = MERGE_GRM_MARKERS.out.grm_markers
        sparse_grm  = SAIGE_SPARSE_GRM.out.grm
        marker_macs = SELECT_GRM_MARKERS.out.marker_macs
        summary     = SELECT_GRM_MARKERS.out.summary
}

# nf-saige

Cohort-agnostic association pipeline for biobank data, starting with SAIGE-GENE+ rare-variant tests.
The same code is meant to run in All of Us, PMBB and later UK Biobank, with a config profile for each.

Phenotype extraction stays in each project repo. This pipeline starts from genotypes, a sample file
and a phenotype table. Input formats and stage outputs are described in [`docs/contract.md`](docs/contract.md).

## Status

| Stage | Status |
| --- | --- |
| GRM marker selection, per population | working |
| Step 0: sparse GRM, per population | working |
| Step 1: null models, per population, phenotype and stratum | working for binary and quantitative traits |
| Covariates and trait type per phenotype | working (see the [phenotype manifest](docs/contract.md#phenotype-manifest---phenotypes)) |
| Sex-stratified analyses | working (see [requirements](docs/contract.md#sex-stratified-analyses)) |
| Input checks | required inputs, file existence, the phenotype manifest, table headers and step 2 settings are checked at launch. Populations are checked in the first GRM step, and group files before steps 2 and 3. Checks of phenotype values are planned |
| Step 2: set-based tests, and single-variant tests for META-SAIGE | working, not yet run at biobank scale |
| Step 3: LD matrices for META-SAIGE | working, not yet run at biobank scale. Loading them in META-SAIGE has not been tested |
| Combined tables of set-based tests, analysis checks and null model summaries | working (see [combined tables](docs/contract.md#combined-tables)) |
| Export filter (cells under 20) | planned |
| GWAS | planned (`--analysis gwas` stops with an error) |

## What runs today

`--analysis gene` (the default) does the following for each population:

1. Keeps that population's samples and applies variant QC, per chromosome.
2. Selects LD-pruned common SNPs for the GRM, plus variance-ratio markers for step 1 across a range of
   minor allele counts (MAC), so that every SAIGE MAC category stays filled in smaller analyses such as
   one sex (see [variance-ratio markers](docs/contract.md#variance-ratio-markers)).
3. Merges the selected markers across chromosomes.
4. Builds the sparse GRM (SAIGE step 0).
5. Checks each analysis before step 1, and skips binary analyses with fewer than `--min_cases` cases and
   any analysis with too few variance-ratio markers expected (see [analysis checks](docs/contract.md#analysis-checks)).
6. Fits a null model for each remaining phenotype and stratum (all, female or male) in the manifest
   (SAIGE step 1).
7. Summarises the samples and variance-ratio markers used for each model, with warnings in the run log.
8. If step 2 inputs are set, checks each group file against the genotypes, then runs the set-based tests,
   the single-variant tests for META-SAIGE (SAIGE step 2) and the LD matrices (SAIGE step 3).
9. Combines the set-based test results, analysis checks and null model summaries into one table each, with
   columns such as population and phenotype.

The pipeline does its own QC and LD pruning. **Do not LD-prune the input genotypes or remove rare
variants:** the variance-ratio markers include variants with a MAC just above 10.

## Main parameters

| Parameter | Meaning |
| --- | --- |
| `--samples` | **Required.** Sample file with `FID`, `IID` and `POP`, used by the GRM steps |
| `--pheno_file` | **Required.** Phenotype table with `IID`, phenotypes and covariates, used from step 1 onward |
| `--phenotypes` | **Required.** Phenotype manifest: trait type, covariates and strata for each phenotype |
| `--grm_genotypes` | **Required.** Genotype prefix with `{chr}` in place of the chromosome, e.g. `/data/cohort_chr{chr}`, or a whole-genome prefix without `{chr}`, e.g. a microarray file `/data/arrays` |
| `--grm_format` | Format of `--grm_genotypes`: `plink` (default, `.bed/.bim/.fam`) or `pgen` (`.pgen`, `.pvar` or `.pvar.zst`, `.psam`) |
| `--min_cases` | Skip a binary analysis with fewer cases than this in its population and stratum (default 50) |
| `--vr_min_fraction` | Smallest fraction of a population (e.g. one sex) for which the variance-ratio markers keep every MAC category filled (default 0.1) |
| `--vr_min_expected` | Skip an analysis with fewer variance-ratio markers than this expected in any MAC category (default 60; SAIGE stops below 30) |
| `--step2_genotypes` | Step 2 genotype prefix with `{chr}`. Leave this and `--group_files` unset to stop after step 1 |
| `--group_files` | SAIGE group file path with `{chr}` |
| `--step2_format` | `plink` (default) or `bgen` |
| `--step2_allele_order` | PLINK only: `alt-first` (default) or `ref-first` |
| `--step2_annotations` | Masks, e.g. `lof,missense:lof` |
| `--step2_max_maf` | MAF cutoffs, e.g. `0.0001,0.001,0.01` |
| `--populations` | Labels that exactly match the `POP` column, e.g. `EUR,AFR` |
| `--chromosomes` | Chromosomes for the GRM and step 1, e.g. `1-22` or `21,22`. Use `1-22` for final results. With a whole-genome `--grm_genotypes`, autosomes only |
| `--step2_chromosomes` | Chromosomes for the input checks and steps 2 and 3, e.g. `2,7,11`. Must be in `--chromosomes`, which is the default |
| `--cohort` | Cohort name used in output paths, filenames and `meta`. Letters, numbers, `_`, `.` and `-` only |
| `--outdir` | Output directory |

QC, pruning, variance-ratio and GRM settings are in `nextflow.config`. The four required inputs have
no default, but the `local` and `test` profiles set them to test data. **When using `local` with your
own data, set all four inputs, `--populations` and `--chromosomes`.**

`grm_plink`, `sparse_grm` and `sparse_grm_ids` are reserved for reusing an existing GRM and **have no
effect yet**. In a normal run, the pipeline builds these files and will pass them to later steps itself.

**Caching:** the GRM steps use `--samples`, not the phenotype table. With `-resume`, editing
`--pheno_file` reruns the analysis checks and every step 1 job, but no GRM tasks. Changing `--min_cases` or
`--vr_min_expected` only reruns the analysis checks, plus any analyses that are no longer skipped. Changing
the variance-ratio marker settings (`--vr_n_markers`, `--vr_min_fraction` or the MAC cutoffs) reruns marker
selection, step 0 and every model, but not the hard-call or LD-pruning tasks. Editing a manifest row only reruns the jobs whose
settings changed. Changing the sample file reruns the GRM steps,
so keep phenotypes and covariates out of it. Editing a group file reruns the check and steps 2 and 3 for
that chromosome.

**PLINK files:** steps 2 and 3 stop if the first variant in a step 2 PLINK file is also in the group file.
This avoids [a SAIGE bug](docs/contract.md#step-2-genotypes).

## Running on your own data

```bash
nextflow run main.nf \
    -profile <profile> \
    --cohort my_cohort \
    --samples samples.tsv \
    --pheno_file phenotypes.tsv \
    --phenotypes phenotype_manifest.tsv \
    --grm_genotypes '/data/cohort_chr{chr}' \
    --step2_genotypes '/data/exome_chr{chr}' \
    --group_files '/data/groups_chr{chr}.txt' \
    --populations EUR,AFR \
    --chromosomes 1-22 \
    --outdir results
```

If your genes are on a few chromosomes, keep `--chromosomes 1-22` so the GRM uses the whole genome, and add
`--step2_chromosomes 2,7,11`, for example. Only those chromosomes need step 2 genotypes and group files.
Every gene in those group files is tested, so only include your genes of interest.

Quote paths that contain `{chr}` so the shell does not change it. Add `-resume` to reuse completed tasks.

| Profile | Use |
| --- | --- |
| `local` | Docker on a laptop; defaults to the larger local test data (chromosomes 21 and 22) |
| `aou` | All of Us Researcher Workbench 2.0 (Verily Workbench); has `FILL` values |
| `aou_batch` | Google Batch from an All of Us Jupyter terminal; reads settings from the environment |
| `pmbb` | Placeholder for the Penn LPC cluster; has `FILL` values |
| `test` | Small tracked dataset and resource requests. Add `-stub-run`, or use `-profile local,test` to run with Docker |

## Running in All of Us

1. Copy `params/aou.example.yaml` to `params/aou.yaml` and replace the `FILL` values.
   Git ignores `params/aou.yaml`.
2. Set up one of these profiles:
   - **`aou`:** fill in `conf/aou.config` and follow its notes on mirroring containers. The pipeline
     uses both the SAIGE and plink2 images. Workbench requires workflows from Git to be added in its web UI.
   - **`aou_batch`:** run from a Workbench Jupyter terminal. `conf/aou_batch.config` sets the container
     paths and lists the environment variables it needs.
3. Start with one or two chromosomes before running the full set, for example from a terminal:

```bash
nextflow run main.nf -profile aou_batch -params-file params/aou.yaml --chromosomes 21,22
```

To build the GRM from the whole-genome microarray data instead of srWGS, set `grm_genotypes` to the array
prefix without `{chr}` (for example `<CDR>/microarray/plink/arrays`) and `grm_format: plink`. The `FID`
and `IID` in your sample file must match the array `.fam`, so take them from that file.

This repository is public. Do not commit participant data, workspace bucket paths or project IDs.

## Testing locally

These commands use the small public dataset in [`tests/data`](tests/data/README.md) and work from a
fresh clone:

```bash
# Check the workflow wiring without running the tools
nextflow run main.nf -profile test -stub-run

# Run the current stages with Docker
nextflow run main.nf -profile local,test
```

Use `local,test` in that order. `test,local` uses the larger local dataset with the small dataset's
marker settings.

The commands below use the larger test data in `assets/test/`. Git does not track it, so they will not
work from a fresh clone. You need the chr21 and chr22 PLINK files (`1kg_hg38_chr{chr}`), `samples.txt`,
`dummy_pheno.txt` and `phenotype_manifest.tsv`.

```bash
# Check the workflow wiring without running the tools
nextflow run main.nf -profile local -stub-run

# Run the current stages with Docker
nextflow run main.nf -profile local -resume
```

The `local` profile does not set step 2 inputs, so these runs stop after step 1. The smaller `test` dataset
runs every stage.

Stub runs do not check the data or fit any models.

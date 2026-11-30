# Stage contract

This file describes the pipeline's inputs and outputs. Anything marked **planned** is not available yet.
`--samples`, `--pheno_file`, `--phenotypes` and `--grm_genotypes` are required. The `local` and `test`
profiles set them to test data.

## Reusing a GRM (planned)

There is currently no way to supply outputs from an earlier run; use `-resume` to reuse tasks. These
parameters are reserved for this and **have no effect yet**:

| Parameter | File | Needed by |
| --- | --- | --- |
| `grm_plink` | Merged GRM and variance-ratio markers (PLINK prefix) | Step 1 |
| `sparse_grm` | Sparse GRM (`.mtx`) | Steps 1 and 2 |
| `sparse_grm_ids` | Sample IDs for the sparse GRM | Steps 1 and 2 |

In a normal run, `PREPARE_GRM` creates these files, and channels pass them to later steps. To reuse
them, each population will need its own matching set, so one path per parameter will not be enough.

## Stages

Published paths are relative to `<outdir>/<cohort>/`. Filenames also start with the cohort, so files from
different cohorts stay distinct when they are brought together, for example for META-SAIGE.

In the pipeline, every `meta` map includes `cohort` and `population`, and `meta.id` starts with
`<cohort>_<pop>`. Use `meta.cohort` and `meta.population` to match files; do not split `meta.id`, because
cohort names can contain `_`. `--cohort` must start with a letter or number, then use only letters,
numbers, `_`, `.` or `-`.

| Stage | Status | Inputs | Outputs |
| --- | --- | --- | --- |
| GRM markers | working | Per-chromosome PLINK files (`--grm_genotypes`), sample file (`--samples`) | `grm_markers/<cohort>_<pop>_grm_markers.{bed,bim,fam,log}`, `grm_markers/<cohort>_<pop>.summary.tsv` |
| Step 0: sparse GRM | working | Merged GRM markers | `sparse_grm/<cohort>_<pop>_sparseGRM_*.sparseGRM.mtx`, matching `.sampleIDs.txt`, `<cohort>_<pop>_sparseGRM.log` |
| Step 1: null model | working for binary traits, with `sex` as the only covariate | Phenotype table (`--pheno_file`), phenotype name, sparse GRM and sample IDs, merged GRM markers | `null_model/<cohort>_<pop>_<phenotype>.rda`, matching `.varianceRatio.txt`. Step 2 needs both |
| Step 2: set-based tests | planned | Null model, matching variance ratio file, sparse GRM, genotypes, group files | To be decided |
| Step 3: LD matrices | planned | To be decided | LD matrices for META-SAIGE |
| Export filter | planned | Step 2 results | Results with cells under 20 suppressed |

Check `<cohort>_<pop>.summary.tsv` for `WARNING` lines about low marker counts. They also appear in the run log.

## Genotypes

- Provide one PLINK 1 fileset (`.bed`, `.bim`, `.fam`) for each chromosome in `--chromosomes`.
- Include rare variants, and do not LD-prune the files. The pipeline uses them to select
  variance-ratio markers as well as common GRM markers.
- `FID` and `IID` must match the sample file, and `IID` must match the phenotype table. The GRM steps
  only use autosomes.

## Sample file (`--samples`)

This file sets which samples are in each population's GRM. Use an uncompressed, **tab-delimited** file
with a header and one row per sample. Columns can be in any order:

| Column | Required | Meaning |
| --- | --- | --- |
| `FID` | yes | Family ID, matching the `.fam` file |
| `IID` | yes | Unique sample ID, matching the `.fam` file |
| `POP` | yes | Population label. Samples are used if it exactly matches a value in `--populations` |

```text
FID	IID	POP
HG00096	HG00096	EUR
HG01884	HG01884	AFR
```

- **Keep this file stable.** Any change to it makes `-resume` rerun the GRM steps. Extra columns are
  ignored, but editing them still counts as a change, so keep phenotypes and covariates in `--pheno_file`.
- **Line endings:** use Unix (LF) line endings. Windows (CRLF) line endings also work, because the
  pipeline removes the extra character when it reads this file.
- **Errors:** `HARDCALL_GENOTYPES` stops if a column is missing, or if a population in `--populations`
  has no samples in this file.

## Phenotype table (`--pheno_file`)

This file is used from step 1 onward, so editing it does not rerun the GRM steps. Use an uncompressed,
**tab-delimited** file with a header, one row per sample and **Unix (LF) line endings**. Step 1 gets each
sample's population from the GRM files, not from this table. Extra columns, such as `FID` and `POP`, are
allowed.

| Column | Required | Meaning |
| --- | --- | --- |
| `IID` | yes | Unique sample ID, matching the `.fam` file |
| `sex` | for step 1 | Currently hard-coded as the only covariate. Use **1 = female, 0 = male** (see below) |
| other covariates | planned | For example, `age` or `PC1` to `PC10`. Not used yet |
| phenotypes | for step 1 | One column per phenotype |

### Values and names

- **Missing values:** use `NA`. In step 1, SAIGE drops samples with a missing value in the phenotype or
  any covariate used. Do not use codes such as `-9`: SAIGE can treat them as real values.
- **Binary phenotypes:** use 0 for controls and 1 for cases. Each analysis needs both.
- **Names:** for phenotypes and covariates, start with a letter, then use only letters, numbers, `_`
  or `.`. Avoid R reserved words, such as `TRUE` or `if`. SAIGE uses these names in an R formula,
  so a name like `LDL-C` fails.

The pipeline does not check these phenotype table rules yet.

## Phenotype list (`--phenotypes`)

This is a text file with one phenotype column name per line and no header. Blank lines are ignored.
Step 1 runs once for each phenotype in each population. A manifest with settings for each phenotype is
planned as a replacement.

## Trait types (planned)

The step 1 module is hard-coded to `--traitType=binary`. The trait type will be set explicitly for each
phenotype. Notes for SAIGE 1.3.6:

| | Binary | Quantitative |
| --- | --- | --- |
| Model | Logistic mixed model | Linear mixed model |
| Variance components | `tau[1]` fixed at 1; `tau[2]` estimated | Both estimated |
| `--invNormalize` | Ignored | Optional, off by default |

- SAIGE can fit a 0/1 phenotype as quantitative without an error, so check the trait type.
- `--invNormalize` ranks the raw phenotype within the analysis sample, before adjusting for covariates.
  Effect sizes are then on the transformed scale, so use the same approach across cohorts in a
  meta-analysis.

## Sex-stratified analyses (planned)

Sex-stratified analyses will use SAIGE's built-in options and default coding. The pipeline does not
pass these options yet.

**Code `sex` as 1 = female and 0 = male. This is not PLINK coding**, where 1 = male and 2 = female.
Recode PLINK values in the phenotype table; do not change the `.fam` file.

| Sex | SAIGE default | PLINK `.fam` |
| --- | --- | --- |
| Female | **1** | 2 |
| Male | **0** | 1 |

> **Warning:** With PLINK coding and SAIGE's defaults, `--FemaleOnly=TRUE` selects **males** without an
> error. Compare sample counts with your source data before using the results.

| Analysis | SAIGE options |
| --- | --- |
| All samples | Neither sex-specific option |
| Female only | `--FemaleOnly=TRUE --sexCol=sex` |
| Male only | `--MaleOnly=TRUE --sexCol=sex` |

Never set both `--FemaleOnly` and `--MaleOnly` to `TRUE`.

### Requirements

- **Keep `sex` in the covariate list.** SAIGE drops unused columns before it filters by sex, so it stops
  with an error if `sex` is not a covariate.
- **Include at least one other covariate** that varies within each sex and is not collinear with the
  others, such as age or a PC. SAIGE then drops `sex` from the model as collinear and logs a warning,
  which is expected. With `sex` as the only covariate, step 1 crashes.
- **Use a different output prefix for each analysis.** SAIGE does not add the sex to the names of the
  `.rda` or `.varianceRatio.txt` files.
- **Reuse the population's sparse GRM.** SAIGE subsets it to the samples being analysed.
- **Check the variance-ratio markers.** They are selected using the whole population, but allele counts
  are lower within one sex. SAIGE advises at least 200 markers in each MAC category.

These options were tested directly with SAIGE 1.3.6 on 1000 Genomes AFR samples and simulated
phenotypes, with sex recoded to 1 = female and 0 = male. With `sex` and PCs as covariates, SAIGE
selected the expected 434 females and 458 males for both binary and quantitative traits. This checks
sample selection and that the models run; it is not a statistical validation.

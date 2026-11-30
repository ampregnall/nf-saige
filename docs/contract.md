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
| Step 1: null model | working | Phenotype manifest (`--phenotypes`), phenotype table (`--pheno_file`), sparse GRM and sample IDs, merged GRM markers | `null_model/<cohort>_<pop>_<phenotype>_<stratum>.rda`, matching `.varianceRatio.txt` (step 2 needs both) and `.summary.tsv` |
| Step 2: set-based tests | planned | Null model, matching variance ratio file, sparse GRM, genotypes, group files | To be decided |
| Step 3: LD matrices | planned | To be decided | LD matrices for META-SAIGE |
| Export filter | planned | Step 2 results | Results with cells under 20 suppressed |

In step 1 and later, `meta` also includes `phenotype`, `trait_type` and `stratum`. The stratum is always in
the filename, including `all`.

Check both kinds of `.summary.tsv` file for `WARNING` lines. They also appear in the run log. The step 1
summaries are described under [Step 1 summaries](#step-1-summaries).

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
| phenotypes | yes | One column for each phenotype in the manifest |
| covariates | if used | One column for each covariate in the manifest, for example `age` or `PC1` to `PC10` |
| `sex` | for sex-stratified analyses | Use **1 = female, 0 = male** ([details](#sex-stratified-analyses)) |

### Values and names

- **Missing values:** use `NA`. In step 1, SAIGE drops samples with a missing value in the phenotype or
  any covariate used. Do not use codes such as `-9`: SAIGE can treat them as real values.
- **Binary phenotypes:** use 0 for controls and 1 for cases. Each analysis needs both.
- **Names:** for phenotypes and covariates, start with a letter, then use only letters, numbers, `_`
  or `.`. Avoid R reserved words, such as `TRUE` or `if`. SAIGE uses these names in an R formula,
  so a name like `LDL-C` fails.

The pipeline checks names in the manifest, and the codes in `sex` before each sex-stratified analysis. It
does not check the other phenotype table rules yet, including whether the manifest's columns are in the
table. SAIGE stops if a column is missing, but only after the GRM steps.

## Phenotype manifest (`--phenotypes`)

This **tab-delimited** file has a header and lists the analyses to run. Each row gives one phenotype's
settings, and step 1 fits one model for each row, stratum and population. All six columns are required in
the header, in any order. Extra columns, such as notes, are ignored.

| Column | Value |
| --- | --- |
| `phenotype` | Column name in the phenotype table |
| `trait_type` | `binary` or `quantitative` (see [Trait types](#trait-types)) |
| `inv_normalize` | `TRUE` or `FALSE` for quantitative traits. For binary traits, leave empty or use `NA` or `FALSE` |
| `covariates` | All covariates, separated by commas. Empty or `NA` means none |
| `cat_covariates` | The covariates that are categorical. **List them in `covariates` too.** Empty or `NA` means none |
| `strata` | One or more of `all`, `female` and `male`, separated by commas |

```text
phenotype	trait_type	inv_normalize	covariates	cat_covariates	strata
t2d	binary		sex,age,site,PC1,PC2	site	all,female,male
ldl	quantitative	TRUE	sex,age,PC1,PC2		all
```

- **Different covariates for each stratum:** use a separate row for each stratum. Each phenotype and
  stratum can only be used once, because output names do not include the covariates.
- **Categorical covariates:** use `cat_covariates` for labels, and for numeric codes with no meaningful
  order, such as site numbers. Otherwise, SAIGE treats numeric codes as quantities.
- **Genetic PCs:** the pipeline does not add PCs, so list them explicitly. Ideally, calculate them within
  each population, because PCs from the whole cohort mostly separate populations. The manifest applies to
  every population, so `PC1` should contain each sample's value from its own population's PCs.
- **Excel files:** Windows line endings, quoted cells and blank rows are accepted. Save as tab-delimited
  text, not `.xlsx` or `.csv`.

The manifest is checked before any task starts, and all the problems with its rows are reported together.
The old format, with one phenotype name per line, stops with an error.

## Trait types

`trait_type` must be set for each phenotype. Notes for SAIGE 1.3.6:

| | Binary | Quantitative |
| --- | --- | --- |
| Model | Logistic mixed model | Linear mixed model |
| Variance components | `tau[1]` fixed at 1; `tau[2]` estimated | Both estimated |
| `--invNormalize` | Not passed | Set by `inv_normalize` |

- SAIGE can fit a 0/1 phenotype as quantitative without an error, so check the trait type.
- `--invNormalize` ranks the raw phenotype within the analysis sample, before adjusting for covariates.
  Effect sizes are then on the transformed scale, so use the same approach across cohorts in a
  meta-analysis. In a sex-stratified analysis, the ranking is within that sex.

## Step 1 summaries

Each model has a `<id>.summary.tsv`, which describes the samples SAIGE used:

| Row | Meaning |
| --- | --- |
| `n_samples` | Samples in the model |
| `fam_female`, `fam_male`, `fam_unknown` | Their sex in the `.fam` file |
| `mac_cat<k>_markers` | Variance-ratio markers SAIGE can use in each MAC category |
| `WARNING` | A sex mismatch, fewer than 200 markers in a category, or marker counts that are unavailable |

- **When it runs:** after the model is fitted, so there is no summary if step 1 fails. SAIGE stops if a
  category has fewer than 30 markers and advises at least 200.
- **Marker counts:** MAC is counted in the samples used for that model. SAIGE only keeps some of the
  markers above the highest cutoff, so the last category is usually smaller than the number in the
  merged marker set. Missing genotypes can change the counts slightly.
- **Cutoffs:** marker selection, step 1 and the summaries all use `vr_mac_min_exclude` and
  `vr_mac_max_include`.
- **Small counts:** summaries have exact sample counts and do not suppress small ones. Check your cohort's
  rules before exporting them. The `.rda` files contain individual-level data.

## Sex-stratified analyses

Add `female` or `male` to `strata` in the manifest. The pipeline uses SAIGE's built-in options and default
coding.

**Code `sex` as 1 = female and 0 = male. This is not PLINK coding**, where 1 = male and 2 = female.
Recode PLINK values in the phenotype table; do not change the `.fam` file.

| Sex | SAIGE default | PLINK `.fam` |
| --- | --- | --- |
| Female | **1** | 2 |
| Male | **0** | 1 |

> **Warning:** With PLINK coding and SAIGE's defaults, `--FemaleOnly=TRUE` selects **males** without an
> error. Compare sample counts with your source data before using the results.

| Stratum | SAIGE options |
| --- | --- |
| `all` | Neither sex-specific option |
| `female` | `--FemaleOnly=TRUE --sexCol=sex` |
| `male` | `--MaleOnly=TRUE --sexCol=sex` |

The pipeline has two checks for incorrect sex coding:

- **Before fitting:** a sex-stratified analysis stops if `sex` contains anything except `0`, `1`, `NA` or
  an empty value. This catches PLINK coding.
- **After fitting:** the summary warns if any samples have the other sex in the `.fam` file. This catches
  swapped codes (1 = male, 0 = female), but the run still finishes, so **check the warnings before using
  the results**. It cannot check samples whose sex is missing from the `.fam` file.

### Requirements

The first two are checked in the manifest, but only by name. The pipeline does not check whether the other
covariate is usable.

- **Keep `sex` in the covariate list.** SAIGE drops unused columns before it filters by sex, so it stops
  with an error if `sex` is not a covariate.
- **Include at least one other covariate** that varies within each sex and is not collinear with the
  others, such as age or a PC. SAIGE then drops `sex` from the model as collinear and logs a warning,
  which is expected. With `sex` as the only covariate, step 1 crashes.
- **Check the variance-ratio markers** in the [summary](#step-1-summaries). They are selected using the
  whole population, but allele counts are lower within one sex.

All strata reuse the population's sparse GRM, and SAIGE subsets it to the samples being analysed.

These options were tested directly with SAIGE 1.3.6 on 1000 Genomes AFR samples and simulated
phenotypes, with sex recoded to 1 = female and 0 = male. With `sex` and PCs as covariates, SAIGE
selected the expected 434 females and 458 males for both binary and quantitative traits. This checks
sample selection and that the models run; it is not a statistical validation.

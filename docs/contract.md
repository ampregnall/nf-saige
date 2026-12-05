# Stage contract

This file describes the pipeline's inputs and outputs. Anything marked **planned** is not available yet.
`--samples`, `--pheno_file`, `--phenotypes` and `--grm_genotypes` are required. The `local` and `test`
profiles set them to test data. Steps 2 and 3 also need `--step2_genotypes` and `--group_files`. If neither
is set, the run stops after step 1. The `test` profile sets both.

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
| GRM markers | working | Per-chromosome or whole-genome PLINK 1 or PLINK 2 files (`--grm_genotypes`, `--grm_format`), sample file (`--samples`) | `grm_markers/<cohort>_<pop>_grm_markers.{bed,bim,fam,log}`, `grm_markers/<cohort>_<pop>.summary.tsv` |
| Step 0: sparse GRM | working | Merged GRM markers | `sparse_grm/<cohort>_<pop>_sparseGRM_*.sparseGRM.mtx`, matching `.sampleIDs.txt`, `<cohort>_<pop>_sparseGRM.log` |
| Analysis checks | working | Phenotype manifest, phenotype table, sparse GRM sample IDs, population MACs of the step 1 markers | `null_model/<cohort>_<pop>.analysis_checks.tsv` |
| Step 1: null model | working | Phenotype manifest (`--phenotypes`), phenotype table (`--pheno_file`), sparse GRM and sample IDs, merged GRM markers | `null_model/<cohort>_<pop>_<phenotype>_<stratum>.rda`, matching `.varianceRatio.txt` (step 2 needs both) and `.summary.tsv` |
| Step 2 input check | working | Step 2 genotypes, group files, sample file | `step2_checks/<cohort>_chr<chr>.step2_inputs.tsv` |
| Step 2: set-based tests | working | Null model and its variance ratio file, the population's sparse GRM, step 2 genotypes, group files | `set_tests/<step 1 id>_chr<chr>.set_tests.txt`, `.markerList.txt` and `.set_singleAssoc.txt` |
| Step 2: single-variant tests for META-SAIGE | working | The same as the set-based tests | `single_variant/<step 1 id>_chr<chr>.single_variant.txt` |
| Step 3: LD matrices | working | Step 2 genotypes, group files, the population's samples | `ld_matrices/<cohort>_<pop>_chr<chr>/` |
| Combined tables | working | Analysis checks, step 1 summaries and set-based test results | `combined/<cohort>.analysis_checks.tsv`, `.null_model_summary.tsv` and `.set_tests.tsv` (see [Combined tables](#combined-tables)) |
| Export filter | planned | Step 2 results | Results with cells under 20 suppressed |

In step 1 and later, `meta` also includes `phenotype`, `trait_type` and `stratum`. The stratum is always in
the filename, including `all`.

In steps 2 and 3, `meta` also includes `chromosome`. Step 3 is not specific to a phenotype, so its `meta`
has no phenotype, trait type or stratum.

Check the `.summary.tsv` and `.step2_inputs.tsv` files for `WARNING` lines. They also appear in the run log. The step 1
summaries are described under [Step 1 summaries](#step-1-summaries), and the GRM marker summaries under
[Variance-ratio markers](#variance-ratio-markers).

## Genotypes

- Provide either one fileset for each chromosome in `--chromosomes` (a prefix with `{chr}`), or one
  whole-genome fileset (a prefix without `{chr}`, for example a microarray file). From a whole-genome
  fileset the GRM steps keep the chromosomes in `--chromosomes`, which must then be autosomes (`1-22`).
  Both layouts give the same GRM markers for the same variants. Use either PLINK 1 (`.bed`, `.bim`, `.fam`;
  `--grm_format plink`, the default) or PLINK 2 (`.pgen`, `.pvar` or `.pvar.zst`, `.psam`; `--grm_format pgen`).
  PLINK 2 files are much smaller for sequencing data. The GRM steps keep their own working files in
  PLINK 2 and give SAIGE PLINK 1 files, so the output is the same for both formats.
- If the `.psam` has no `FID` column, samples are matched by `IID` alone and the `FID` column of the
  sample file is not used. In the merged GRM marker files, `FID` is then `0`.
- Include rare variants, and do not LD-prune the files. The pipeline uses them to select
  variance-ratio markers as well as common GRM markers.
- `FID` and `IID` must match the sample file, and `IID` must match the phenotype table. The GRM steps
  only use autosomes.

### Step 2 genotypes

`--step2_genotypes` is a prefix containing `{chr}`, with one set of files for each chromosome in
`--step2_chromosomes` (default: every chromosome in `--chromosomes`). These can be
different from the GRM genotypes, for example exome data.

| `--step2_format` | Files | Allele order |
| --- | --- | --- |
| `plink` (default) | `<prefix>.bed`, `.bim`, `.fam` | `--step2_allele_order`: `alt-first` (default) if A1, `.bim` column 5, is the ALT allele, otherwise `ref-first` |
| `bgen` | `<prefix>.bgen`, `.bgen.bgi`, `.sample` | Must be `ref-first` |

- **Samples:** every sample in a null model needs step 2 genotypes, or step 2 stops. Step 3 also needs them
  for every sample in the GRM genotypes. If the two genotype sets have different samples, only include
  people who are in both in the sample file. The input check warns if any are missing.
- **BGEN sample files:** SAIGE needs four columns and two header lines, or one column and no header.
- **First variant in a PLINK file:** the first variant (row 1 of the `.bim`) must not be in the group file,
  or the input check stops the run. SAIGE 1.3.6 does not move to the start of the file before reading this
  variant. If it has already read others, it **uses another variant's genotypes without an error**. This
  happens if the variant's gene has p < 0.05, because the fast tests read that gene again, or if the
  variant is in more than one gene. To fix it, remove the variant from the group file or use BGEN.

## Variance-ratio markers

SAIGE-GENE+ estimates a variance ratio for each minor allele count (MAC) category in step 1
(`vr_mac_min_exclude` and `vr_mac_max_include`; by default `10 < MAC <= 20.5` and `MAC > 20.5`). It stops
with `number of genetic variants in ... is lower than 30` if a category has fewer than 30 markers, and
advises at least 200.

Markers are selected once per population, but SAIGE counts MAC again in the samples of each model. A model
with a fraction f of the population (for example one sex, or a phenotype with missing values) sees a MAC of
about f times the population MAC. Markers chosen just inside a category would then fall out of it. So the
markers are chosen from tiers, one per doubling of MAC, with the same number in each:

- **Tiers:** tier j covers population MACs above `base * 2^(j-1)` and up to `base * 2^j`, where `base` is
  the lowest cutoff, up to the highest upper cutoff / `vr_min_fraction` (default 0.1, so 10 to 205 with the
  default cutoffs: five tiers). `vr_n_markers` (default 1000) are taken at random from each tier.
- **Above the last cutoff:** another `vr_n_markers` at random from all variants above the last lower cutoff,
  for SAIGE's open-ended category.
- **Result:** for any model with at least `vr_min_fraction` of the population, each category with a 2-fold
  MAC range gets roughly the same number of markers. The LD-pruned common SNPs are also in the marker set,
  and count towards the categories they fall in. `--minMAFforGRM` keeps the rare markers out of the GRM.
- **Before step 1:** [analysis checks](#analysis-checks) estimate the counts for each model, and skip a model
  in which a category would be too small.
- **Changing these settings** reselects the markers, so it reruns step 0 and every model. The hard-call and
  LD-pruning tasks are reused.

`grm_markers/<cohort>_<pop>.summary.tsv` lists, for each tier, its MAC range (`vr_tier<j>_mac`, lower bound
excluded), the variants available and the number selected, then the same for `vr_top`. A `WARNING` line
means a pool had fewer variants than `vr_n_markers`. That is expected in small datasets, such as the test
data, but in a biobank it may mean the input files have few rare variants.

## Group files (`--group_files`)

This is a path containing `{chr}`, with one SAIGE group file for each chromosome in `--step2_chromosomes`.
Each gene has a `var` line, an `anno` line and, optionally, a `weight` line, separated by spaces or tabs:

```text
GENE1 var chr21:5090094:C:T chr21:5097898:C:T
GENE1 anno lof missense
```

- **Variant IDs:** for PLINK, they must exactly match the `.bim` IDs. For BGEN, they can match the variant
  ID or `chr:pos:ref:alt`.
- **Genes:** each name can appear once, using only letters, numbers, `_`, `.` and `-`, because names are
  used in filenames. A variant can be in several genes, but only once in each.
- **Masks (`--step2_annotations`):** separate masks with commas, and labels within a mask with `:`. Labels
  must match the group file exactly. For example, `lof` does not match `pLoF`.
- **MAF cutoffs (`--step2_max_maf`):** one or more values, separated by commas. Both settings can also be
  YAML lists.

SAIGE skips variants and labels that do not match, and only reports unmatched variants in its log. Before
steps 2 and 3, the input check therefore:

- **stops** if a group file is not valid, none of its variants or labels match, or a matching variant ID
  is repeated in the genotypes
- **warns** if only some variants, labels or samples match, or if the PLINK alleles look reversed. It can
  only check allele order if the IDs are `chr:pos:ref:alt`.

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
- **Errors:** the run stops at launch if a column is missing or repeated, or if the file starts with a byte
  order mark (BOM). `HARDCALL_GENOTYPES` stops if a population in `--populations` has no samples.

## Phenotype table (`--pheno_file`)

This file is used from step 1 onward, so editing it does not rerun the GRM steps. Use an uncompressed,
**tab-delimited** file with a header and one row per sample. Unix (LF) line endings are best, but Windows
(CRLF) line endings also work. Step 1 gets each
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
- **Binary phenotypes:** use 0 for controls and 1 for cases. Any other value stops the run before step 1.
  Analyses with [too few cases](#analysis-checks) or no controls are skipped.
- **Names:** for phenotypes and covariates, start with a letter, then use only letters, numbers, `_`
  or `.`. Avoid R reserved words, such as `TRUE` or `if`. SAIGE uses these names in an R formula,
  so a name like `LDL-C` fails.

At launch, the pipeline checks the names in the manifest and the table's header. It stops if a column used
in the manifest is missing, any column name is repeated, or the file starts with a byte order mark (BOM).
Before step 1, it also checks the values of binary phenotypes, and of `sex` if there are sex-stratified
analyses. It does not check the other values in the table yet.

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

## Analysis checks

Before step 1, the pipeline checks every analysis (population, phenotype and stratum), and skips those that
step 1 could not fit. The rest of the run continues.

- **Who is counted:** the samples SAIGE would use. They have no missing phenotype or covariates, are in the
  population's sparse GRM and, for sex-stratified analyses, have that sex.
- **Binary traits:** skipped with fewer than `--min_cases` cases (default 50) or with no controls. SAIGE 1.3.6
  stops with an error if there are no cases or no controls. With no cases, the error is
  `missing value where TRUE/FALSE needed`.
- **Every trait:** skipped if fewer than `vr_min_expected` (default 60) [variance-ratio
  markers](#variance-ratio-markers) are expected in any MAC category. SAIGE stops below 30. In practice this
  skips models with only a small fraction of the population, well below `vr_min_fraction`.
- **Expected marker counts:** a marker with population MAC M is expected to have Binomial(M, n / N) minor
  alleles in a model with n of the population's N samples, folded if that allele is the more common one
  there. Summing the probability of each category over the markers gives the expected count. This assumes
  that being in the model does not depend on these genotypes, and ignores missing genotypes. On the test
  data it was within about 3% of the actual counts, for random subsets down to 5% of a population. The
  [step 1 summary](#step-1-summaries) reports SAIGE's actual counts.
- **Results:** `<cohort>_<pop>.analysis_checks.tsv` has a row for every analysis, with its `status` (`run`
  or `skip`), `reason` (the first that applies: `no samples`, `too few cases`, `no controls` or
  `too few variance-ratio markers`), `n_samples`, `fraction` of the population, case and control counts
  (`NA` for quantitative traits), and `vr_cat<k>_expected` for each category. Skipped analyses have no
  step 1 or 2 results. The run log names up to five skipped analyses per population, without their counts.
- **Choosing a minimum:** 50 cases is a starting point, not a SAIGE requirement or a guarantee of enough
  power. The number of controls is not checked, except that there must be at least one.
- **Errors:** the run stops if no IIDs match the GRM, or if a binary phenotype or `sex` has an invalid code.
  These are not treated as too few cases.
- **Caching:** the checks do not change step 1's inputs. Changing `--min_cases` or `vr_min_expected` only
  reruns the checks, plus any analyses that are no longer skipped. Step 3 still runs for every population,
  because LD matrices are not specific to a phenotype.

## Step 1 summaries

Each model has a `<id>.summary.tsv`, which describes the samples SAIGE used:

| Row | Meaning |
| --- | --- |
| `n_samples` | Samples in the model |
| `fam_female`, `fam_male`, `fam_unknown` | Their sex in the `.fam` file |
| `mac_cat<k>_markers` | Variance-ratio markers SAIGE can use in each MAC category |
| `WARNING` | A sex mismatch, fewer than 200 markers in a category, or marker counts that are unavailable |

- **When it runs:** after the model is fitted, so there is no summary if step 1 fails. SAIGE stops if a
  category has fewer than 30 markers and advises at least 200. The [analysis checks](#analysis-checks)
  estimate these counts before step 1.
- **Marker counts:** MAC is counted in the samples used for that model. SAIGE only keeps some of the
  markers above the highest cutoff, so the last category is usually smaller than the number in the
  merged marker set. Missing genotypes can change the counts slightly.
- **Cutoffs:** marker selection, the analysis checks, step 1 and the summaries all use `vr_mac_min_exclude`
  and `vr_mac_max_include`.
- **Small counts:** summaries and analysis check tables have exact sample counts and do not suppress small ones. Check your cohort's
  rules before exporting them. The `.rda` files contain individual-level data.

## Step 2 and 3 results

| File | Contents |
| --- | --- |
| `set_tests/<id>.set_tests.txt` | Burden, SKAT and SKAT-O results for each gene, mask and MAF cutoff |
| `set_tests/<id>.markerList.txt` | Variants in each test |
| `set_tests/<id>.set_singleAssoc.txt` | SAIGE's single-variant results from the set-based tests. **Do not use in META-SAIGE** |
| `single_variant/<id>.single_variant.txt` | Results for each group file variant with a MAC of at least 0.5. **Use this file in META-SAIGE** |

If no variants qualify for any set-based test, `.set_tests.txt` has no results and the other two files
may be empty.

- **Settings:** step 2 uses the same MAC cutoffs as step 1, `--LOCO=FALSE` and SAIGE's fast tests. Firth
  correction is only used for binary traits. With SKAT-O, it only changes single-variant effect sizes,
  not burden effect sizes.
- **Two single-variant files:** in `set_singleAssoc.txt`, SAIGE combines variants with a MAC of 10 or less
  into `UR` rows and repeats variants that are in more than one gene. META-SAIGE needs one result for each
  variant, and it does not report an error for either problem. The two files can have slightly different
  variances for variants with p < 0.05.

### Combined tables

`combined/` has one table of each type for the whole cohort. The separate files are still published.

| File | Rows | Columns added |
| --- | --- | --- |
| `<cohort>.set_tests.tsv` | Every row of every `.set_tests.txt` file | `cohort`, `population`, `phenotype`, `stratum`, `chromosome` |
| `<cohort>.analysis_checks.tsv` | One per analysis, including those that were skipped | `cohort`, `population` |
| `<cohort>.null_model_summary.tsv` | One per null model. `WARNING` lines are joined in `warnings` | `cohort` |

- **Set-based tests:** use all of the added columns, as well as `Region`, `Group` and `max_MAF`, to identify
  a test. SAIGE's `Cauchy` rows combine a gene's tests, and are kept. Filter on `Group` to separate them.
- **Different columns:** columns are matched by name, and are `NA` for files that do not have them. For
  example, SAIGE's case and control counts are only in binary trait results. Other values are not changed.
- **No results:** files with no results add no rows. A table is not made if its stage did not run, for
  example if the step 2 inputs are not set.
- **Not combined:** META-SAIGE needs separate single-variant results and LD matrices. Marker lists and
  `set_singleAssoc.txt` are large, so they are also kept separate.
- **Populations and strata:** results are listed together, not meta-analysed. The `all` stratum includes
  the same people as `female` and `male`.

### LD matrices

Each `ld_matrices/<cohort>_<pop>_chr<chr>/` folder has a `marker_info.txt` file, and a matrix file for each
gene that has variants. For META-SAIGE, use:

| META-SAIGE input | Value |
| --- | --- |
| `gwas_path` | `single_variant/<id>.single_variant.txt` |
| `info_path` (R) or `--info_file_path` (command line) | `ld_matrices/<ld id>/<ld id>.marker_info.txt` |
| `gene_file_prefix` | `ld_matrices/<ld id>/<ld id>_` |

`<ld id>` is `<cohort>_<pop>_chr<chr>`, for the same population and chromosome as the `gwas_path` file.

- **Format:** SAIGE 1.3.6 writes one file for all genes, with only the lower half of each matrix.
  META-SAIGE's code reads a file for each gene and needs the full matrix, so the pipeline converts them.
  The values were checked against the genotypes, and the layout against META-SAIGE's code and example
  data. **Running META-SAIGE with these files has not been tested.** Its code also skips matrix files
  with only one line, which includes genes with one variant.
- **Samples and variants:** the matrices use all of the population's samples in the GRM genotypes, every
  label in any mask and the highest MAF cutoff. All of the population's phenotypes and strata share them.
- **Phenotypes with fewer samples:** META-SAIGE uses these matrices for correlations between variants, not
  for variances. Its authors tested two traits, and found that results stayed broadly consistent if the
  phenotype's samples were more than about 45% of those in the matrices
  ([Meta-SAIGE paper](https://doi.org/10.1038/s41588-025-02403-y)). Check the sample counts for
  sex-specific analyses and phenotypes with a lot of missing data. They did not test subsets by sex or
  with different ancestry.
- **Small counts:** step 2 and 3 results include exact counts, including genotype counts for cases and
  controls. Small counts are not suppressed, so check your cohort's rules before exporting anything.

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
- **Variance-ratio markers:** allele counts are lower within one sex. Markers are
  [selected](#variance-ratio-markers) so that a stratum with half the population keeps every MAC category
  filled, and the [analysis checks](#analysis-checks) skip a stratum if one would not be.

All strata reuse the population's sparse GRM, and SAIGE subsets it to the samples being analysed.

These options were tested directly with SAIGE 1.3.6 on 1000 Genomes AFR samples and simulated
phenotypes, with sex recoded to 1 = female and 0 = male. With `sex` and PCs as covariates, SAIGE
selected the expected 434 females and 458 males for both binary and quantitative traits. This checks
sample selection and that the models run; it is not a statistical validation.

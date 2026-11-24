# Stage contract

Each stage reads only the files listed under its inputs, so stages can be built,
run and rerun one at a time. A later stage never recomputes an earlier one: pass the
earlier outputs with the skip parameter instead.

| Stage | Inputs | Outputs (under `<outdir>/<cohort>/`) | Skip parameter for later stages |
| --- | --- | --- | --- |
| smoke | PLINK fileset (`--grm_plink`) | `smoke/smoke_report.txt` | none |
| step 0: sparse GRM | PLINK fileset of LD-pruned common variants (`--grm_plink`) | `step0_sparse_grm/*.sparseGRM.mtx`, `*.sparseGRM.mtx.sampleIDs.txt`, log | `--sparse_grm`, `--sparse_grm_ids` |
| step 1: null model | phenotype table, sparse GRM, PLINK fileset for variance ratio | `step1_null/<pheno>.rda`, `<pheno>.varianceRatio.txt` | `--null_model_dir` (planned) |
| step 2: gene tests | null models, genotypes, group files | `step2_gene/<pheno>.txt` | none |
| export filter | step 2 results | `export/<pheno>.txt` with cells under 20 suppressed | none |

## Standard phenotype table (step 1 onward)

Tab-delimited, one row per sample, produced by the project repo (not this pipeline):

| Column | Meaning |
| --- | --- |
| `IID` | sample ID matching the genotype files |
| covariates | for example `age`, `sex`, `PC1`…`PC10` |
| phenotypes | one column per trait; binary coded 0/1, missing as `NA` |

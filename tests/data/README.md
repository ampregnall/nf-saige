# Small test dataset

A small dataset (about 4 MB) for checking that the pipeline runs. **It does not validate results:**
the phenotypes are simulated with no genetic effects, and the variants are not a random sample.

## Contents

| File | Contents |
| --- | --- |
| `test_chr{21,22}.{bed,bim,fam}` | 800 samples and 7,000 variants per chromosome |
| `samples.tsv` | `FID`, `IID` and `POP` for each sample, used by the GRM steps |
| `phenotypes.tsv` | Simulated phenotypes and covariates, used by step 1 |
| `phenotype_manifest.tsv` | Ten analyses per population: both trait types, with and without inverse normalization, covariates and sex strata |
| `groups_chr{21,22}.txt` | SAIGE group files: 12 made-up genes per chromosome with random annotations. The first two genes overlap |
| `invalid/` | Input files that each have one problem, for testing input checks |
| `SHA256SUMS` | Checksums of the data files |

- **Samples:** 400 AFR and 400 EUR, each with 200 females, 200 males and 60 parent-child trios.
- **Variants:** chosen to cover a range of minor allele counts (MACs). The classes are in `make_test_data.py`.
- **Sex:** `phenotypes.tsv` uses SAIGE's default coding (**1 = female, 0 = male**). The `.fam` files use
  PLINK coding (1 = male, 2 = female).
- **Real data:** genotypes, sample IDs, family relationships, sex and population labels.
- **Simulated data:** everything else, including `PC1` and `PC2`, which are not genetic PCs.
- **Traits:** `bin_pheno1`, `bin_pheno2`, `cont_pheno1` and `cont_pheno2` (skewed).
- **Covariates:** `age`, `site` (categorical), `PC1` and `PC2`.
- **Missing values (`NA`):** in `bin_pheno2`, `cont_pheno2` and `age`.

| File in `invalid/` | Problem |
| --- | --- |
| `missing_code_minus9.tsv` | `-9` used for missing values in `cont_pheno1` |
| `sex_plink_coding.tsv` | Sex uses PLINK coding |
| `duplicate_iid.tsv` | One sample appears twice |
| `no_sex_column.tsv` | No `sex` column |
| `crlf_pop_last.tsv` | Windows line endings, with `POP` as the last column |
| `unsafe_column_name.tsv` | A phenotype is named `LDL-C` |
| `phenotypes_not_in_table.tsv` | A phenotype manifest that lists `bin_pheno3`, which is not in the table |

## Running the pipeline

From the repository root:

```bash
# Check the workflow wiring without running the tools
nextflow run main.nf -profile test -stub-run

# Run the current stages with Docker
nextflow run main.nf -profile local,test
```

Use `local,test` in that order. `test,local` uses the larger local dataset with the small dataset's
marker settings.

The `test` profile runs every stage, with lower marker counts and higher step 2 MAF cutoffs for this small
dataset. Do not use those settings for real analyses. Steps 2 and 3 use the same genotypes as the GRM.

SAIGE 1.3.6 step 1 was also run directly on all 24 combinations of population, sex group (all, female,
male) and trait, adjusting for `sex`, `age`, `site`, `PC1` and `PC2`. All 24 models ran, with at least
261 markers in each MAC category. With half as many samples, one sex-specific model failed, so rerun
all 24 if you change the samples, variants or seed.

## Rebuilding

You need Python 3.8 or later and plink2. These files were built with plink2 v2.0.0-b.1.4. Download the
hg38 "1000 Genomes phase 3" files from the
[plink2 resources page](https://www.cog-genomics.org/plink/2.0/resources):

| Source file | SHA-256 |
| --- | --- |
| `all_hg38.pgen.zst` | `61112b5cda8ca9738f81c4d98aff8f6fbdc9f3f177fe6d0870077bcb5b6a8fa3` |
| `all_hg38_rs.pvar.zst` | `97918592622fd548cd2c5d28b58c828c62bc9e60cf89d59e8bab3ce68c168470` |
| `hg38_corrected.psam` | `727a01b637d5e1ef02516a53069dc552b1fa46f442004ad50ea3d069c7741cdd` |

```bash
plink2 --zst-decompress all_hg38.pgen.zst all_hg38.pgen   # about 9.5 GB
python3 tests/make_test_data.py --pgen all_hg38.pgen \
    --pvar all_hg38_rs.pvar.zst --psam hg38_corrected.psam
cd tests/data && shasum -a 256 -c SHA256SUMS
```

The script overwrites its own files in `tests/data`. Use `--out` to write them somewhere else. Sample
and variant choices depend only on the source files, script settings and seed.

## Source and acknowledgement

The genotypes are a subset of the 1000 Genomes 30x GRCh38 data (3,202 samples). Please cite:

> Byrska-Bishop M, et al. High-coverage whole-genome sequencing of the expanded 1000 Genomes Project
> cohort including 602 trios. *Cell* 2022;185(18):3426-3440.e19. doi:10.1016/j.cell.2022.08.004

The [data reuse statement](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/20200526_1000G_2504plus698_high_cov_data_reuse_README.txt)
covers the full set "or subset thereof". It asks users to cite the preprint
(doi:10.1101/2021.02.06.430068) until the paper is published, and to acknowledge the source:

- Cell lines/DNA samples were obtained from the NIGMS Human Genetic Cell Repository at the Coriell
  Institute for Medical Research. The statement lists the relevant sample IDs; the IDs used here are in
  the `.fam` files.
- "These data were generated at the New York Genome Center with funds provided by NHGRI Grants
  3UM1HG008901-03S1 and 3UM1HG008901-04S2."

The statement does not name a data licence. **Never add participant data from All of Us, PMBB, UK
Biobank or any other controlled-access source, even as a subset.**

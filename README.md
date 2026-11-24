# nf-biobank-assoc

Cohort-agnostic association pipeline for biobank data, built one SAIGE-GENE+ stage at a time.
The same code runs in All of Us, PMBB and later UK Biobank. Only the config profile changes.

Phenotype extraction stays in each project repo. This pipeline starts from standard inputs:
genotypes, a phenotype table and group files (see `docs/contract.md`).

## Status

| Stage | Status |
| --- | --- |
| smoke test | ready |
| step 0: sparse GRM | ready |
| step 1: null model | next |
| step 2: gene tests | planned |
| export filter (cells under 20) | planned |

## Running in All of Us (Researcher Workbench 2.0)

1. **Mirror the SAIGE container** to an Artifact Registry repository in your workspace project,
   then set `docker.registry` in `conf/aou.config`.
2. **Fill in** the `FILL` values in `conf/aou.config` (bucket, project ID) and copy
   `params/aou.example.yaml` to `params/aou.yaml`.
3. **Create the workflow** in the Workbench web UI from this Git repository.
   Workbench requires Git-hosted workflows to be added through the UI.
4. **Run the smoke test:** `-profile aou`, `run: smoke`. Check `results/<cohort>/smoke/smoke_report.txt`
   for sample and variant counts and the SAIGE version.
5. **Run step 0:** set `run: grm` and launch. This is the long job; start it as soon as the smoke test passes.

## Step 0 input

Step 0 needs a PLINK fileset of LD-pruned, common (MAF ≥ 1%), high-quality autosomal variants
in the samples you will analyze. Build it once per cohort and ancestry, for example:

```bash
plink2 --bfile <genotypes> --keep <samples.txt> \
  --autosome --maf 0.01 --geno 0.05 --hwe 1e-6 \
  --indep-pairwise 500 50 0.2 --out pruned
plink2 --bfile <genotypes> --keep <samples.txt> \
  --extract pruned.prune.in --make-bed --out <cohort>_pruned
```

## Testing locally

```bash
nextflow run main.nf -profile test -stub-run --run smoke
nextflow run main.nf -profile test -stub-run --run grm
```

`-stub-run` checks the wiring without running SAIGE.

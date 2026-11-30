#!/usr/bin/env python3
"""
Build the small test dataset in tests/data from the public 1000 Genomes hg38 release.

Needs Python 3.8+ (standard library only) and plink2. See tests/data/README.md for the
source files. Every "random" choice is a SHA-256 hash of the seed and an ID, so the same
source files and seed give the same selections on any machine.

    plink2 --zst-decompress all_hg38.pgen.zst all_hg38.pgen
    python3 tests/make_test_data.py --pgen all_hg38.pgen \
        --pvar all_hg38_rs.pvar.zst --psam hg38_corrected.psam

Genotypes, sample IDs, sex and population labels are real public data.
Phenotypes and covariates (including PC1 and PC2) are simulated, with no genetic effects.
"""

import argparse
import hashlib
import math
import shutil
import subprocess
import tempfile
from pathlib import Path

POPS = ["AFR", "EUR"]
CHROMS = ["21", "22"]
# With half as many samples, a sex-specific quantitative fit failed: SAIGE estimated the
# residual variance as 0. Rerun all sex-specific fits if you reduce these numbers.
N_PER_SEX = 200        # per population
N_TRIOS = 60           # per population: related pairs for the sparse GRM
MALE, FEMALE = "1", "2"  # PLINK coding, as in the .psam and .fam

# Variants per chromosome. MAC is counted within each population's selected samples.
# Classes are filled in this order, and a variant is used only once.
QUOTAS = [
    ("common_both", 2500),   # MAF >= 5% in both populations: GRM markers
    ("low_AFR", 1000),       # MAC 11-20 in AFR: first variance-ratio category
    ("low_EUR", 1000),       # MAC 11-20 in EUR
    ("rare", 1200),          # MAC <= 10 in both populations: for later set-based tests
    ("other", 1300),         # anything else
]

SAMPLE_COLUMNS = ["FID", "IID", "POP"]
PHENO_COLUMNS = ["FID", "IID", "POP", "sex", "age", "site", "PC1", "PC2",
                 "bin_pheno1", "bin_pheno2", "cont_pheno1", "cont_pheno2"]


N_GENES, GENE_SIZE = 12, 60   # made-up genes per chromosome, and variants in each

MANIFEST_COLUMNS = ["phenotype", "trait_type", "inv_normalize", "covariates", "cat_covariates", "strata"]
# Both trait types, with and without inverse normalization. Covariates: several, categorical and none.
MANIFEST = [
    ["bin_pheno1", "binary", "", "sex,age,site,PC1,PC2", "site", "all,female,male"],
    ["bin_pheno2", "binary", "", "", "", "all"],
    ["cont_pheno1", "quantitative", "FALSE", "sex,age,PC1,PC2", "", "all,female,male"],
    ["cont_pheno2", "quantitative", "TRUE", "sex,age,site,PC1,PC2", "site", "all,female,male"],
]


class Hasher:
    def __init__(self, seed):
        self.seed = seed

    def unit(self, *key):
        """A number strictly between 0 and 1 that depends only on the seed and key."""
        text = ":".join([str(self.seed), *map(str, key)])
        return (int.from_bytes(hashlib.sha256(text.encode()).digest()[:6], "big") + 0.5) / 2 ** 48

    def normal(self, *key):
        u, v = self.unit(*key, "u"), self.unit(*key, "v")
        return math.sqrt(-2 * math.log(u)) * math.cos(2 * math.pi * v)

    def order(self, items, *key):
        return sorted(items, key=lambda item: (self.unit(*key, item), item))


def read_psam(path):
    with open(path) as handle:
        header = handle.readline().lstrip("#").split()
        return [dict(zip(header, line.split())) for line in handle if line.strip()]


def pick_samples(people, pop, rng):
    """N_TRIOS non-overlapping trios plus unrelated founders, with equal numbers of each sex."""
    group = {p["IID"]: p for p in people if p["SuperPop"] == pop and p["SEX"] in (MALE, FEMALE)}
    parents = {p[k] for p in people for k in ("PAT", "MAT")} - {"0"}
    children = [i for i, p in group.items() if p["PAT"] in group and p["MAT"] in group]

    chosen = set()
    n_children = {MALE: 0, FEMALE: 0}
    for child in rng.order(children, pop, "trio"):
        trio = {child, group[child]["PAT"], group[child]["MAT"]}
        sex = group[child]["SEX"]
        if trio & chosen or n_children[sex] >= N_TRIOS // 2:
            continue
        if any(group[i]["PAT"] != "0" or group[i]["MAT"] != "0" for i in trio - {child}):
            continue  # keep simple two-generation families
        chosen |= trio
        n_children[sex] += 1
    if sum(n_children.values()) != N_TRIOS:
        raise SystemExit(f"{pop}: found {n_children} children, expected {N_TRIOS} trios")

    unrelated = [i for i, p in group.items()
                 if p["PAT"] == "0" and p["MAT"] == "0" and i not in parents]
    for sex in (MALE, FEMALE):
        need = N_PER_SEX - sum(group[i]["SEX"] == sex for i in chosen)
        pool = rng.order([i for i in unrelated if group[i]["SEX"] == sex], pop, "unrelated")
        if len(pool) < need:
            raise SystemExit(f"{pop}: not enough unrelated samples with sex {sex}")
        chosen |= set(pool[:need])
    return [group[i] for i in sorted(chosen)]


def read_counts(path):
    """{variant ID: (minor allele count, allele count)} from plink2 --freq counts"""
    with open(path) as handle:
        col = {name: i for i, name in enumerate(handle.readline().lstrip("#").split())}
        counts = {}
        for line in handle:
            f = line.split()
            alt, total = int(f[col["ALT_CTS"]]), int(f[col["OBS_CT"]])
            counts[f[col["ID"]]] = (min(alt, total - alt), total)
    return counts


def classify(mac, total):
    if all(mac[p] >= 0.05 * total[p] for p in POPS):
        return "common_both"
    if all(mac[p] <= 10 for p in POPS):
        return "rare"
    for pop in POPS:
        if 11 <= mac[pop] <= 20:
            return f"low_{pop}"
    return "other"


def pick_variants(counts, chrom, rng):
    classes = {name: [] for name, _ in QUOTAS}
    for vid in counts[POPS[0]]:
        if vid.split(":")[0] != f"chr{chrom}":
            continue
        mac = {p: counts[p][vid][0] for p in POPS}
        total = {p: counts[p][vid][1] for p in POPS}
        classes[classify(mac, total)].append(vid)
    chosen = []
    for name, quota in QUOTAS:
        if len(classes[name]) < quota:
            raise SystemExit(f"chr{chrom}: {len(classes[name])} {name} variants, need {quota}")
        chosen += rng.order(classes[name], "variant", name)[:quota]
    return chosen


def simulate(samples, rng):
    rows = []
    for p in samples:
        iid = p["IID"]
        female = int(p["SEX"] == FEMALE)  # SAIGE defaults: 1 = female, 0 = male
        age = 30 + int(40 * rng.unit("age", iid))
        z = (age - 50) / 12
        rows.append({
            "FID": iid, "IID": iid, "POP": p["SuperPop"], "sex": female, "age": age,
            "site": "ABC"[int(3 * rng.unit("site", iid))],
            "PC1": f"{rng.normal('PC1', iid):.5f}", "PC2": f"{rng.normal('PC2', iid):.5f}",
            "cont_pheno1": f"{0.3 * z + 0.2 * female + rng.normal('cont1', iid):.5f}",
            # Skewed, so inverse normalization makes a visible difference
            "cont_pheno2": f"{math.exp(0.2 * z + 0.6 * rng.normal('cont2', iid)):.5f}",
            "_bin_pheno1": 0.3 * z + rng.normal("bin1", iid),
            "_bin_pheno2": -0.3 * z + rng.normal("bin2", iid),
        })

    # Fixed case fractions in every population x sex group, so no group is short of cases
    for name, fraction in (("bin_pheno1", 0.3), ("bin_pheno2", 0.4)):
        for pop in POPS:
            for sex in (0, 1):
                group = [r for r in rows if r["POP"] == pop and r["sex"] == sex]
                group.sort(key=lambda r: (-r["_" + name], r["IID"]))
                n_cases = round(fraction * len(group))
                for rank, row in enumerate(group):
                    row[name] = int(rank < n_cases)

    # bin_pheno1 and cont_pheno1 are complete; the others and age have missing values
    for name, rate in (("bin_pheno2", 0.05), ("cont_pheno2", 0.05), ("age", 0.02)):
        for row in rows:
            if rng.unit("missing", name, row["IID"]) < rate:
                row[name] = "NA"
    return rows


def write_table(path, rows, columns=PHENO_COLUMNS, eol="\n"):
    lines = ["\t".join(columns)] + ["\t".join(str(r[c]) for c in columns) for r in rows]
    Path(path).write_bytes((eol.join(lines) + eol).encode())


def write_manifest(path, manifest):
    write_table(path, [dict(zip(MANIFEST_COLUMNS, row)) for row in manifest], MANIFEST_COLUMNS)


def write_groups(path, bim, chrom, rng):
    """A SAIGE group file with made-up genes: blocks of neighbouring variants with random annotations.
    The first two genes share 10 variants, because real genes can overlap. The file's first variant
    is left out: SAIGE can use the wrong genotypes for it (see bin/check_step2_inputs.R)."""
    ids = [line.split()[1] for line in Path(bim).read_text().splitlines()]
    starts = [1, GENE_SIZE - 9] + [GENE_SIZE * k + 1 for k in range(3, N_GENES + 1)]
    lines = []
    for number, start in enumerate(starts, 1):
        gene, variants = f"GENE{chrom}_{number}", ids[start:start + GENE_SIZE]
        units = [rng.unit("annotation", v) for v in variants]
        labels = ["lof" if u < 0.2 else "missense" if u < 0.6 else "synonymous" for u in units]
        lines += [" ".join([gene, "var", *variants]), " ".join([gene, "anno", *labels])]
    Path(path).write_bytes(("\n".join(lines) + "\n").encode())


def write_invalid(folder, rows):
    """Copies of the phenotype table (or manifest), each with one problem for input checks to catch."""
    folder.mkdir(exist_ok=True)
    copy = [dict(r) for r in rows]
    for row in copy[::20]:
        row["cont_pheno1"] = -9
    write_table(folder / "missing_code_minus9.tsv", copy)
    write_table(folder / "sex_plink_coding.tsv", [{**r, "sex": 2 if r["sex"] else 1} for r in rows])
    write_table(folder / "duplicate_iid.tsv", rows + rows[:1])
    write_table(folder / "no_sex_column.tsv", rows, [c for c in PHENO_COLUMNS if c != "sex"])
    write_table(folder / "crlf_pop_last.tsv", rows,
                [c for c in PHENO_COLUMNS if c != "POP"] + ["POP"], eol="\r\n")
    renamed = ["LDL-C" if c == "cont_pheno1" else c for c in PHENO_COLUMNS]
    write_table(folder / "unsafe_column_name.tsv",
                [{**r, "LDL-C": r["cont_pheno1"]} for r in rows], renamed)
    write_manifest(folder / "phenotypes_not_in_table.tsv",
                   MANIFEST + [["bin_pheno3", "binary", "", "sex", "", "all"]])


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description="Build tests/data (see tests/data/README.md)")
    parser.add_argument("--pgen", required=True, help="decompressed all_hg38.pgen")
    parser.add_argument("--pvar", required=True, help="all_hg38_rs.pvar.zst")
    parser.add_argument("--psam", required=True, help="hg38_corrected.psam")
    parser.add_argument("--out", type=Path, default=here / "data")
    parser.add_argument("--plink2", default="plink2")
    parser.add_argument("--seed", type=int, default=20261128)
    args = parser.parse_args()

    rng = Hasher(args.seed)
    people = read_psam(args.psam)
    samples = [p for pop in POPS for p in pick_samples(people, pop, rng)]
    out = args.out
    out.mkdir(parents=True, exist_ok=True)

    # plink2 logs contain local paths and host names, so they stay in the temporary folder
    with tempfile.TemporaryDirectory() as tmp_name:
        tmp = Path(tmp_name)

        def plink2(*options):
            command = [args.plink2, *map(str, options)]
            done = subprocess.run(command, capture_output=True, text=True)
            if done.returncode:
                raise SystemExit(f"plink2 failed: {' '.join(command)}\n{done.stdout}{done.stderr}")

        (tmp / "all.keep").write_text("#IID\n" + "".join(f"{p['IID']}\n" for p in samples))
        plink2("--pgen", args.pgen, "--pvar", args.pvar, "--psam", args.psam, "--no-psam-pheno",
               "--keep", tmp / "all.keep", "--chr", ",".join(CHROMS),
               "--snps-only", "just-acgt", "--max-alleles", 2,
               "--set-all-var-ids", "chr@:#:$r:$a", "--new-id-max-allele-len", 1000, "truncate",
               "--rm-dup", "exclude-all", "--geno", 0, "--mac", 1, "--nonfounders",
               "--make-pgen", "--out", tmp / "pool")

        counts = {}
        for pop in POPS:
            (tmp / f"{pop}.keep").write_text(
                "#IID\n" + "".join(f"{p['IID']}\n" for p in samples if p["SuperPop"] == pop))
            plink2("--pfile", tmp / "pool", "--keep", tmp / f"{pop}.keep",
                   "--freq", "counts", "--nonfounders", "--out", tmp / pop)
            counts[pop] = read_counts(tmp / f"{pop}.acount")

        for chrom in CHROMS:
            ids = pick_variants(counts, chrom, rng)
            (tmp / "extract.txt").write_text("\n".join(ids) + "\n")
            plink2("--pfile", tmp / "pool", "--extract", tmp / "extract.txt",
                   "--make-bed", "--out", tmp / f"chr{chrom}")
            for ext in ("bed", "bim"):
                shutil.copyfile(tmp / f"chr{chrom}.{ext}", out / f"test_chr{chrom}.{ext}")
            # FID = IID, as in the phenotype table
            with open(tmp / f"chr{chrom}.fam") as handle:
                fam = [line.split() for line in handle]
            (out / f"test_chr{chrom}.fam").write_text(
                "".join("\t".join([f[1]] + f[1:]) + "\n" for f in fam))
            write_groups(out / f"groups_chr{chrom}.txt", out / f"test_chr{chrom}.bim", chrom, rng)

    rows = simulate(samples, rng)
    write_table(out / "samples.tsv", rows, SAMPLE_COLUMNS)
    write_table(out / "phenotypes.tsv", rows)
    write_manifest(out / "phenotype_manifest.tsv", MANIFEST)
    write_invalid(out / "invalid", rows)

    data_files = sorted(p for p in out.rglob("*") if p.is_file()
                        and p.suffix in (".bed", ".bim", ".fam", ".tsv", ".txt"))
    sums = "".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(out).as_posix()}\n"
                   for p in data_files)
    (out / "SHA256SUMS").write_bytes(sums.encode())
    print(f"Wrote {len(data_files)} files to {out} "
          f"({sum(p.stat().st_size for p in data_files) / 1e6:.1f} MB)")


if __name__ == "__main__":
    main()

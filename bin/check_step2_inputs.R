#!/usr/bin/env Rscript
# Check one chromosome's group file against its genotypes. Used by CHECK_STEP2_INPUTS.
# SAIGE skips variants and annotations that do not match, and only reports this in its log.
#
# Usage: check_step2_inputs.R <group file> <.bim or .bgi> <.fam or .sample> <sample file>
#                             <populations> <annotation labels> <allele order> <output>
# Writes counts and WARNING lines. Stops if steps 2 and 3 could not give valid results.

suppressMessages(library(data.table))
args <- commandArgs(TRUE)
names(args) <- c("group", "variants", "geno_samples", "samples", "populations", "labels", "allele_order", "out")
group_name <- basename(args[["group"]])
fail <- function(...) { message("ERROR: ", ...); quit(status = 1) }
out <- c()
count <- function(name, n) out <<- c(out, paste(name, n, sep = "\t"))
warn <- function(...) out <<- c(out, paste0("WARNING\t", ...))

# Group file: for each gene, a var line, an anno line and an optional weight line
lines <- strsplit(readLines(args[["group"]], warn = FALSE), "[ \t]+")
if (length(lines) < 2 || any(lengths(lines) < 3)) fail(group_name, ": empty, or has blank or incomplete lines")
gene <- vapply(lines, `[`, "", 1)
type <- vapply(lines, `[`, "", 2)
per_gene <- if (length(type) >= 3 && type[3] == "weight") c("var", "anno", "weight") else c("var", "anno")
k <- length(per_gene)
if (length(type) %% k != 0 || any(type != rep(per_gene, length(type) / k)))
    fail(group_name, ": every gene needs these lines, in order: ", paste(per_gene, collapse = ", "))
first <- seq(1, length(lines), by = k)
if (any(gene != rep(gene[first], each = k)) || any(lengths(lines) != rep(lengths(lines)[first], each = k)))
    fail(group_name, ": a gene's lines have different names or lengths")
if (anyDuplicated(gene[first])) fail(group_name, ": duplicate gene: ", gene[first][duplicated(gene[first])][1])
# Gene names are used in the LD matrix filenames
unsafe <- grep("^[A-Za-z0-9][A-Za-z0-9_.-]*$", gene[first], value = TRUE, invert = TRUE)
if (length(unsafe)) fail(group_name, ": gene names can only use letters, numbers, '_', '.' and '-': ", unsafe[1])

variants <- unlist(lapply(lines[first], `[`, -(1:2)))
annotations <- unlist(lapply(lines[first + 1], `[`, -(1:2)))
repeated <- vapply(lines[first], function(x) anyDuplicated(x[-(1:2)]) > 0, NA)
if (any(repeated)) fail(group_name, ": a variant is listed twice in ", gene[first][repeated][1])
count("genes", length(first))

# Variants: PLINK IDs must match exactly. BGEN can also match as chr:pos:ref:alt.
wanted <- unique(variants)
if (grepl("\\.bgi$", args[["variants"]])) {
    db <- RSQLite::dbConnect(RSQLite::SQLite(), args[["variants"]], flags = RSQLite::SQLITE_RO)
    v <- RSQLite::dbGetQuery(db, "SELECT chromosome, position, rsid, allele1, allele2 FROM Variant")
    RSQLite::dbDisconnect(db)
    ids <- v$rsid
    other <- paste(v$chromosome, v$position, v$allele1, v$allele2, sep = ":")
    found <- wanted %in% ids | wanted %in% other
    repeats <- wanted[wanted %in% ids[duplicated(ids)] | wanted %in% other[duplicated(other)]]
} else {
    v <- fread(args[["variants"]], header = FALSE, colClasses = "character")
    ids <- v$V2
    found <- wanted %in% ids
    repeats <- wanted[wanted %in% ids[duplicated(ids)]]
    # SAIGE 1.3.6's PLINK reader does not move to the first variant in the file before reading it. If
    # it has already read other variants, it uses another variant's genotypes without an error. It
    # reads the first variant again if its gene has p < 0.05 (is_fastTest) or if it is in two genes.
    if (ids[1] %in% wanted)
        fail("the first variant in ", basename(args[["variants"]]), " (", ids[1], ") is in ", group_name,
             ". SAIGE can use the wrong genotypes for a PLINK file's first variant. Remove it from the group file, or use BGEN")
    # If IDs end in ref:alt, check that the .bim alleles are in the stated order
    used <- v[ids %in% wanted & grepl("^[^:]+:[0-9]+:[ACGT]+:[ACGT]+$", ids)]
    if (nrow(used)) {
        alt <- sub(".*:", "", used$V2)
        in_order <- alt == (if (args[["allele_order"]] == "alt-first") used$V5 else used$V6)
        if (mean(in_order) < 0.5)
            warn(sum(!in_order), " of ", nrow(used), " variants do not match --step2_allele_order ", args[["allele_order"]],
                 ", based on chr:pos:ref:alt IDs. Check the allele order")
    }
}
count("group_variants", length(wanted))
count("group_variants_in_genotypes", sum(found))
if (!any(found))
    fail("none of the variants in ", group_name, " are in ", basename(args[["variants"]]),
         ". For example: ", wanted[1], " (group file) and ", ids[1], " (genotypes)")
if (!all(found)) warn(sum(!found), " of ", length(wanted), " variants in ", group_name, " are not in the genotypes, so they will be skipped. First: ", wanted[!found][1])
if (length(repeats)) fail("variant ID appears more than once in the genotypes: ", repeats[1])

labels <- strsplit(args[["labels"]], ",")[[1]]
absent <- setdiff(labels, annotations)
if (length(absent) == length(labels))
    fail(group_name, ": none of the labels in --step2_annotations are used (", paste(labels, collapse = ", "),
         "). The file uses: ", paste(head(sort(unique(annotations)), 10), collapse = ", "))
if (length(absent)) warn("no variants in ", group_name, " are annotated as: ", paste(absent, collapse = ", "))

# Samples: step 2 stops if a step 1 sample has no genotypes
if (grepl("\\.fam$", args[["geno_samples"]])) {
    geno_iids <- fread(args[["geno_samples"]], header = FALSE, colClasses = "character")$V2
} else {
    # SAIGE accepts four columns with two header lines, or one column with no header
    s <- strsplit(readLines(args[["geno_samples"]], warn = FALSE), "[ \t]+")
    if (all(lengths(s) == 4)) geno_iids <- vapply(s[-(1:2)], `[`, "", 2)
    else if (all(lengths(s) == 1)) geno_iids <- unlist(s)
    else fail(basename(args[["geno_samples"]]), ": must have four columns and two header lines, or one column and no header")
}
if (anyDuplicated(geno_iids)) fail(basename(args[["geno_samples"]]), ": duplicate sample ID")
samples <- fread(args[["samples"]], sep = "\t", colClasses = "character")
iids <- samples$IID[samples$POP %in% strsplit(args[["populations"]], ",")[[1]]]
absent <- sum(!(iids %in% geno_iids))
count("samples", length(iids))
count("samples_in_genotypes", length(iids) - absent)
if (absent) warn(absent, " of ", length(iids), " samples in ", basename(args[["samples"]]),
                 " have no step 2 genotypes. Steps 2 and 3 stop if any of them are in the GRM genotypes, so remove them from the sample file")

writeLines(out, args[["out"]])

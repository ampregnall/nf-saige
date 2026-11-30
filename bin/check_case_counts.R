#!/usr/bin/env Rscript
# Count cases and controls for one population's binary analyses. Used by CHECK_CASE_COUNTS.
# Uses the same reader and sample filters as SAIGE 1.3.6 step 1: no missing phenotype or covariates,
# the stratum's sex code, and in the sparse GRM.
#
# Usage: check_case_counts.R <phenotype table> <sparse GRM sample IDs> <analyses> <min cases> <output>
#   analyses: one per line, as phenotype:stratum:covariate,covariate
# Stops on values that would make the counts wrong, so they are not mistaken for too few cases.

suppressMessages(library(data.table))
args <- commandArgs(TRUE)
names(args) <- c("pheno", "grm_samples", "analyses", "min_cases", "out")
min_cases <- as.numeric(args[["min_cases"]])
fail <- function(...) { message("ERROR: ", basename(args[["pheno"]]), ": ", ...); quit(status = 1) }

jobs <- tstrsplit(readLines(args[["analyses"]]), ":", fixed = TRUE, fill = "")
phenotype <- jobs[[1]]
stratum <- jobs[[2]]
covariates <- if (length(jobs) > 2) strsplit(jobs[[3]], ",", fixed = TRUE) else rep(list(character()), length(phenotype))

# Only read the columns that are used, because PheWAS tables can be wide
columns <- unique(c("IID", phenotype, unlist(covariates)))
data <- fread(args[["pheno"]], header = TRUE, select = columns, colClasses = list(character = "IID"), data.table = FALSE)
grm_iids <- fread(args[["grm_samples"]], header = FALSE, colClasses = "character")[[1]]
in_grm <- data$IID %in% grm_iids
if (!any(in_grm)) fail("no IIDs match ", basename(args[["grm_samples"]]))

# Check every row: with 1/2 coding, controls would be counted as cases
not_coded <- function(x) unique(x[!is.na(x) & !(x %in% c(0, 1))])
problems <- c()
for (p in unique(phenotype)) {
    bad <- not_coded(data[[p]])
    if (length(bad)) problems <- c(problems, paste0(p, " has the value '", bad[1], "'. Binary phenotypes must be 0 (control), 1 (case) or NA"))
}
if (any(stratum != "all")) {
    bad <- not_coded(data$sex)
    if (length(bad)) problems <- c(problems, paste0("sex has the value '", bad[1], "'. Sex-stratified analyses need 1 = female, 0 = male or NA, not PLINK coding"))
}
if (length(problems)) fail(length(problems), " problem(s):\n  - ", paste(problems, collapse = "\n  - "))

counts <- rbindlist(lapply(seq_along(phenotype), function(i) {
    keep <- in_grm & complete.cases(data[c(phenotype[i], covariates[[i]])])
    if (stratum[i] != "all") keep <- keep & data$sex %in% (if (stratum[i] == "female") 1 else 0)
    y <- data[[phenotype[i]]][keep]
    data.table(phenotype = phenotype[i], stratum = stratum[i], n_samples = length(y),
               n_cases = sum(y == 1), n_controls = sum(y == 0))
}))
counts[, min_cases := min_cases]
# SAIGE also needs at least one control
counts[, reason := ifelse(n_cases < min_cases, "too few cases", ifelse(n_controls == 0, "no controls", ""))]
counts[, status := ifelse(reason == "", "run", "skip")]
setcolorder(counts, c("phenotype", "stratum", "status", "reason"))
fwrite(counts, args[["out"]], sep = "\t", quote = FALSE)

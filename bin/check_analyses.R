#!/usr/bin/env Rscript
# Checks one population's analyses before step 1. Used by CHECK_ANALYSES.
# Uses the same reader and sample filters as SAIGE 1.3.6 step 1: no missing phenotype or covariates,
# the stratum's sex code, and in the sparse GRM.
#
# For every analysis:
#   - binary traits: counts cases and controls (skip below min_cases, or with no controls)
#   - all traits: the expected number of variance-ratio markers in each SAIGE MAC category
#     (skip if any is below vr_min_expected, because SAIGE stops below 30)
#
# Expected marker counts: the markers' MACs are known in the whole population (the sparse GRM
# samples). In a model with n of the population's N samples, a marker with population MAC M is
# expected to have Binomial(M, n / N) minor alleles. Summing the probability of each category over
# the markers gives the expected count. This assumes the model's samples are not selected on
# these genotypes, and ignores missing genotypes. CHECK_NULL_MODEL reports SAIGE's actual counts.
#
# Usage: check_analyses.R <phenotype table> <sparse GRM sample IDs> <marker MACs> <analyses>
#                         <min cases> <MAC lower cutoffs> <MAC upper cutoffs> <vr min expected> <output>
#   marker MACs: ID and population MAC of every marker in the step 1 marker set, tab-delimited
#   analyses:    one per line, as phenotype:stratum:trait_type:covariate,covariate
#   cutoffs:     comma-separated, as --cateVarRatioMinMACVecExclude and --cateVarRatioMaxMACVecInclude
# Stops on values that would make the counts wrong, so they are not mistaken for too few cases.

suppressMessages(library(data.table))
args <- commandArgs(TRUE)
names(args) <- c("pheno", "grm_samples", "marker_macs", "analyses", "min_cases",
                 "mac_lower", "mac_upper", "vr_min_expected", "out")
min_cases <- as.numeric(args[["min_cases"]])
vr_min_expected <- as.numeric(args[["vr_min_expected"]])
fail <- function(...) { message("ERROR: ", basename(args[["pheno"]]), ": ", ...); quit(status = 1) }

jobs <- tstrsplit(readLines(args[["analyses"]]), ":", fixed = TRUE, fill = "")
phenotype  <- jobs[[1]]
stratum    <- jobs[[2]]
trait_type <- jobs[[3]]
covariates <- if (length(jobs) > 3) strsplit(jobs[[4]], ",", fixed = TRUE) else rep(list(character()), length(phenotype))
binary     <- trait_type == "binary"

# Only read the columns that are used, because PheWAS tables can be wide
columns <- unique(c("IID", phenotype, unlist(covariates), if (any(stratum != "all")) "sex"))
data <- fread(args[["pheno"]], header = TRUE, select = columns, colClasses = list(character = "IID"), data.table = FALSE)
grm_iids <- fread(args[["grm_samples"]], header = FALSE, colClasses = "character")[[1]]
in_grm <- data$IID %in% grm_iids
if (!any(in_grm)) fail("no IIDs match ", basename(args[["grm_samples"]]))

# Check every row: with 1/2 coding, controls would be counted as cases
not_coded <- function(x) unique(x[!is.na(x) & !(x %in% c(0, 1))])
problems <- c()
for (p in unique(phenotype[binary])) {
    bad <- not_coded(data[[p]])
    if (length(bad)) problems <- c(problems, paste0(p, " has the value '", bad[1], "'. Binary phenotypes must be 0 (control), 1 (case) or NA"))
}
if (any(stratum != "all")) {
    bad <- not_coded(data$sex)
    if (length(bad)) problems <- c(problems, paste0("sex has the value '", bad[1], "'. Sex-stratified analyses need 1 = female, 0 = male or NA, not PLINK coding"))
}
if (length(problems)) fail(length(problems), " problem(s):\n  - ", paste(problems, collapse = "\n  - "))

# SAIGE's MAC categories: k is MAC > lower[k] and MAC <= upper[k]; the last may have no upper bound
cutoffs <- function(x) as.numeric(Filter(nzchar, strsplit(x, ",", fixed = TRUE)[[1]]))
mac_lower <- cutoffs(args[["mac_lower"]])
mac_upper <- cutoffs(args[["mac_upper"]])
mac_upper <- c(mac_upper, rep(Inf, length(mac_lower) - length(mac_upper)))
marker_mac <- fread(args[["marker_macs"]], header = FALSE, col.names = c("ID", "MAC"))$MAC
n_population <- length(grm_iids)

# Expected markers in each category for a model with n samples. X, the population minor allele's
# count in the model, is Binomial(M, n / N); the model's MAC is X, or 2n - X if that allele is the
# major one there. Category k holds whole MACs from L + 1 to U (L and U: its cutoffs, rounded down).
expected_markers <- function(n) {
    p <- min(n / n_population, 1)
    # P(a <= X <= b) for every marker
    between <- function(a, b) if (a > b) 0 else pbinom(b, marker_mac, p) - pbinom(a - 1, marker_mac, p)
    vapply(seq_along(mac_lower), function(k) {
        L <- floor(mac_lower[k]); U <- if (is.finite(mac_upper[k])) floor(mac_upper[k]) else 2 * n
        sum(between(L + 1, min(U, n)) + between(max(n + 1, 2 * n - U), 2 * n - L - 1))
    }, numeric(1))
}

checks <- rbindlist(lapply(seq_along(phenotype), function(i) {
    keep <- in_grm & complete.cases(data[c(phenotype[i], covariates[[i]])])
    if (stratum[i] != "all") keep <- keep & data$sex %in% (if (stratum[i] == "female") 1 else 0)
    y <- data[[phenotype[i]]][keep]
    expected <- round(expected_markers(length(y)), 1)
    row <- data.table(phenotype = phenotype[i], stratum = stratum[i], trait_type = trait_type[i],
                      n_samples = length(y),
                      n_cases = if (binary[i]) sum(y == 1) else NA_integer_,
                      n_controls = if (binary[i]) sum(y == 0) else NA_integer_)
    row[, paste0("vr_cat", seq_along(expected), "_expected") := as.list(expected)]
    row
}))
checks[, fraction := round(n_samples / n_population, 4)]
checks[, min_cases := ifelse(trait_type == "binary", min_cases, NA)]
checks[, vr_min_expected := vr_min_expected]

expected_cols <- grep("^vr_cat[0-9]+_expected$", names(checks), value = TRUE)
too_few_markers <- apply(as.matrix(checks[, expected_cols, with = FALSE]), 1, min) < vr_min_expected
# SAIGE also needs at least one control. Reasons are assigned in reverse order, so the first that
# applies is kept. (No fcase: the SAIGE 1.3.6 image has a data.table older than 1.13.)
checks[, reason := ""]
checks[too_few_markers, reason := "too few variance-ratio markers"]
checks[trait_type == "binary" & n_controls == 0, reason := "no controls"]
checks[trait_type == "binary" & n_cases < min_cases, reason := "too few cases"]
checks[n_samples == 0, reason := "no samples"]
checks[, status := ifelse(reason == "", "run", "skip")]
setcolorder(checks, c("phenotype", "stratum", "trait_type", "status", "reason", "n_samples", "fraction",
                      "n_cases", "n_controls", "min_cases", expected_cols, "vr_min_expected"))
fwrite(checks, args[["out"]], sep = "\t", quote = FALSE, na = "NA")

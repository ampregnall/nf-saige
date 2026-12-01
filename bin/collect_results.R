#!/usr/bin/env Rscript
# Combine results from many tasks into one table. Used by COLLECT_RESULTS.
#
# Usage: collect_results.R <manifest> <layout> <output>
#   manifest: tab-separated with a header: file, then the columns to add before each file's own.
#             Files are added in this order.
#   layout:   table    each file is a table with a header
#             summary  each file has a name and value on each line, and becomes one row. WARNING lines
#                      are joined into a warnings column
# Columns are matched by name, because they can depend on the trait type. Columns that a file does
# not have are NA. Values are read as text, so they are not reformatted.

suppressMessages(library(data.table))
args <- commandArgs(TRUE)
names(args) <- c("manifest", "layout", "out")
fail <- function(...) { message("ERROR: ", ...); quit(status = 1) }

read_text <- function(...) {
    fread(..., sep = "\t", header = TRUE, colClasses = "character", na.strings = NULL, quote = "")
}

read_table <- function(path) {
    lines <- readLines(path)
    if (length(lines) < 2) return(NULL)
    results <- read_text(text = lines)
    if (nrow(results) != length(lines) - 1) fail("could not read every row of ", path)
    results
}

read_summary <- function(path) {
    lines <- readLines(path)
    name <- sub("\t.*", "", lines)
    value <- sub("^[^\t]*\t", "", lines)
    is_warning <- name == "WARNING"
    row <- as.list(value[!is_warning])
    names(row) <- name[!is_warning]
    row$warnings <- if (any(is_warning)) paste(value[is_warning], collapse = "; ") else "NA"
    as.data.table(row)
}

read_header <- function(path) {
    if (args[["layout"]] == "summary") return(names(read_summary(path)))
    strsplit(readLines(path, n = 1), "\t", fixed = TRUE)[[1]]
}

read_results <- switch(args[["layout"]], table = read_table, summary = read_summary,
                       fail("unknown layout ", args[["layout"]]))

manifest <- read_text(args[["manifest"]])
added <- setdiff(names(manifest), "file")
# Set-based test files can be empty if no variants qualified for any test
manifest <- manifest[file.size(file) > 0]

# Start from the longest header, so columns that only some files have stay in their original order
headers <- lapply(manifest$file, read_header)
columns <- unique(unlist(headers[order(-lengths(headers))]))
repeated <- intersect(added, columns)
if (length(repeated)) fail("the files already have the column(s) ", paste(repeated, collapse = ", "))
writeLines(paste(c(added, columns), collapse = "\t"), args[["out"]])

# Add one file at a time, so memory does not depend on the number of files
for (i in seq_len(nrow(manifest))) {
    results <- read_results(manifest$file[i])
    if (is.null(results)) next
    for (column in setdiff(columns, names(results))) set(results, j = column, value = "NA")
    for (column in added) set(results, j = column, value = manifest[[column]][i])
    setcolorder(results, c(added, columns))
    fwrite(results, args[["out"]], sep = "\t", quote = FALSE, append = TRUE)
}

/*
 * checkTables: checks the headers of the sample file and phenotype table at launch, so a missing
 * column stops the run before the GRM steps. Only the first line of each file is read.
 * Windows line endings are accepted: they are removed here and by HARDCALL_GENOTYPES, and SAIGE's
 * reader (data.table::fread) handles them.
 */

// needed: [ column name: why it is needed ]
def headerProblems(table, Map needed) {
    def line = table.withReader { reader -> reader.readLine() }
    if (!line?.trim()) {
        return ["${table.name}: the file is empty or has no header"]
    }
    if (line.startsWith('﻿')) {
        return ["${table.name}: starts with a byte order mark (BOM). Save it as plain tab-delimited text"]
    }
    def columns    = line.split('\t', -1).toList()
    def problems   = []
    def duplicated = columns.countBy { column -> column }.findAll { _column, n -> n > 1 }.keySet()
    if (duplicated) {
        problems << "${table.name}: duplicate column(s) in the header: ${duplicated.collect { column -> "'${column}'" }.join(', ')}"
    }
    def missing = needed.findAll { column, _why -> !(column in columns) }
    missing.each { column, why -> problems << "${table.name}: no column named '${column}' (${why})" }
    if (missing && columns.size() == 1) {
        problems << "${table.name}: the header has only one column. The file must be tab-delimited"
    }
    problems
}

// analyses: from readManifest
def checkTables(samples, pheno_file, List analyses) {
    def uses = [:]
    analyses.each { a ->
        uses[a.phenotype] = (uses[a.phenotype] ?: []) + ['phenotype']
        a.covariates.each { covariate ->
            uses[covariate] = (uses[covariate] ?: []) + ["covariate for ${a.phenotype}".toString()]
        }
    }
    def needed   = [IID: 'sample ID'] + uses.collectEntries { column, why -> [column, why.unique().join(', ')] }
    def problems = headerProblems(samples, [FID: 'family ID', IID: 'sample ID', POP: 'population']) +
        headerProblems(pheno_file, needed)
    if (problems) {
        error "Found ${problems.size()} problem(s) in the input tables:\n  - ${problems.join('\n  - ')}\nSee docs/contract.md"
    }
}

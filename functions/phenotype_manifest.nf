/*
 * readManifest: reads and checks the phenotype manifest (--phenotypes). See docs/contract.md.
 *
 * Returns one map per phenotype x stratum:
 *   [ phenotype: 'ldl', trait_type: 'quantitative', inv_normalize: 'TRUE',
 *     covariates: ['sex', 'age', 'site'], cat_covariates: ['site'], stratum: 'female' ]
 * inv_normalize is null for binary traits, so the flag is not passed to SAIGE.
 *
 * Only the manifest is checked, not the phenotype table. All problems are reported together.
 * Names are used in shell commands, filenames and an R formula, so they are restricted.
 */

// Split a comma-separated cell. 'NA' means empty, as it does in the phenotype table.
def splitCell(String cell) {
    cell == 'NA' ? [] : cell.tokenize(',')*.trim().findAll { item -> item }
}

def isSafeName(String name) {
    def reserved = ['if', 'else', 'repeat', 'while', 'function', 'for', 'next', 'break', 'in', 'TRUE', 'FALSE',
        'NULL', 'Inf', 'NaN', 'NA', 'NA_integer_', 'NA_real_', 'NA_character_', 'NA_complex_']
    name ==~ /[A-Za-z][A-Za-z0-9_.]*/ && !(name in reserved)
}

def duplicates(List items) {
    items.countBy { item -> item }.findAll { _item, n -> n > 1 }.keySet().toList()
}

// Problems with one row, as a list of messages
def rowProblems(Map row) {
    def problems   = []
    def covariates = splitCell(row.covariates)
    def cat        = splitCell(row.cat_covariates)
    def strata     = splitCell(row.strata)
    def inv        = row.inv_normalize.toUpperCase()

    def unsafe = ([row.phenotype] + covariates + cat).unique().findAll { name -> !isSafeName(name) }
    if (unsafe) {
        problems << "invalid name(s): ${unsafe.collect { name -> "'${name}'" }.join(', ')}. Start with a letter, then use only letters, numbers, '_' or '.', and avoid R reserved words"
    }

    if (row.trait_type == 'quantitative') {
        if (!(inv in ['TRUE', 'FALSE'])) {
            problems << "inv_normalize must be TRUE or FALSE for a quantitative trait"
        }
    }
    else if (row.trait_type == 'binary') {
        if (!(inv in ['', 'NA', 'FALSE'])) {
            problems << "inv_normalize must be empty, NA or FALSE for a binary trait"
        }
    }
    else {
        problems << "trait_type must be binary or quantitative, not '${row.trait_type}'"
    }

    [covariates: covariates, cat_covariates: cat, strata: strata].each { column, items ->
        def repeated = duplicates(items)
        if (repeated) {
            problems << "${column} lists ${repeated.join(', ')} more than once"
        }
    }
    if (row.phenotype in covariates) {
        problems << "the phenotype is also a covariate"
    }
    def notListed = cat - covariates
    if (notListed) {
        problems << "cat_covariates must also be in covariates: ${notListed.join(', ')}"
    }

    def unknown = strata - ['all', 'female', 'male']
    if (!strata || unknown) {
        problems << "strata must be one or more of all, female and male (comma-separated), not '${row.strata}'"
    }
    // SAIGE drops columns that are not covariates before it filters by sex. It then drops sex as
    // collinear, and crashes if no covariate is left.
    if (strata.any { stratum -> stratum in ['female', 'male'] } && (!('sex' in covariates) || covariates.unique(false).size() < 2)) {
        problems << "female and male strata need sex and at least one other covariate"
    }
    problems
}

def readManifest(String path) {
    def columns  = ['phenotype', 'trait_type', 'inv_normalize', 'covariates', 'cat_covariates', 'strata']
    def manifest = file(path, checkIfExists: true)

    // quote: Excel quotes cells that contain commas. Short rows have null cells.
    def rows = manifest.splitCsv(header: true, sep: '\t', quote: '"')
        .collect { row -> row.collectEntries { key, value -> [key.toString().trim(), (value ?: '').toString().trim()] } }
        .findAll { row -> row.values().any { value -> value } }

    if (!rows) {
        error "Phenotype manifest ${manifest.name}: no rows. It must be tab-delimited, with a header and one row per analysis. See docs/contract.md"
    }
    def missing = columns.findAll { column -> !rows[0].containsKey(column) }
    if (missing) {
        error "Phenotype manifest ${manifest.name}: missing column(s): ${missing.join(', ')}. It must be tab-delimited with a header. See docs/contract.md"
    }

    def problems = []
    rows.eachWithIndex { row, i ->
        rowProblems(row).each { problem -> problems << "data row ${i + 1} (${row.phenotype}): ${problem}" }
    }

    def analyses = rows.collectMany { row ->
        splitCell(row.strata).unique().collect { stratum ->
            [
                phenotype     : row.phenotype,
                trait_type    : row.trait_type,
                inv_normalize : row.trait_type == 'quantitative' ? row.inv_normalize.toUpperCase() : null,
                covariates    : splitCell(row.covariates),
                cat_covariates: splitCell(row.cat_covariates),
                stratum       : stratum
            ]
        }
    }
    // Output names only include the phenotype and stratum, so each pair can be used once
    duplicates(analyses.collect { a -> "${a.phenotype} (${a.stratum})".toString() }).each { job ->
        problems << "more than one row defines ${job}"
    }

    if (problems) {
        error "Phenotype manifest ${manifest.name} has ${problems.size()} problem(s):\n  - ${problems.join('\n  - ')}\nSee docs/contract.md"
    }
    analyses
}

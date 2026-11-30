/*
 * Shared by steps 2 and 3, so both always use the same genotypes, annotations and MAF cutoffs.
 */

// Settings can be a string ('0.001,0.01') or a YAML list ([0.001, 0.01])
def settingList(value) {
    [value].flatten().collectMany { item -> item.toString().tokenize(',') }*.trim().findAll { item -> item }
}

// Every annotation label used in any mask: 'lof,missense:lof' gives [lof, missense]
def annotationLabels(masks) {
    settingList(masks).collectMany { mask -> mask.tokenize(':;') }.unique()
}

def withExtension(files, String ext) {
    files.find { f -> f.name.endsWith(ext) }
}

// SAIGE's genotype flags. BGEN files must be ref-first.
def genotypeFlags(files, String allele_order) {
    def flags = withExtension(files, '.bgen')
        ? [
            "--bgenFile=${withExtension(files, '.bgen')}",
            "--bgenFileIndex=${withExtension(files, '.bgen.bgi')}",
            "--sampleFile=${withExtension(files, '.sample')}",
            '--AlleleOrder=ref-first'
        ]
        : [
            "--bedFile=${withExtension(files, '.bed')}",
            "--bimFile=${withExtension(files, '.bim')}",
            "--famFile=${withExtension(files, '.fam')}",
            "--AlleleOrder=${allele_order}"
        ]
    flags.join(' \\\n        ')
}

// Check the settings and find the files for each chromosome: [ [chr, genotype files, group file], ... ]
// Returns [] if neither input is set, so the run stops after step 1.
def readStep2Inputs(Map settings, List chromosomes) {
    def inputs = [step2_genotypes: settings.step2_genotypes, group_files: settings.group_files]
    def unset  = inputs.findAll { _name, value -> !value }.keySet()
    if (unset.size() == 2) {
        return []
    }
    if (unset) {
        error "Steps 2 and 3 need both --step2_genotypes and --group_files. Missing: --${unset.join(', --')}"
    }

    def problems = []
    // Without {chr}, every chromosome would use the same file and repeat its results
    inputs.each { name, value ->
        if (!value.toString().contains('{chr}')) {
            problems << "--${name} must contain {chr}"
        }
    }
    def extensions = [plink: ['bed', 'bim', 'fam'], bgen: ['bgen', 'bgen.bgi', 'sample']]
    if (!extensions.containsKey(settings.step2_format)) {
        problems << "--step2_format must be plink or bgen, not '${settings.step2_format}'"
    }
    if (!(settings.step2_allele_order in ['alt-first', 'ref-first'])) {
        problems << "--step2_allele_order must be alt-first or ref-first, not '${settings.step2_allele_order}'"
    }
    def masks = settingList(settings.step2_annotations)
    def bad_masks = masks.findAll { mask -> !(mask ==~ /[A-Za-z0-9_.-]+([:;][A-Za-z0-9_.-]+)*/) }
    if (!masks || bad_masks) {
        problems << "--step2_annotations must be masks separated by commas, with ':' between the labels in a mask, such as 'lof,missense:lof'"
    }
    def mafs = settingList(settings.step2_max_maf)
    def bad_mafs = mafs.findAll { maf -> !maf.isBigDecimal() || maf.toBigDecimal() <= 0 || maf.toBigDecimal() > 0.5 }
    if (!mafs || bad_mafs) {
        problems << "--step2_max_maf must be one or more numbers above 0 and up to 0.5, separated by commas"
    }
    if (problems) {
        error "Found ${problems.size()} problem(s) in the step 2 settings:\n  - ${problems.join('\n  - ')}\nSee docs/contract.md"
    }

    chromosomes.collect { chr ->
        def prefix = settings.step2_genotypes.toString().replace('{chr}', chr)
        [
            chr,
            extensions[settings.step2_format].collect { ext -> file("${prefix}.${ext}", checkIfExists: true) },
            file(settings.group_files.toString().replace('{chr}', chr), checkIfExists: true)
        ]
    }
}

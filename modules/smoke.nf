/*
 * SMOKE_TEST
 * Proves the plumbing before any real compute:
 *   - the executor can start a job
 *   - the SAIGE container pulls and loads
 *   - genotype files in the bucket can be staged and read
 *   - results can be written back to the output bucket
 */

process SMOKE_TEST {
    tag "${cohort}"
    label 'process_small'
    publishDir path: { "${params.outdir}/${cohort}/smoke" }, mode: 'copy'

    input:
    val  cohort
    path plink_files   // <prefix>.bed, .bim, .fam

    output:
    path "smoke_report.txt"

    script:
    def fam = plink_files.find { it.name.endsWith('.fam') }
    def bim = plink_files.find { it.name.endsWith('.bim') }
    def bed = plink_files.find { it.name.endsWith('.bed') }
    """
    {
      echo "cohort:      ${cohort}"
      echo "date:        \$(date -u +%Y-%m-%dT%H:%M:%SZ)"
      echo "host:        \$(hostname)"
      echo "cpus:        \$(nproc)"
      echo "memory:      \$(free -g | awk '/Mem:/ {print \$2 " GB"}')"
      echo "samples:     \$(wc -l < ${fam})"
      echo "variants:    \$(wc -l < ${bim})"
      echo "bed size:    \$(du -h ${bed} | cut -f1)"
      echo "first bim:   \$(head -n 1 ${bim})"
      echo "saige:       \$(Rscript -e 'cat(as.character(packageVersion(\"SAIGE\")))' 2>&1)"
    } > smoke_report.txt
    """

    stub:
    """
    echo "stub run for ${cohort}" > smoke_report.txt
    """
}

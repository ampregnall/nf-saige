/*
 * COLLECT_RESULTS
 * Combines one type of result from many tasks into one table for the cohort. Columns from each
 * file's meta are added, because the files do not always say which analysis they are from.
 * The table is made by bin/collect_results.R. Include this once, with an alias, for each result type.
 *
 * Input:  [ meta, metas, files ]   meta: id (<cohort>), cohort
 *                                  metas: the meta for each file, in the same order as files
 *         name                     type of result, used in the output filename
 *         layout                   'table' (files with a header) or 'summary' (a name and value per line)
 *         columns                  meta fields to add as columns. The files must not already have them
 * Output: [ meta, <cohort>.<name>.tsv ]
 */

process COLLECT_RESULTS {
    tag "${meta.id}"
    label 'process_small'
    container "${params.saige_container}"

    input:
        tuple val(meta), val(metas), path(files, arity: '1..*')
        val name
        val layout
        val columns

    output:
        tuple val(meta), path("${prefix}.${name}.tsv"), emit: combined

    script:
    prefix     = task.ext.prefix ?: "${meta.id}"
    def format = (['%s'] * (columns.size() + 1)).join('\\t') + '\\n'
    def rows   = [metas, files].transpose()
        .collect { m, f -> ([f.name] + columns.collect { c -> m[c] }).collect { v -> "'${v}'" }.join(' ') }
        .join(' ')
    // printf is a shell builtin, so the number of files is not limited by the command length
    """
    printf '${format}' file ${columns.join(' ')} ${rows} > manifest.tsv
    collect_results.R manifest.tsv ${layout} ${prefix}.${name}.tsv
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.${name}.tsv
    """
}

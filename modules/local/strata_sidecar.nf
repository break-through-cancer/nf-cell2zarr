def quote(text) { "'" + text.trim().replace("'", "'\\''") + "'" }

// Build the grouping tables as a separate store next to the converted one.
process STRATA_SIDECAR {
    tag   "${meta.id}"
    label 'process_strata_sidecar'
    container params.cell2zarr_container
    publishDir { "${params.outdir}/${meta.id}" }, mode: 'copy'

    input:
    tuple val(meta), path(zarr)

    output:
    tuple val(meta), path("${meta.id}-strata.zarr"), emit: strata
    path "${meta.id}.strata.log",                    emit: log

    script:
    // Axes are separated by commas, coarse tables by semicolons. Column names may hold spaces.
    def axes   = meta.atomic_axes.tokenize(',').collect { "--atomic-axes ${quote(it)}" }.join(' ')
    def coarse = (meta.coarse ?: '').tokenize(';').collect { "--coarse ${quote(it)}" }.join(' ')
    """
    # Without pipefail, tee would hide a failing build-strata.
    set -o pipefail
    cell2zarr build-strata ${zarr} --output ${meta.id}-strata.zarr ${axes} ${coarse} \\
        2>&1 | tee ${meta.id}.strata.log
    """

    stub:
    """
    mkdir -p ${meta.id}-strata.zarr
    touch ${meta.id}-strata.zarr/zarr.json ${meta.id}.strata.log
    """
}

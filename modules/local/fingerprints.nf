// Save which listed genes were detected in each cell, as a separate store next to the
// converted one. Used to find the same cell in other datasets.
process FINGERPRINTS {
    tag   "${meta.id}"
    label 'process_fingerprints'
    container params.cell2zarr_container
    publishDir { "${params.outdir}/${meta.id}" }, mode: 'copy'

    input:
    tuple val(meta), path(zarr)

    output:
    tuple val(meta), path("${meta.id}.fingerprints.zarr"), emit: fingerprints
    path "${meta.id}.fingerprints.log",                    emit: log

    script:
    // "index": the Ensembl IDs are in the gene index, not in a column.
    def column = meta.gene_ids == 'index' ? '' : "--gene-ids '${meta.gene_ids.replace("'", "'\\''")}'"
    """
    # Without pipefail, tee would hide a failing build-fingerprints.
    set -o pipefail
    cell2zarr build-fingerprints ${zarr} --output ${meta.id}.fingerprints.zarr ${column} \\
        2>&1 | tee ${meta.id}.fingerprints.log
    """

    stub:
    """
    mkdir -p ${meta.id}.fingerprints.zarr
    touch ${meta.id}.fingerprints.zarr/zarr.json ${meta.id}.fingerprints.log
    """
}

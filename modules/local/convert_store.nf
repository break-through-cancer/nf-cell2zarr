// Convert one h5ad. `cell2zarr convert` copies every key, raw counts included,
// and fails unless the finished store matches the source.
process CONVERT_STORE {
    tag   "${meta.id}"
    label 'process_convert_store'
    container params.cell2zarr_container
    publishDir { "${params.outdir}/${meta.id}" }, mode: 'copy'

    input:
    tuple val(meta), path(h5ad)

    output:
    tuple val(meta), path("${meta.id}.zarr"), emit: zarr
    path h5ad, includeInputs: true,           emit: source
    path "${meta.id}.convert.log",            emit: log

    script:
    // With a checksum, cell2zarr also checks that this is the expected file.
    def sha256 = meta.sha256 ? "--source-sha256 '${meta.sha256}'" : ''
    """
    mkdir -p scratch
    cell2zarr convert '${h5ad.name}' ${meta.id}.zarr ${sha256} \\
        --regroup-memory ${(task.memory.toGiga() / 4).round(1)} \\
        --temp-dir scratch --log-file ${meta.id}.convert.log
    rm -rf scratch
    """

    stub:
    """
    mkdir -p ${meta.id}.zarr
    touch ${meta.id}.zarr/zarr.json ${meta.id}.convert.log
    """
}

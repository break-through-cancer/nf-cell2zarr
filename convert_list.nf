#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { CONVERT_STORE }  from './modules/local/convert_store'
include { STRATA_SIDECAR } from './modules/local/strata_sidecar'
include { FINGERPRINTS }   from './modules/local/fingerprints'

// Converts a list of datasets, each into its own folder:
//   <outdir>/<name>/{<name>.zarr, <name>-strata.zarr, <name>.fingerprints.zarr, the source h5ad}
// The list is a CSV with the columns name, h5ad, atomic_axes, coarse, sha256, gene_ids.
workflow CONVERT_LIST {

    if (!params.datasets) {
        error "params.datasets is required: a CSV with the columns name, h5ad, atomic_axes, coarse, sha256, gene_ids"
    }

    def list = file(params.datasets, checkIfExists: true)
    def rows = list.splitCsv(header: true, strip: true, quote: '"')

    // Names become folder names, so check them all before starting any conversion.
    rows.each { row ->
        if (!(row.name ==~ /[A-Za-z0-9][A-Za-z0-9._-]*/)) {
            error "not a usable name: '${row.name}' (letters, digits, '.', '_' and '-' only)"
        }
    }
    def twice = rows.countBy { it.name }.findAll { it.value > 1 }.keySet()
    if (twice) {
        error "listed more than once: ${twice.join(', ')}"
    }

    ch_datasets = Channel.fromList(rows).map { row ->
        // A bare file name means a file next to the list.
        def h5ad = file(row.h5ad =~ '^/|://' ? row.h5ad : list.resolveSibling(row.h5ad), checkIfExists: true)
        def meta = [id: row.name, atomic_axes: row.atomic_axes, coarse: row.coarse, sha256: row.sha256,
                    gene_ids: row.gene_ids, large: h5ad.size() > 5e9]
        tuple(meta, h5ad)
    }

    CONVERT_STORE(ch_datasets)
    STRATA_SIDECAR(CONVERT_STORE.out.zarr.filter { meta, zarr -> meta.atomic_axes })
    FINGERPRINTS(CONVERT_STORE.out.zarr.filter { meta, zarr -> meta.gene_ids })
}

workflow {
    CONVERT_LIST()
}

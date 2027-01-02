# Convert many h5ads to Zarr (cell2zarr)

**Input:** one or more datasets holding `.h5ad` files, and a list (CSV) of what to
convert, with the columns `name`, `h5ad`, `atomic_axes`, `coarse`, `sha256` and `gene_ids`. `h5ad` is
a file name in the input datasets, or a URL to download.

**Output:** one folder per dataset with its `.zarr` store, a `-strata.zarr` sidecar when
`atomic_axes` is given, a `.fingerprints.zarr` when `gene_ids` is given, and the h5ad under its original name.

Every store is checked against its source. If a dataset fails, the others still finish and
the run ends as failed; the logs name the one that failed.

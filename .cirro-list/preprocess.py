#!/usr/bin/env python3
"""Cirro preprocess script for the dataset-list pipeline.

The run form holds the list as CSV text, naming each h5ad by file name (or by
URL). Look the file names up in the input datasets and write the list with full
paths, for convert_list.nf to read.
"""

import csv
import io

COLUMNS = ["name", "h5ad", "atomic_axes", "coarse", "sha256", "gene_ids"]


def run(ds):
    """Entry point, factored out so it can be unit tested."""
    text = (ds.params.get("datasets") or "").strip()
    if not text:
        raise ValueError(f"The list of datasets is empty. Expected CSV with the columns {', '.join(COLUMNS)}.")
    rows = list(csv.DictReader(io.StringIO(text)))

    paths = {}
    for path in map(str, ds.files["file"]):
        paths.setdefault(path.rsplit("/", 1)[-1], set()).add(path)

    wanted = [row["h5ad"] for row in rows if "://" not in row["h5ad"]]
    missing = [name for name in wanted if name not in paths]
    if missing:
        raise ValueError(f"Not in the input datasets: {', '.join(missing)}")
    unclear = [name for name in wanted if len(paths[name]) > 1]
    if unclear:
        raise ValueError(f"In more than one input dataset: {', '.join(unclear)}")

    with open("datasets.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, COLUMNS)
        writer.writeheader()
        for row in rows:
            if "://" not in row["h5ad"]:
                (row["h5ad"],) = paths[row["h5ad"]]
            writer.writerow(row)
    ds.add_param("datasets", "datasets.csv", overwrite=True)
    ds.logger.info(f"{len(rows)} datasets to convert")


if __name__ == "__main__":
    from cirro.helpers.preprocess_dataset import PreprocessDataset

    run(PreprocessDataset.from_running())

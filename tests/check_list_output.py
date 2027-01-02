"""Check a real run of the dataset-list pipeline over tests/data/list.csv.

Usage: check_list_output.py OUTDIR
"""

import hashlib
import json
import sys
from pathlib import Path

out, data = Path(sys.argv[1]), Path(__file__).parent / "data"


def attrs(store):
    return json.loads((store / "zarr.json").read_text())["attributes"]


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


for name, h5ad, sidecar, fingerprints in (
    ("with-axes", "tiny.h5ad", True, False),
    ("no-axes", "tiny merge.h5ad", False, False),
    ("human", "tiny_human.h5ad", False, True),
):
    folder = out / name
    want = {f"{name}.zarr", h5ad, f"{name}.convert.log"}
    if sidecar:
        want |= {f"{name}-strata.zarr", f"{name}.strata.log"}
    if fingerprints:
        want |= {f"{name}.fingerprints.zarr", f"{name}.fingerprints.log"}
    assert {p.name for p in folder.iterdir()} == want, sorted(p.name for p in folder.iterdir())
    assert not (folder / h5ad).is_symlink()
    assert sha256(folder / h5ad) == sha256(data / h5ad)
    record = attrs(folder / f"{name}.zarr")["cell2zarr"]
    assert sha256(data / h5ad) in json.dumps(record), record
    if sidecar:
        strata = folder / f"{name}-strata.zarr"
        assert attrs(strata)["strata_source"]["identity"]["value"] in json.dumps(attrs(folder / f"{name}.zarr"))
        tables = {p.name for p in strata.iterdir() if p.is_dir()}
        assert tables == {"atomic", "coarse_cell_type", "coarse_cell_type_Sample Type"}, tables
    if fingerprints:
        made = attrs(folder / f"{name}.fingerprints.zarr")
        assert made["fingerprints_source"]["h5ad_sha256"] == sha256(data / h5ad), made
        assert made["fingerprints_source"]["gene_ids"] == "ensembl", made
        assert (folder / f"{name}.fingerprints.zarr/fingerprints/c/0/0").exists()
print("ok")

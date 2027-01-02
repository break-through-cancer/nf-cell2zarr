"""Unit tests for the Cirro preprocess script of the dataset-list pipeline."""

import csv
import importlib.util
from pathlib import Path

import pandas as pd
import pytest

SPEC = importlib.util.spec_from_file_location(
    "preprocess_list", Path(__file__).parent.parent / ".cirro-list" / "preprocess.py"
)
preprocess = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(preprocess)

FILES = ["s3://bucket/p/datasets/1/data/T_cells.h5ad", "s3://bucket/p/datasets/2/data/Tumor.h5ad"]
HEADER = "name,h5ad,atomic_axes,coarse,sha256,gene_ids\n"


class FakeLogger:
    def info(self, msg):
        pass


class FakeDataset:
    def __init__(self, files, datasets):
        self.files = pd.DataFrame({"file": files})
        self.params = {"datasets": datasets}
        self.logger = FakeLogger()

    def add_param(self, name, value, overwrite=False, log=True):
        assert overwrite or name not in self.params
        self.params[name] = value


@pytest.fixture(autouse=True)
def in_tmp(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)


def _run(files, datasets):
    ds = FakeDataset(files, datasets)
    preprocess.run(ds)
    with open(ds.params["datasets"], newline="") as f:
        return list(csv.DictReader(f))


def test_file_names_become_full_paths():
    rows = _run(FILES, HEADER + 't-cells,T_cells.h5ad,"cell_type,donor_id","cell_type;cell_type,donor_id",abc,ensembl\n')
    assert rows == [{
        "name": "t-cells", "h5ad": FILES[0], "atomic_axes": "cell_type,donor_id",
        "coarse": "cell_type;cell_type,donor_id", "sha256": "abc",
        "gene_ids": "ensembl",
    }]


def test_a_list_without_gene_ids_still_works():
    rows = _run(FILES, "name,h5ad,atomic_axes,coarse,sha256\nt-cells,T_cells.h5ad,,,\n")
    assert rows[0]["gene_ids"] == ""


def test_urls_are_left_alone():
    rows = _run(FILES, HEADER + "tumor,https://example.org/Tumor.h5ad,,,,\n")
    assert rows[0]["h5ad"] == "https://example.org/Tumor.h5ad"


def test_every_missing_file_is_named():
    with pytest.raises(ValueError, match="a.h5ad, b.h5ad"):
        _run(FILES, HEADER + "a,a.h5ad,,,,\nb,b.h5ad,,,,\n")


def test_two_inputs_with_the_same_file_name_are_refused():
    with pytest.raises(ValueError, match="more than one"):
        _run([FILES[0], "s3://bucket/other/T_cells.h5ad"], HEADER + "t-cells,T_cells.h5ad,,,,\n")


def test_an_empty_list_is_refused():
    with pytest.raises(ValueError, match="empty"):
        _run(FILES, "  ")

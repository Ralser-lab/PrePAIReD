"""
Contract tests for the NORMALISATION step: every method is run as a script,
exactly as nextflow.nf calls it, and the output files are checked against
what the next step expects:
    data_XX.tsv, data_XX_mask.tsv, data_XX_mask_description.tsv,
    index names Precursor.Id / filter, same precursors and samples,
    missing values kept, no ###ERROR### in step_log.txt.
"""
import numpy as np
import pandas as pd
import pytest

from conftest import requires_rscript, run_module
from synthetic import make_dataset, write_step_input

MEDIAN_SCALING = {
    "normalization_method": "median_scaling", "on_peptide_list": 0,
    "normalization_on_intersecting_precs": 1, "nan_intersect_thresh": 0.8,
    "exclude_outlier_nfs": 0, "on_mad": 1, "rel_threshold": 1, "min_nf": -1, "max_nf": 1,
}

METHODS = [
    pytest.param("python", {"normalization_method": "median"}, id="py-median"),
    pytest.param("python", {"normalization_method": "mean"}, id="py-mean"),
    pytest.param("python", {"normalization_method": "quantile", "distribution": "normal"}, id="py-quantile"),
    pytest.param("python", {"normalization_method": "quantile_ranked"}, id="py-quantile_ranked"),
    pytest.param("python", MEDIAN_SCALING, id="py-median_scaling"),
    pytest.param("R", {"normalization_method": "vsn", "on_peptide_list": 0},
                 id="R-vsn", marks=requires_rscript),
    pytest.param("R", {"normalization_method": "cyclic_loess", "span_cyclic_loess": 0.7,
                       "method_cyclic_loess": "fast", "iter_cyclic_loess": 3, "on_peptide_list": 0},
                 id="R-cyclic_loess", marks=requires_rscript),
]

PEPTIDE_LIST_PARAMETERS = {
    "normalization_method": "median_scaling", "on_peptide_list": 1,
    "normalization_on_intersecting_precs": 0, "nan_intersect_thresh": 0.8,
    "exclude_outlier_nfs": 0, "on_mad": 0, "rel_threshold": 1, "min_nf": -1, "max_nf": 1,
    "normalisation_precursors_label": None,
    "peptide_list_file_precursor_column": "Precursor.Id",
    "peptide_list_file_peptide_column": "Stripped.Sequence",
}


@pytest.fixture
def step_input(tmp_path):
    # vsn needs enough features for a stable fit
    ds = make_dataset(n_precursors=200, n_batches=3, per_batch=8, missing_rate=0.05)
    return ds, write_step_input(ds, str(tmp_path / "in"), counter="01")


def check_outputs(run, ds):
    assert run.returncode == 0, run.log + run.stdout
    assert "###ERROR###" not in run.log, run.log

    data = run.read()
    mask = run.read("_mask")
    description = run.read("_mask_description")

    # index names as written by the Python modules
    assert run.first_header_field() == "Precursor.Id"
    assert run.first_header_field("_mask") == "Precursor.Id"
    assert run.first_header_field("_mask_description") == "filter"

    # same precursors and samples, missing values stay missing, rest is finite
    assert list(data.index) == list(ds.data.index)
    assert list(data.columns) == list(ds.data.columns)
    assert data.isna().equals(ds.data.isna())
    assert np.isfinite(data.to_numpy()[ds.data.notna().to_numpy()]).all()

    # normalisation does not change the mask (R writes 1/0, Python 1.0/0.0: compare values only)
    pd.testing.assert_frame_equal(mask, ds.mask, check_names=False, check_dtype=False)
    pd.testing.assert_frame_equal(description, ds.mask_description, check_names=False, check_dtype=False)
    return data


@pytest.mark.parametrize("language, parameters", METHODS)
def test_normalisation_method_output_contract(language, parameters, step_input, tmp_path):
    ds, inputs = step_input
    run = run_module(language, "normalisation", inputs, parameters, str(tmp_path))
    data = check_outputs(run, ds)
    # the method changed the data
    assert not np.allclose(data.fillna(0), ds.data.fillna(0))


def test_peptide_list_partly_missing_warns_and_runs(step_input, tmp_path):
    ds, inputs = step_input
    peptide_list = ds.id_mapping.iloc[:12][["Stripped.Sequence", "Precursor.Id"]]
    pd.concat([peptide_list, pd.DataFrame({"Stripped.Sequence": ["NOTINDATAK"], "Precursor.Id": ["x"]})]) \
        .to_csv(tmp_path / "peptides.tsv", sep="\t", index=False)
    # NOTINDATAK has no precursor in id_mapping -> not counted; drop 2 listed precursors from the data
    ds.data = ds.data.drop(index=peptide_list["Precursor.Id"].iloc[:2])
    ds.mask = ds.mask.drop(index=peptide_list["Precursor.Id"].iloc[:2])
    inputs = write_step_input(ds, str(tmp_path / "in2"), counter="01")

    run = run_module("python", "normalisation", inputs,
                     {**PEPTIDE_LIST_PARAMETERS, "peptide_list_fp": str(tmp_path / "peptides.tsv")},
                     str(tmp_path))
    check_outputs(run, ds)
    assert "###WARNING###: 2 of 12 precursors from the peptide list are not present" in run.log


def test_peptide_list_without_present_precursor_fails_with_error(step_input, tmp_path):
    ds, inputs = step_input
    pd.DataFrame({"Stripped.Sequence": ["NOTINDATAK"], "Precursor.Id": ["x"]}) \
        .to_csv(tmp_path / "peptides.tsv", sep="\t", index=False)
    run = run_module("python", "normalisation", inputs,
                     {**PEPTIDE_LIST_PARAMETERS, "peptide_list_fp": str(tmp_path / "peptides.tsv")},
                     str(tmp_path))
    assert run.returncode != 0
    assert "###ERROR###" in run.log
    assert "None of the precursors from the peptide list are present" in run.log


def test_no_samples_after_outlier_exclusion_fails_with_error(step_input, tmp_path):
    ds, inputs = step_input
    parameters = dict(MEDIAN_SCALING, exclude_outlier_nfs=1, on_mad=1, rel_threshold=0)
    run = run_module("python", "normalisation", inputs, parameters, str(tmp_path))
    assert run.returncode != 0
    assert "###ERROR###" in run.log
    assert "No samples remaining after outlier exclusion" in run.log

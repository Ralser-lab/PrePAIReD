"""
Contract tests: every error of an R module reaches step_log.txt as ###ERROR### (exactly once)
and the script exits with a non-zero code, also for errors raised outside run_with_logging
(input checks before the method runs, file reading).
"""
import os

import pytest

from conftest import requires_rscript, run_module
from synthetic import make_dataset, write_step_input
from synthetic_summarisation import make_parallel_dataset
from synthetic_correction import correction_dataset
from test_correction_cli import LIMMA, presence_dataset

pytestmark = requires_rscript

R_SUMMARISATION = {"feature_col": "Precursor.Id", "min_feat_per_prot": 1, "summarization_method": "medianpolish"}


def summarisation_dataset():
    return make_parallel_dataset(precursors_per_protein=(3, 3, 2))


def no_overlap_mapping(ds):
    ds.id_mapping["Precursor.Id"] = "OTHER_" + ds.id_mapping["Precursor.Id"]
    return ds


def no_overlap_metadata(ds):
    ds.metadata["Sample.Name"] = "OTHER_" + ds.metadata["Sample.Name"]
    return ds


def duplicate_precursor(ds):
    ds.data = ds.data.rename(index={ds.data.index[1]: ds.data.index[0]})
    ds.mask = ds.mask.rename(index={ds.mask.index[1]: ds.mask.index[0]})
    return ds


CASES = [
    pytest.param("summarisation", summarisation_dataset, None, {**R_SUMMARISATION, "feature_col": "NotAColumn"},
                 "do not exist in id mapping file", id="summarisation-missing-column"),
    pytest.param("summarisation", summarisation_dataset, no_overlap_mapping, R_SUMMARISATION,
                 "No overlap between row names of data and feature ids", id="summarisation-no-overlap"),
    pytest.param("summarisation", summarisation_dataset, None, {**R_SUMMARISATION, "min_feat_per_prot": 100},
                 "No protein with any value left after summarisation", id="summarisation-no-protein-left"),
    pytest.param("correction", presence_dataset, None,
                 dict(LIMMA, check_feature_presence_batch=1, presence_batch_threshold=0.67),
                 "precursor(s) affected in total", id="correction-presence"),
    pytest.param("correction", lambda: correction_dataset(per_batch=8), no_overlap_metadata, LIMMA,
                 "No overlap between data columns and metadata sample ids", id="correction-no-overlap"),
    pytest.param("normalisation", lambda: make_dataset(n_precursors=40, n_batches=2, per_batch=6),
                 duplicate_precursor, {"normalization_method": "vsn"}, "duplicate", id="duplicate-id-in-data"),
]


@pytest.mark.parametrize("module, make, modify, parameters, message", CASES)
def test_r_error_outside_run_with_logging_is_logged(module, make, modify, parameters, message, tmp_path):
    ds = make()
    if modify is not None:
        ds = modify(ds)
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module("R", module, inputs, parameters, str(tmp_path))
    assert run.returncode != 0
    errors = [l for l in run.log.splitlines() if l.startswith("###ERROR###")]
    assert len(errors) == 1, run.log
    # the message may span several lines (e.g. presence check per batch level)
    assert message in run.log[run.log.index("###ERROR###"):], run.log
    assert not os.path.exists(run.output())


def test_r_error_inside_run_with_logging_is_logged_once(tmp_path):
    # lcg without estimable sigma: raised inside run_with_logging, must not be logged twice
    ds = make_dataset(n_precursors=40, n_batches=2, per_batch=6)
    ds.data.iloc[:, 1:] = float("nan")
    ds.mask = ds.data.notna().astype(float)
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module("R", "imputation", inputs,
                     {"simple_imputation": 1, "imputation_method": "lcg", "cutoff_feat_complete": 0.5,
                      "center": None, "sigma": None}, str(tmp_path))
    assert run.returncode != 0
    errors = [l for l in run.log.splitlines() if l.startswith("###ERROR###")]
    assert len(errors) == 1 and "sigma" in errors[0], run.log

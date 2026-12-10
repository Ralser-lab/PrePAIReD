"""
Contract tests: no or unknown method in every module (Python and R).

The method parameter is missing, null, empty or unknown; all four are handled the same:
- FILTERING_WIDE, NORMALISATION, IMPUTATION, CORRECTION: ###WARNING### naming the allowed
  methods, data and mask passed on unchanged, exit code 0.
- SUMMARISATION: ###ERROR### naming the allowed methods, exit code != 0, no output
  (the precursor table would otherwise be passed on as protein output).
"""
import os

import numpy as np
import pandas as pd
import pytest

from conftest import requires_rscript, run_module
from synthetic import make_dataset, write_step_input
from synthetic_filtering_wide import make_filtering_dataset
from synthetic_summarisation import make_parallel_dataset
from synthetic_correction import correction_dataset

MISSING = object()
CASES = [pytest.param(MISSING, id="missing"), pytest.param(None, id="null"),
         pytest.param("", id="empty"), pytest.param("foo", id="unknown")]


def small_dataset():
    return make_dataset(n_precursors=40, n_batches=2, per_batch=6, missing_rate=0.1)


def run_with_method(language, module, key, value, base, ds, tmp_path):
    params = {k: v for k, v in base.items() if k != key}
    if value is not MISSING:
        params[key] = value
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    return run_module(language, module, inputs, params, str(tmp_path))


PASS_THROUGH = [
    pytest.param("python", "filtering_wide", "filtering_wide_methods", {}, make_filtering_dataset,
                 "No filtering methods provided", id="py-filtering_wide"),
    pytest.param("python", "normalisation", "normalization_method", {}, small_dataset,
                 "Unknown normalization method", id="py-normalisation"),
    pytest.param("R", "normalisation", "normalization_method", {}, small_dataset,
                 "Unknown normalization method", id="R-normalisation", marks=requires_rscript),
    pytest.param("python", "imputation", "imputation_method",
                 {"simple_imputation": 1, "replace_zeros_with_nan": 0, "missingness_threshold_over_whole_dataset": 1.0},
                 small_dataset, "Unknown imputation method", id="py-imputation"),
    pytest.param("R", "imputation", "imputation_method", {"simple_imputation": 1}, small_dataset,
                 "Unknown imputation method", id="R-imputation", marks=requires_rscript),
    pytest.param("python", "correction", "correct_method", {"batch_cols_meta": ["MS.Batch"]},
                 lambda: correction_dataset(per_batch=8), "Unknown correction method", id="py-correction"),
    pytest.param("R", "correction", "correct_method", {"batch_cols_meta": ["MS.Batch"]},
                 lambda: correction_dataset(per_batch=8), "Unknown correction method", id="R-correction",
                 marks=requires_rscript),
]


@pytest.mark.parametrize("value", CASES)
@pytest.mark.parametrize("language, module, key, base, make, message", PASS_THROUGH)
def test_no_or_unknown_method_passes_data_on_with_warning(language, module, key, base, make, message, value, tmp_path):
    ds = make()
    run = run_with_method(language, module, key, value, base, ds, tmp_path)
    assert run.returncode == 0, run.log + run.stdout
    assert "###ERROR###" not in run.log, run.log
    if module == "filtering_wide" and value == "foo":
        message = "Unknown filtering method"
    warning = [l for l in run.log.splitlines() if "###WARNING###" in l and message in l]
    assert warning, run.log
    if value == "foo":
        assert "Allowed:" in warning[0], warning[0]
    # data and mask passed on unchanged
    data = run.read()
    pd.testing.assert_frame_equal(data, ds.data, check_names=False, check_dtype=False)
    pd.testing.assert_frame_equal(run.read("_mask"), ds.mask, check_names=False, check_dtype=False)


SUMMARISATION_BASE = {"top_n_peptides": 3, "weights": None, "min_peptides": 1, "seq_col": "Precursor.Id",
                      "feature_col": "Precursor.Id", "min_feat_per_prot": 1}


@pytest.mark.parametrize("value", CASES)
@pytest.mark.parametrize("language", ["python", pytest.param("R", marks=requires_rscript)])
def test_summarisation_no_or_unknown_method_fails(language, value, tmp_path):
    ds = make_parallel_dataset(precursors_per_protein=(3, 3, 2))
    run = run_with_method(language, "summarisation", "summarization_method", value, SUMMARISATION_BASE, ds, tmp_path)
    assert run.returncode != 0
    error = [l for l in run.log.splitlines() if "###ERROR###" in l and "Unknown summarization method" in l]
    assert error and "Allowed:" in error[0], run.log + run.stdout
    assert "Traceback" not in run.log + run.stdout
    assert not os.path.exists(run.output())

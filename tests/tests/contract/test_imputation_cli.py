"""
Contract tests for the IMPUTATION step: every method is run as a script,
exactly as nextflow.nf calls it, and the output files are checked against
what the next step expects:
    data_XX.tsv, data_XX_mask.tsv, data_XX_mask_description.tsv,
    index names Precursor.Id / filter, same precursors and samples,
    measured values unchanged, missing values imputed,
    mask = input mask + 0.99 ("Imputed") at every imputed position,
    no ###ERROR### in step_log.txt.
"""
import os

import numpy as np
import pandas as pd
import pytest

from conftest import requires_rscript, run_module
from synthetic import make_dataset, write_step_input

# parameters of the simple imputation (missingness_threshold_over_whole_dataset is mandatory)
SIMPLE = {
    "simple_imputation": 1, "replace_zeros_with_nan": 1, "missingness_threshold_over_whole_dataset": 1.0,
    "knn_k": 5, "knn_weights": "distance", "knn_metric": "nan_euclidean",
    "minval_noise_shift": 0.15, "minval_noise_width": 0.3,
    "graphbased_imputation_impute_modifications": 1, "graphbased_imputation_fixed_modifications": "UniMod:4",
    "graphbased_imputation_threshold": 1, "graphbased_imputation_min_ratio_observations": 1,
    "graphbased_imputation_weighting": 0, "graphbased_imputation_consistency_weighting": 0,
}

# full parameter set for simple_imputation = 0 (missingness types, hierarchies)
ADVANCED = {
    **SIMPLE, "simple_imputation": 0, "imputation_method": "minval",
    "hierarchical_imputation": 0, "impute_over_whole_dataset": 1, "overwrite_imputation_procedures": 0,
    "imputation_sample_hierarchies": "MS.Batch", "missingness_imputation_thresholds": "0.5",
    "imputation_method_ProtAbsence": "minval", "imputation_method_HA": "knn", "imputation_method_LA": "minval",
    "imputation_method_ProtAbsenceHA": "minval", "imputation_method_ProtAbsenceLA": "minval",
    "eval_missingness_on_protein_presence": 0, "missingness_type_protein_absence": "ProtAbsence",
    "remember_missingness_type_in_mask": 0, "define_protein_missingness_on_filter_mask": 1,
    "eval_missingness_by_detection_threshold": 0, "level_for_intensity_dependent_missingness_estimation": None,
    "intensity_dependent_missingness_decision_boundary": 0.5,
    "intensity_dependent_missingness_detection_proportion_cap": 1,
    "intensity_dependent_missingness_fit_method": "logit-linear", "intensity_dependent_missingness_n_knots": 3,
    "save_intermediate_output_for_QA": 0,
}

PY_METHODS = ["knn", "knn-ML", "minval", "minval-noise", "meanval", "meanval-noise",
              "medianval", "medianval-noise", "bpca", "graphbased"]

R_METHODS = [
    pytest.param({"imputation_method": "missforest", "maxiter": 2, "ntree": 10, "export_output_missForest": 0},
                 id="R-missforest", marks=requires_rscript),
    pytest.param({"imputation_method": "bpca_R", "nPCs_imputeR": None, "export_output_pcaMethods": 0},
                 id="R-bpca_R", marks=requires_rscript),
    pytest.param({"imputation_method": "ppca", "nPCs_imputeR": 3, "export_output_pcaMethods": 0},
                 id="R-ppca", marks=requires_rscript),
    pytest.param({"imputation_method": "ppm", "n_multi_impute": 2, "export_output_ppm": 0},
                 id="R-ppm", marks=requires_rscript),
    # cutoff 1: every precursor with a missing value is imputed
    pytest.param({"imputation_method": "lcg", "center": None, "sigma": None, "cutoff_feat_complete": 1.0},
                 id="R-lcg", marks=requires_rscript),
]


def subdir(tmp_path, name):
    """Separate work directory for a second run in the same test."""
    path = tmp_path / name
    path.mkdir()
    return str(path)


def small_dataset(**kwargs):
    kwargs = {"n_precursors": 40, "n_batches": 2, "per_batch": 6, "missing_rate": 0.1, **kwargs}
    return make_dataset(**kwargs)


@pytest.fixture
def step_input(tmp_path):
    ds = small_dataset()
    return ds, write_step_input(ds, str(tmp_path / "in"), counter="01")


def intensity_dependent_dataset():
    """Missingness depends on intensity (low-abundant precursors are missing more often);
    protein P00000 (first 3 precursors) is completely absent in sample S1_02."""
    ds = make_dataset(n_precursors=45, n_batches=2, per_batch=6, missing_rate=0.0, seed=3)
    rng = np.random.default_rng(0)
    prob_missing = 0.6 / (1 + np.exp((ds.data.to_numpy() - 13) * 1.5))
    ds.data = ds.data.mask(rng.random(ds.data.shape) < prob_missing)
    ds.data.loc[ds.data.index[:3], "S1_02"] = np.nan
    ds.mask = ds.data.notna().astype(float)
    return ds


def check_outputs(run, ds, not_imputed=None):
    """
    not_imputed: boolean frame of missing positions that are expected to stay missing
    (default: none). Returns data, mask, description.
    """
    assert run.returncode == 0, run.log + run.stdout
    assert "###ERROR###" not in run.log, run.log

    data = run.read()
    mask = run.read("_mask")
    description = run.read("_mask_description")

    assert run.first_header_field() == "Precursor.Id"
    assert run.first_header_field("_mask") == "Precursor.Id"
    assert run.first_header_field("_mask_description") == "filter"

    assert list(data.index) == list(ds.data.index)
    assert list(data.columns) == list(ds.data.columns)
    assert list(mask.index) == list(ds.data.index)
    assert list(mask.columns) == list(ds.data.columns)

    measured = ds.data.notna().to_numpy()
    np.testing.assert_allclose(data.to_numpy()[measured], ds.data.to_numpy()[measured])
    if not_imputed is None:
        not_imputed = pd.DataFrame(False, index=ds.data.index, columns=ds.data.columns)
    pd.testing.assert_frame_equal(data.isna(), not_imputed, check_names=False)
    assert np.isfinite(data.to_numpy()[data.notna().to_numpy()]).all()

    # imputed positions get +0.99 ("Imputed"), everything else unchanged (R writes 1/0: compare values)
    imputed = ds.data.isna() & ~not_imputed
    expected_mask = ds.mask + 0.99 * imputed.astype(float)
    pd.testing.assert_frame_equal(mask, expected_mask, check_names=False, check_dtype=False)
    return data, mask, description


# --------------------------------------------------------------------------- #
# every method                                                                #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("method", PY_METHODS)
def test_python_method_output_contract(method, step_input, tmp_path):
    ds, inputs = step_input
    run = run_module("python", "imputation", inputs, {**SIMPLE, "imputation_method": method}, str(tmp_path))
    _, _, description = check_outputs(run, ds)
    pd.testing.assert_frame_equal(description, ds.mask_description, check_names=False)
    assert "100.0% of the missing values were imputed" in run.log


@pytest.mark.parametrize("extra, expected_q, warns", [
    pytest.param({}, 10, False, id="parameter-missing"),          # older parameter files: all components
    pytest.param({"nPCs_impute": None}, 10, False, id="None"),     # 12 samples, 40 precursors: min(39, 10)
    pytest.param({"nPCs_impute": 4}, 4, False, id="4"),
    pytest.param({"nPCs_impute": 50}, 10, True, id="too-large"),
])
def test_python_bpca_number_of_components(extra, expected_q, warns, step_input, tmp_path):
    ds, inputs = step_input
    run = run_module("python", "imputation", inputs, {**SIMPLE, "imputation_method": "bpca", **extra}, str(tmp_path))
    check_outputs(run, ds)
    assert f"bpca imputation with {expected_q} principal components." in run.log, run.log
    assert ("###WARNING###: nPCs_impute = 50 is outside the possible range 1 to 10" in run.log) == warns


def test_python_bpca_number_of_components_for_missingness_types(tmp_path):
    ds = intensity_dependent_dataset()
    inputs = write_step_input(ds, str(tmp_path / "in"))
    parameters = {**ADVANCED, "eval_missingness_by_detection_threshold": 1,
                  "imputation_method_HA": "bpca", "imputation_method_LA": "bpca", "nPCs_impute": 3}
    run = run_module("python", "imputation", inputs, parameters, str(tmp_path))
    check_outputs(run, ds)
    assert "bpca imputation with 3 principal components." in run.log, run.log
    assert "principal components." in run.log and "with 10 principal" not in run.log


@pytest.mark.parametrize("parameters", R_METHODS)
def test_R_method_output_contract(parameters, step_input, tmp_path):
    ds, inputs = step_input
    run = run_module("R", "imputation", inputs, {"simple_imputation": 1, **parameters}, str(tmp_path))
    _, _, description = check_outputs(run, ds)
    pd.testing.assert_frame_equal(description, ds.mask_description, check_names=False, check_dtype=False)
    assert f"Finished {parameters['imputation_method']}" in " ".join(run.log.split())


# --------------------------------------------------------------------------- #
# Python: thresholds, seeds, special inputs                                   #
# --------------------------------------------------------------------------- #
def test_missingness_threshold_leaves_sparse_precursors_unimputed(tmp_path):
    ds = small_dataset(missing_rate=0.05)
    sparse = ds.data.index[:3]
    ds.data.loc[sparse, ds.data.columns[:8]] = np.nan  # 8 of 12 samples missing (> 50 %)
    ds.mask = ds.data.notna().astype(float)
    inputs = write_step_input(ds, str(tmp_path / "in"))
    run = run_module("python", "imputation", inputs,
                     {**SIMPLE, "imputation_method": "minval", "missingness_threshold_over_whole_dataset": 0.5},
                     str(tmp_path))
    not_imputed = pd.DataFrame(False, index=ds.data.index, columns=ds.data.columns)
    not_imputed.loc[sparse] = ds.data.loc[sparse].isna()
    check_outputs(run, ds, not_imputed=not_imputed)
    assert "3 precursors with missingness above 50.0% are not imputed in this step" in run.log


def test_missing_mandatory_threshold_fails_with_error(step_input, tmp_path):
    ds, inputs = step_input
    parameters = {k: v for k, v in SIMPLE.items() if k != "missingness_threshold_over_whole_dataset"}
    run = run_module("python", "imputation", inputs, {**parameters, "imputation_method": "minval"}, str(tmp_path))
    assert run.returncode != 0
    assert "###ERROR###" in run.log
    assert "missingness_threshold_over_whole_dataset" in run.log


def test_precursor_without_measured_value_stays_missing(tmp_path):
    ds = small_dataset()
    ds.data.iloc[0] = np.nan
    ds.mask = ds.data.notna().astype(float)
    inputs = write_step_input(ds, str(tmp_path / "in"))
    run = run_module("python", "imputation", inputs, {**SIMPLE, "imputation_method": "knn"}, str(tmp_path))
    not_imputed = pd.DataFrame(False, index=ds.data.index, columns=ds.data.columns)
    not_imputed.iloc[0] = True
    check_outputs(run, ds, not_imputed=not_imputed)


def test_seed_makes_random_method_reproducible(step_input, tmp_path):
    ds, inputs = step_input
    parameters = {**SIMPLE, "imputation_method": "minval-noise"}
    first = run_module("python", "imputation", inputs, parameters, subdir(tmp_path, "a"))
    second = run_module("python", "imputation", inputs, parameters, subdir(tmp_path, "b"))
    other = run_module("python", "imputation", inputs, {**parameters, "seed": 7}, subdir(tmp_path, "c"))
    pd.testing.assert_frame_equal(first.read(), second.read())
    assert not np.allclose(first.read().to_numpy(), other.read().to_numpy())
    np.testing.assert_allclose(first.read().to_numpy()[ds.data.notna().to_numpy()],
                               other.read().to_numpy()[ds.data.notna().to_numpy()])


def test_without_missing_values_data_and_mask_unchanged(tmp_path):
    ds = small_dataset(missing_rate=0.0)
    inputs = write_step_input(ds, str(tmp_path / "in"))
    run = run_module("python", "imputation", inputs, {**SIMPLE, "imputation_method": "knn"}, str(tmp_path))
    check_outputs(run, ds)
    assert "No missing values identified, imputation skipped" in run.log


def test_zeros_are_replaced_and_imputed(tmp_path):
    ds = small_dataset(missing_rate=0.0)
    ds.data.iloc[2, 3] = 0.0
    ds.mask = ds.data.notna().astype(float)  # the zero counts as measured in the input mask
    inputs = write_step_input(ds, str(tmp_path / "in"))
    run = run_module("python", "imputation", inputs, {**SIMPLE, "imputation_method": "minval"}, str(tmp_path))
    assert run.returncode == 0, run.log
    data = run.read()
    assert data.iloc[2, 3] == pytest.approx(ds.data.iloc[2].drop(ds.data.columns[3]).min())
    # current behaviour: the zero was "measured and kept" (1) in the input mask -> 1 + 0.99
    assert run.read("_mask").iloc[2, 3] == pytest.approx(1.99)

    keep = run_module("python", "imputation", inputs,
                      {**SIMPLE, "imputation_method": "minval", "replace_zeros_with_nan": 0},
                      subdir(tmp_path, "keep"))
    assert keep.read().iloc[2, 3] == 0.0
    check_outputs(keep, ds)


# --------------------------------------------------------------------------- #
# Python: missingness types and hierarchical imputation (simple_imputation=0)  #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("extra", [
    pytest.param({}, id="no-missingness-types"),
    pytest.param({"eval_missingness_by_detection_threshold": 1}, id="HA-LA"),
    pytest.param({"eval_missingness_on_protein_presence": 1}, id="ProtAbsence"),
    pytest.param({"eval_missingness_on_protein_presence": 1, "eval_missingness_by_detection_threshold": 1},
                 id="ProtAbsence-HA-LA"),
])
def test_missingness_types_impute_everything(extra, tmp_path):
    ds = intensity_dependent_dataset()
    inputs = write_step_input(ds, str(tmp_path / "in"))
    run = run_module("python", "imputation", inputs, {**ADVANCED, **extra}, str(tmp_path))
    _, _, description = check_outputs(run, ds)
    pd.testing.assert_frame_equal(description, ds.mask_description, check_names=False)
    if extra.get("eval_missingness_by_detection_threshold"):
        assert "Decision boundary for intensity dependent missingness estimation" in run.log
    if extra.get("eval_missingness_on_protein_presence"):
        assert "defined as missing due to protein absence" in run.log


def test_no_imputation_for_one_missingness_type(tmp_path):
    # "no_imputation" (allowed for the missingness-type methods): values of that type stay missing,
    # all others are imputed
    ds = intensity_dependent_dataset()
    inputs = write_step_input(ds, str(tmp_path / "in"))
    parameters = {**ADVANCED, "eval_missingness_by_detection_threshold": 1, "imputation_method_LA": "no_imputation"}
    run = run_module("python", "imputation", inputs, parameters, str(tmp_path))
    assert run.returncode == 0, run.log
    assert "###ERROR###" not in run.log
    assert "were imputed using imputation method no_imputation" in run.log
    data, mask = run.read(), run.read("_mask")
    still_missing = data.loc[ds.data.index, ds.data.columns].isna()
    assert still_missing.to_numpy().any()                                  # LA values stay missing
    assert (still_missing.to_numpy() <= ds.data.isna().to_numpy()).all()   # measured values untouched
    assert (still_missing.to_numpy() != ds.data.isna().to_numpy()).any()   # HA values imputed
    # values left missing are not marked as imputed
    assert (mask.loc[ds.data.index, ds.data.columns].to_numpy()[still_missing.to_numpy()] == 0).all()


@pytest.mark.parametrize("parameters", [
    pytest.param({**SIMPLE, "imputation_method": "minval_noise"}, id="simple"),
    pytest.param({**ADVANCED, "eval_missingness_by_detection_threshold": 1, "imputation_method_HA": "minval_noise"},
                 id="missingness-type"),
    pytest.param({**ADVANCED, "hierarchical_imputation": 1, "impute_over_whole_dataset": 0,
                  "imputation_method_HA": "minval_noise", "eval_missingness_by_detection_threshold": 1},
                 id="hierarchical"),
    # kNN-like typo: must give the clear message, not int(NaN) from reading k
    pytest.param({**ADVANCED, "hierarchical_imputation": 1, "impute_over_whole_dataset": 0,
                  "imputation_method_HA": "knn_ML", "eval_missingness_by_detection_threshold": 1},
                 id="hierarchical-knn-typo"),
])
def test_unknown_imputation_method_warns_and_leaves_values_missing(parameters, tmp_path):
    # unknown method (also kNN-like typo): ###WARNING### with the allowed methods, values of
    # that missingness type are not imputed, the step finishes
    ds = intensity_dependent_dataset()
    inputs = write_step_input(ds, str(tmp_path / "in"))
    run = run_module("python", "imputation", inputs, parameters, str(tmp_path))
    assert run.returncode == 0, run.log + run.stdout
    assert "###ERROR###" not in run.log, run.log
    warning = [l for l in run.log.splitlines() if "###WARNING###: Unknown imputation method" in l]
    assert warning and "not imputed. Allowed: knn, knn-ML" in warning[0], run.log
    data = run.read()
    measured = ds.data.notna().to_numpy()
    np.testing.assert_allclose(data.to_numpy()[measured], ds.data.to_numpy()[measured])
    assert data.isna().to_numpy().sum() > 0  # values of the unknown method's type stay missing


@pytest.mark.parametrize("extra", [
    pytest.param({"eval_missingness_by_detection_threshold": 1}, id="missingness-types"),
    # impute_over_whole_dataset=1: per-batch step first, then the rest over the whole dataset (no values left missing)
    pytest.param({"hierarchical_imputation": 1, "impute_over_whole_dataset": 1}, id="hierarchical"),
])
def test_measured_zero_is_kept_without_replace_zeros(extra, tmp_path):
    # replace_zeros_with_nan=0: a measured value of 0 is a value, it must not be lost during imputation
    ds = intensity_dependent_dataset()
    measured = ds.data.stack().index[5]
    ds.data.loc[measured] = 0.0
    inputs = write_step_input(ds, str(tmp_path / "in"))
    run = run_module("python", "imputation", inputs, {**ADVANCED, **extra, "replace_zeros_with_nan": 0}, str(tmp_path))
    data, _, _ = check_outputs(run, ds)
    assert data.loc[measured] == 0.0


def test_remember_missingness_type_in_mask(tmp_path):
    ds = intensity_dependent_dataset()
    inputs = write_step_input(ds, str(tmp_path / "in"))
    parameters = {**ADVANCED, "eval_missingness_on_protein_presence": 1,
                  "eval_missingness_by_detection_threshold": 1, "remember_missingness_type_in_mask": 1}
    run = run_module("python", "imputation", inputs, parameters, str(tmp_path))
    assert run.returncode == 0, run.log
    data, mask, description = run.read(), run.read("_mask"), run.read("_mask_description")
    assert not data.isna().any().any()
    assert run.first_header_field("_mask_description") == "filter"
    # original codes kept, one new code (0.1, 0.2, ...) per missingness type
    pd.testing.assert_frame_equal(description.iloc[:len(ds.mask_description)], ds.mask_description,
                                  check_names=False)
    new = description.iloc[len(ds.mask_description):]
    assert set(new.index) <= {"ProtAbsence", "HA", "LA", "ProtAbsence/HA", "ProtAbsence/LA"}
    np.testing.assert_allclose(sorted(new["value"]), [0.1 * (i + 1) for i in range(len(new))])
    missing = ds.data.isna().to_numpy()
    assert set(np.round(mask.to_numpy()[missing], 6)) <= set(np.round(new["value"], 6))
    np.testing.assert_array_equal(mask.to_numpy()[~missing], ds.mask.to_numpy()[~missing])
    # absent protein P00000 in S1_02 is labelled with a ProtAbsence code
    absent_codes = description.loc[[i for i in new.index if i.startswith("ProtAbsence")], "value"]
    assert np.isin(np.round(mask.loc[ds.data.index[:3], "S1_02"], 6), np.round(absent_codes, 6)).all()


def test_remember_missingness_type_without_missingness_evaluation(tmp_path):
    # no missingness evaluation -> all missing values are "simple": parameter ignored with a warning,
    # imputed values get the "Imputed" code (as with simple_imputation=1)
    ds = intensity_dependent_dataset()
    inputs = write_step_input(ds, str(tmp_path / "in"))
    run = run_module("python", "imputation", inputs, {**ADVANCED, "remember_missingness_type_in_mask": 1},
                     str(tmp_path))
    assert run.returncode == 0, run.log
    assert "###ERROR###" not in run.log
    assert "###WARNING###: remember_missingness_type_in_mask ignored" in run.log
    assert not run.read().isna().any().any()
    mask = run.read("_mask")
    imputed = ds.data.isna()
    assert np.allclose(mask.loc[ds.data.index, ds.data.columns].to_numpy()[imputed.to_numpy()], 0.99)
    assert "simple" not in run.read("_mask_description").index


@pytest.mark.parametrize("over_whole_dataset", [0, 1])
def test_hierarchical_imputation_per_batch(over_whole_dataset, tmp_path):
    ds = intensity_dependent_dataset()
    inputs = write_step_input(ds, str(tmp_path / "in"))
    parameters = {**ADVANCED, "hierarchical_imputation": 1, "impute_over_whole_dataset": over_whole_dataset,
                  "imputation_sample_hierarchies": "MS.Batch", "missingness_imputation_thresholds": "0.5"}
    run = run_module("python", "imputation", inputs, parameters, str(tmp_path))

    # imputation table written to the working directory (published by nextflow.nf)
    table = pd.read_csv(os.path.join(run.out_dir, "imputation_procedures.tsv"), sep="\t")
    assert list(table.columns[:2]) == ["MS.Batch", "missingness_thresh"]
    assert set(table["MS.Batch"]) == {1, 2}
    assert "Imputing per sample hierarchy: MS.Batch" in run.log

    if over_whole_dataset:
        check_outputs(run, ds)
    else:
        # per batch only precursors with missingness <= 50 % in that batch are imputed
        batch = ds.metadata.set_index("Sample.Name").loc[ds.data.columns, "MS.Batch"]
        not_imputed = pd.DataFrame(False, index=ds.data.index, columns=ds.data.columns)
        for b in batch.unique():
            cols = batch.index[batch == b]
            sparse = ds.data[cols].isna().mean(axis=1) > 0.5
            not_imputed.loc[sparse, cols] = ds.data.loc[sparse, cols].isna()
        assert not_imputed.any().any()
        check_outputs(run, ds, not_imputed=not_imputed)


# --------------------------------------------------------------------------- #
# R                                                                           #
# --------------------------------------------------------------------------- #
@requires_rscript
def test_R_seed_makes_lcg_reproducible(step_input, tmp_path):
    ds, inputs = step_input
    parameters = {"imputation_method": "lcg", "center": None, "sigma": None, "cutoff_feat_complete": 1.0}
    runs = []
    for name, seed in (("a", 42), ("b", 42), ("c", 7)):
        runs.append(run_module("R", "imputation", inputs, {**parameters, "seed": seed}, subdir(tmp_path, name)))
    first, second, other = (r.read() for r in runs)
    pd.testing.assert_frame_equal(first, second)
    assert not np.allclose(first.to_numpy(), other.to_numpy())


@requires_rscript
def test_R_lcg_marks_only_imputed_values(step_input, tmp_path):
    ds, inputs = step_input
    # 10 % missing at random: every precursor is >= 50 % complete -> lcg imputes nothing
    run = run_module("R", "imputation", inputs,
                     {"imputation_method": "lcg", "center": None, "sigma": None, "cutoff_feat_complete": 0.5},
                     str(tmp_path))
    check_outputs(run, ds, not_imputed=ds.data.isna())


@requires_rscript
def test_R_lcg_with_given_center_and_sigma(step_input, tmp_path):
    ds, inputs = step_input
    run = run_module("R", "imputation", inputs,
                     {"imputation_method": "lcg", "center": 10.0, "sigma": 0.5, "cutoff_feat_complete": 1.0},
                     str(tmp_path))
    data, _, _ = check_outputs(run, ds)
    imputed = data.to_numpy()[ds.data.isna().to_numpy()]
    assert abs(imputed.mean() - 10.0) < 0.5


@requires_rscript
@pytest.mark.parametrize("method", ["bpca_R", "ppca"])
def test_R_pca_with_precursor_without_measured_value(method, tmp_path):
    ds = small_dataset()
    ds.data.iloc[0] = np.nan
    ds.mask = ds.data.notna().astype(float)
    inputs = write_step_input(ds, str(tmp_path / "in"))
    run = run_module("R", "imputation", inputs,
                     {"imputation_method": method, "nPCs_imputeR": 3, "export_output_pcaMethods": 0},
                     str(tmp_path))
    assert run.returncode == 0, run.log
    assert os.path.exists(run.output())
    assert "###WARNING###: 1 of" in run.log and "precursors without any measured value" in run.log
    data, mask = run.read(), run.read("_mask")
    first = ds.data.index[0]
    # excluded precursor stays missing and is not marked as imputed, all others are imputed
    assert data.loc[first].isna().all()
    assert not data.drop(index=first).isna().any().any()
    assert (mask.loc[first] == 0).all()


@requires_rscript
def test_R_unknown_imputation_method_warns_and_passes_data_on(step_input, tmp_path):
    # e.g. the Python name "bpca" given to the R module
    ds, inputs = step_input
    run = run_module("R", "imputation", inputs, {"imputation_method": "bpca"}, str(tmp_path))
    assert run.returncode == 0, run.log + run.stdout
    assert "###WARNING###: Unknown imputation method 'bpca' for the R imputation module, not imputed." in run.log, run.log
    pd.testing.assert_frame_equal(run.read(), ds.data, check_names=False, check_dtype=False)
    pd.testing.assert_frame_equal(run.read("_mask"), ds.mask, check_names=False, check_dtype=False)


@requires_rscript
def test_R_lcg_without_estimable_sigma_is_reported_in_log(tmp_path):
    # at most one measured value per precursor -> no sd -> step stops with ###ERROR### (before: silently nothing imputed)
    ds = small_dataset()
    ds.data.iloc[:, 1:] = np.nan
    ds.mask = ds.data.notna().astype(float)
    inputs = write_step_input(ds, str(tmp_path / "in"))
    run = run_module("R", "imputation", inputs,
                     {"imputation_method": "lcg", "cutoff_feat_complete": 0.5, "center": None, "sigma": None},
                     str(tmp_path))
    assert run.returncode != 0
    assert "###ERROR###" in run.log and "sigma" in run.log, run.log
    assert not os.path.exists(run.output())


def test_R_pca_failure_is_reported_in_log(tmp_path):
    # an error inside pcaMethods stops the step visibly with ###ERROR### in the log (not silently):
    # no measured value at all -> everything excluded, pcaMethods gets an empty matrix
    ds = small_dataset()
    ds.data.iloc[:, :] = np.nan
    ds.mask = ds.data.notna().astype(float)
    inputs = write_step_input(ds, str(tmp_path / "in"))
    run = run_module("R", "imputation", inputs,
                     {"imputation_method": "bpca_R", "nPCs_imputeR": None, "export_output_pcaMethods": 0},
                     str(tmp_path))
    assert run.returncode != 0
    assert "###ERROR###" in run.log
    assert not os.path.exists(run.output())

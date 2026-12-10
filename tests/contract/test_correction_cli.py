"""
Contract tests for the CORRECTION step: every method is run as a script,
exactly as nextflow.nf calls it (Python: combat, harmony, adjust_confounders,
adjust_confounders_batchwise; R: combat_r, limma).

ComBat: the corrected data_XX.tsv must never be all-NaN for valid input, and keep
precursors, samples, index names and missing values.
All methods: data_XX.tsv, data_XX_mask.tsv, data_XX_mask_description.tsv with
index names Precursor.Id / filter, batch or covariate effect reduced, errors
reported as ###ERROR### in step_log.txt with a non-zero exit code.
"""
import os

import numpy as np
import pandas as pd
import pytest

from conftest import requires_rscript, run_module
from synthetic import make_dataset, write_step_input
from synthetic_correction import add_covariate, batch_spread, correction_dataset, mean_abs_corr

COMBAT = {
    "correct_method": "combat",
    "combat_fitsamples_meta_column": None, "combat_fitsamples_meta_level": None,
    "combat_cols_preserve_meta": None, "combat_cols_adjust_meta": None,
    "combat_cols_adjust_dtypes": None,
    "batch_cols_meta": ["MS.Batch"],
    "check_feature_presence_batch": 0,
}
COMBAT_R = {
    "correct_method": "combat_r", "batch_cols_meta": ["MS.Batch"],
    "combat_cols_preserve_meta": None, "fitsamples_idx_list": None,
    "par.prior": 1, "check_feature_presence_batch": 0,
}


@pytest.mark.parametrize("language, parameters", [
    pytest.param("python", COMBAT, id="py-combat"),
    pytest.param("R", COMBAT_R, id="R-combat_r", marks=requires_rscript),
])
@pytest.mark.parametrize("missing_rate", [0.0, 0.05], ids=["complete", "missing"])
def test_combat_output_not_all_nan(language, parameters, missing_rate, tmp_path):
    ds = make_dataset(n_precursors=80, n_batches=3, per_batch=10,
                      missing_rate=missing_rate, batch_shift=1.5)
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")

    run = run_module(language, "correction", inputs, parameters, str(tmp_path))
    assert run.returncode == 0, run.log + run.stdout
    assert "###ERROR###" not in run.log, run.log

    data = run.read()
    assert not data.isna().all().all(), "ComBat returned an all-NaN matrix"
    assert list(data.index) == list(ds.data.index)
    assert list(data.columns) == list(ds.data.columns)
    assert data.isna().equals(ds.data.isna())
    assert np.isfinite(data.to_numpy()[ds.data.notna().to_numpy()]).all()
    assert run.first_header_field() == "Precursor.Id"
    assert run.first_header_field("_mask_description") == "filter"


def test_combat_constant_precursor_reports_error_instead_of_nan_output(tmp_path):
    # one precursor with the same value in all samples makes pycombat return NaN
    # for the whole matrix: the step must stop with ###ERROR###, not hand on NaN
    ds = make_dataset(n_precursors=80, n_batches=3, per_batch=10, missing_rate=0.0, batch_shift=1.5)
    ds.data.iloc[0, :] = 12.0
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")

    run = run_module("python", "correction", inputs, COMBAT, str(tmp_path))
    assert "###ERROR###" in run.log, run.log
    assert run.returncode != 0
    if os.path.exists(run.output()):
        assert not run.read().isna().all().all(), "all-NaN data_XX.tsv was written"


# --------------------------------------------------------------------------- #
# parameters of the other methods (as written by Initialize.py)               #
# --------------------------------------------------------------------------- #
HARMONY = {
    "correct_method": "harmony", "harmony_n_clusters": None, "harmony_max_iter_harmony": 200,
    "harmony_tol_harmony": 1e-4, "harmony_tol_clustering": 1e-5, "harmony_ridge_lambda": 1,
    "harmony_sigma": 0.1, "harmony_n_jobs": 1, "harmony_verbose": 0, "harmony_theta": 2,
    "harmony_tau": 0, "batch_cols_meta": ["MS.Batch"], "check_feature_presence_batch": 0,
}
ADJUST = {
    "correct_method": "adjust_confounders", "adjust_model": "ols", "adjust_alpha": 0.05,
    "adjust_cols": ["Age"], "adjust_cols_dtypes": ["continuous"],
    "adjust_fitsamples_meta_column": None, "adjust_fitsamples_meta_level": None,
    "adjust_alphas_models": [-3, 3, 7], "adjust_covariates_onebyone": 1,
    "check_feature_presence_batch": 0,
}
ADJUST_BATCHWISE = {
    **ADJUST, "correct_method": "adjust_confounders_batchwise", "batch_cols_meta": ["MS.Batch"],
    "adjust_covariates_over_same_ids_per_batch": 0,
}
LIMMA = {
    "correct_method": "limma", "covariates": None, "Class": None,
    "batch_cols_meta": ["MS.Batch"], "check_feature_presence_batch": 0,
}


def check_outputs(run, ds, samples=None):
    """Exit 0, no error, index names, same precursors/samples, missing values kept, mask unchanged."""
    assert run.returncode == 0, run.log + run.stdout
    assert "###ERROR###" not in run.log, run.log
    samples = list(ds.data.columns) if samples is None else samples

    data = run.read()
    assert run.first_header_field() == "Precursor.Id"
    assert run.first_header_field("_mask") == "Precursor.Id"
    assert run.first_header_field("_mask_description") == "filter"
    assert list(data.index) == list(ds.data.index)
    assert sorted(data.columns) == sorted(samples)
    data = data[samples]
    assert not data.isna().all().all()
    assert data.isna().equals(ds.data[samples].isna())
    assert np.isfinite(data.to_numpy()[ds.data[samples].notna().to_numpy()]).all()
    # correction does not change the mask (R writes 1/0, Python 1.0/0.0: compare values only)
    pd.testing.assert_frame_equal(run.read("_mask"), ds.mask, check_names=False, check_dtype=False)
    pd.testing.assert_frame_equal(run.read("_mask_description"), ds.mask_description,
                                  check_names=False, check_dtype=False)
    return data


def check_removed_samples_in_mask(run, ds, removed):
    """Removed samples stay in the mask; their measured cells (1) are marked as 'Correction Missingness'."""
    mask = run.read("_mask")
    description = run.read("_mask_description")
    code = float(description.loc["Correction Missingness"].iloc[0])
    assert list(mask.columns) == list(ds.mask.columns)
    kept = [s for s in ds.mask.columns if s not in removed]
    pd.testing.assert_frame_equal(mask[kept], ds.mask[kept], check_names=False, check_dtype=False)
    measured = ds.mask[removed] == 1
    assert (mask[removed][measured] == code).sum().sum() == measured.sum().sum()
    assert (mask[removed][~measured] == ds.mask[removed][~measured]).sum().sum() == (~measured).sum().sum()
    assert f"{len(removed)} sample(s) removed during correction" in run.log


def spread(data_precursors_x_samples, ds):
    batch = ds.metadata.set_index("Sample.Name").loc[data_precursors_x_samples.columns, "MS.Batch"]
    return batch_spread(data_precursors_x_samples.T, batch)


# --------------------------------------------------------------------------- #
# batch correction: harmony, combat, limma, combat_r                          #
# --------------------------------------------------------------------------- #
BATCH_METHODS = [
    pytest.param("python", COMBAT, 0.05, id="py-combat"),
    pytest.param("python", HARMONY, 0.0, id="py-harmony"),
    pytest.param("R", LIMMA, 0.05, id="R-limma", marks=requires_rscript),
    pytest.param("R", COMBAT_R, 0.05, id="R-combat_r", marks=requires_rscript),
]


@pytest.mark.parametrize("language, parameters, missing_rate", BATCH_METHODS)
def test_batch_correction_output_contract(language, parameters, missing_rate, tmp_path):
    ds = correction_dataset(per_batch=8, missing_rate=missing_rate)
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module(language, "correction", inputs, parameters, str(tmp_path))
    data = check_outputs(run, ds)
    assert list(run.read().columns) == list(ds.data.columns)
    assert spread(data, ds) < 0.4 * spread(ds.data, ds)


def test_harmony_default_n_clusters_is_logged(tmp_path):
    ds = correction_dataset(per_batch=8)  # 24 samples -> max(2, 24 // 30) = 2
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module("python", "correction", inputs, HARMONY, str(tmp_path))
    check_outputs(run, ds)
    assert "harmony_n_clusters not set, using default of 2 clusters" in run.log


def test_harmony_fewer_than_20_samples_fails_with_error(tmp_path):
    ds = correction_dataset(n_batches=2, per_batch=9)
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module("python", "correction", inputs, HARMONY, str(tmp_path), timeout=120)
    assert run.returncode == 1
    assert "###ERROR###: Harmony requires at least 20 samples, but only 18 samples are given." in run.log
    assert not os.path.exists(run.output())


def test_combat_fit_on_metadata_level(tmp_path):
    ds = correction_dataset(per_batch=10, missing_rate=0.05)
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    parameters = dict(COMBAT, combat_fitsamples_meta_column="Group", combat_fitsamples_meta_level="A")
    run = run_module("python", "correction", inputs, parameters, str(tmp_path))
    data = check_outputs(run, ds)
    assert "COMBAT will be fitted on 15 samples" in run.log
    assert "Uneven numbers of batch levels" not in run.log
    assert spread(data, ds) < 0.4 * spread(ds.data, ds)


def test_combat_fit_level_missing_in_a_batch_drops_that_batch(tmp_path):
    ds = correction_dataset(per_batch=10)
    # no group-A sample in batch 3: batch 3 cannot be fitted and is discarded
    ds.metadata.loc[ds.metadata["MS.Batch"] == 3, "Group"] = "B"
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    parameters = dict(COMBAT, combat_fitsamples_meta_column="Group", combat_fitsamples_meta_level="A")
    run = run_module("python", "correction", inputs, parameters, str(tmp_path))
    assert run.returncode == 0, run.log + run.stdout
    assert "###WARNING###: Uneven numbers of batch levels in whole dataset (n=3)" in run.log
    kept = list(ds.data.columns[ds.batch != 3])
    assert list(run.read().columns) == kept
    check_removed_samples_in_mask(run, ds, list(ds.data.columns[ds.batch == 3]))


def test_combat_fit_samples_with_single_sample_batch_fails(tmp_path):
    ds = correction_dataset(per_batch=10)
    ds.metadata["Fit"] = "no"
    first_of_batch = ds.metadata.groupby("MS.Batch").head(3).index
    ds.metadata.loc[first_of_batch, "Fit"] = "yes"
    ds.metadata.loc[ds.metadata.index[1:3], "Fit"] = "no"  # batch 1: one fit sample
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    parameters = dict(COMBAT, combat_fitsamples_meta_column="Fit", combat_fitsamples_meta_level="yes")
    run = run_module("python", "correction", inputs, parameters, str(tmp_path))
    assert run.returncode == 1
    assert "###ERROR###: ComBat requires at least 2 samples per batch" in run.log


def test_combat_several_batch_columns_fails(tmp_path):
    ds = correction_dataset(per_batch=10)
    ds.metadata["Plate"] = ds.metadata["MS.Batch"]
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module("python", "correction", inputs,
                     dict(COMBAT, batch_cols_meta=["MS.Batch", "Plate"]), str(tmp_path))
    assert run.returncode == 1
    assert "###ERROR###: ComBat is only implemented for one batch column." in run.log


# --------------------------------------------------------------------------- #
# batch column checks                                                         #
# --------------------------------------------------------------------------- #
PY_BATCH_METHODS = [pytest.param(COMBAT, id="combat"), pytest.param(HARMONY, id="harmony"),
                    pytest.param(ADJUST_BATCHWISE, id="adjust_confounders_batchwise")]


@pytest.mark.parametrize("parameters", PY_BATCH_METHODS)
def test_missing_batch_column_fails(parameters, tmp_path):
    ds = correction_dataset(per_batch=8)
    add_covariate(ds)
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module("python", "correction", inputs, dict(parameters, batch_cols_meta=["Plate"]),
                     str(tmp_path))
    assert run.returncode == 1
    assert "###ERROR###: Batch column 'Plate' not found in metadata." in run.log
    assert not os.path.exists(run.output())


@pytest.mark.parametrize("parameters", [pytest.param(COMBAT, id="combat"),
                                        pytest.param(HARMONY, id="harmony")])
def test_single_batch_level_fails(parameters, tmp_path):
    ds = correction_dataset(per_batch=8)
    ds.metadata["MS.Batch"] = 1
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module("python", "correction", inputs, parameters, str(tmp_path))
    assert run.returncode == 1
    assert "###ERROR###: Batch column 'MS.Batch' has only one level (1)." in run.log
    assert not os.path.exists(run.output())


def test_single_batch_level_is_valid_for_batchwise_adjustment(tmp_path):
    ds = correction_dataset(n_batches=1, per_batch=24)
    add_covariate(ds)
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module("python", "correction", inputs, ADJUST_BATCHWISE, str(tmp_path))
    data = check_outputs(run, ds)
    age = ds.metadata.set_index("Sample.Name").loc[data.columns, "Age"]
    assert mean_abs_corr(data.T, age) < 0.15


def test_samples_without_batch_value_are_dropped_with_warning(tmp_path):
    ds = correction_dataset(per_batch=10)
    dropped = ["S1_02", "S3_05"]
    ds.metadata.loc[ds.metadata["Sample.Name"].isin(dropped), "MS.Batch"] = np.nan
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module("python", "correction", inputs, COMBAT, str(tmp_path))
    assert run.returncode == 0, run.log + run.stdout
    assert "###ERROR###" not in run.log
    assert "###WARNING###: 2 sample(s) without value in batch column 'MS.Batch' will be dropped:" in run.log
    assert "S1_02, S3_05" in run.log
    data = run.read()
    kept = [s for s in ds.data.columns if s not in dropped]
    assert list(data.columns) == kept
    assert not data.isna().any().any()
    check_removed_samples_in_mask(run, ds, dropped)


def test_samples_not_in_metadata_are_removed_and_marked_in_mask(tmp_path):
    ds = correction_dataset(per_batch=10)
    removed = ["S2_03"]
    ds.metadata = ds.metadata[~ds.metadata["Sample.Name"].isin(removed)]
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module("python", "correction", inputs, COMBAT, str(tmp_path))
    assert run.returncode == 0, run.log + run.stdout
    assert "###ERROR###" not in run.log
    assert list(run.read().columns) == [s for s in ds.data.columns if s not in removed]
    check_removed_samples_in_mask(run, ds, removed)
    assert "S2_03" in run.log


# --------------------------------------------------------------------------- #
# check_feature_presence_batch                                                #
# --------------------------------------------------------------------------- #
def presence_dataset():
    ds = correction_dataset(per_batch=10)
    batch2 = ds.data.columns[ds.batch == 2]
    batch3 = ds.data.columns[ds.batch == 3]
    ds.data.loc["PEPTIDE003K2", batch2[:6]] = np.nan   # 40% present in batch 2
    ds.data.loc["PEPTIDE007K2", batch3[:8]] = np.nan   # 20% present in batch 3
    ds.data.loc["PEPTIDE007K2", batch2[:6]] = np.nan   # and 40% in batch 2
    ds.data.loc["PEPTIDE010K2", batch3[:2]] = np.nan   # 80% present: above threshold
    ds.mask = ds.data.notna().astype(float)
    return ds


@pytest.mark.parametrize("parameters", [pytest.param(COMBAT, id="combat"),
                                        pytest.param(HARMONY, id="harmony")])
def test_presence_below_threshold_fails_and_documents_precursors(parameters, tmp_path):
    ds = presence_dataset()
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module("python", "correction", inputs,
                     dict(parameters, check_feature_presence_batch=1, presence_batch_threshold=0.67),
                     str(tmp_path))
    assert run.returncode == 1
    assert "Precursor presence in some batches below threshold" in run.stdout
    assert "###ERROR###: Not every precursor has a presence of >= 67% in every level of batch column 'MS.Batch'." in run.log
    assert "MS.Batch 1: 0" in run.log
    assert "MS.Batch 2: 2" in run.log
    assert "MS.Batch 3: 1" in run.log
    assert not os.path.exists(run.output())

    # id_mapping is written to the output folder with the precursors to exclude
    id_mapping = pd.read_csv(os.path.join(run.out_dir, "id_mapping.tsv"), sep="\t")
    assert list(id_mapping["Precursor.Id"]) == list(ds.id_mapping["Precursor.Id"])
    id_mapping = id_mapping.set_index("Precursor.Id")
    excluded = ["PEPTIDE003K2", "PEPTIDE007K2"]
    assert list(id_mapping.index[~id_mapping["include_correction"]]) == excluded
    assert id_mapping.loc["PEPTIDE003K2", "include_correction_batch"] == "MS.Batch_2"
    assert id_mapping.loc["PEPTIDE007K2", "include_correction_batch"] == "MS.Batch_2, MS.Batch_3"
    assert id_mapping.drop(index=excluded)["include_correction_batch"].isna().all()
    # the input id_mapping is not changed
    assert "include_correction" not in pd.read_csv(inputs["id_mapping"], sep="\t").columns


def test_presence_above_threshold_runs(tmp_path):
    ds = presence_dataset()
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module("python", "correction", inputs,
                     dict(COMBAT, check_feature_presence_batch=1, presence_batch_threshold=0.2),
                     str(tmp_path))
    check_outputs(run, ds)
    assert "All precursors have a presence of >= 20% in all batches." in run.log
    assert not os.path.exists(os.path.join(run.out_dir, "id_mapping.tsv"))


@requires_rscript
def test_R_presence_below_threshold_fails(tmp_path):
    ds = presence_dataset()
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module("R", "correction", inputs,
                     dict(LIMMA, check_feature_presence_batch=1, presence_batch_threshold=0.67),
                     str(tmp_path))
    assert run.returncode != 0
    assert "MS.Batch = 2 : 2 precursor(s) below 67% presence" in run.stdout
    assert "2 precursor(s) affected in total" in run.stdout
    assert not os.path.exists(run.output())


# --------------------------------------------------------------------------- #
# adjust_confounders / adjust_confounders_batchwise                           #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("parameters", [
    pytest.param(ADJUST, id="adjust-ols"),
    pytest.param(dict(ADJUST, adjust_model="loess"), id="adjust-loess"),
    pytest.param(dict(ADJUST, adjust_model="ridge", adjust_covariates_onebyone=0), id="adjust-ridge-all"),
    pytest.param(ADJUST_BATCHWISE, id="batchwise-ols"),
    pytest.param(dict(ADJUST_BATCHWISE, adjust_model="loess"), id="batchwise-loess"),
    pytest.param(dict(ADJUST_BATCHWISE, adjust_covariates_over_same_ids_per_batch=1), id="batchwise-same-ids"),
])
def test_adjust_confounders_output_contract(parameters, tmp_path):
    ds = correction_dataset(per_batch=12, missing_rate=0.05, batch_shift=0.0)
    add_covariate(ds)
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module("python", "correction", inputs, parameters, str(tmp_path))
    data = check_outputs(run, ds)
    age = ds.metadata.set_index("Sample.Name")["Age"]
    assert mean_abs_corr(ds.data.T, age) > 0.5
    assert mean_abs_corr(data.T, age.loc[data.columns]) < 0.2
    associations = pd.read_csv(os.path.join(run.out_dir, "covariate_associations.tsv"),
                               sep="\t", index_col=0)
    assert sorted(associations.index) == sorted(ds.data.index)


@pytest.mark.parametrize("onebyone", [1, 0])
def test_batchwise_keeps_sample_order(onebyone, tmp_path):
    ds = correction_dataset(per_batch=12, batch_shift=0.0)
    add_covariate(ds)
    order = np.random.default_rng(3).permutation(ds.data.shape[1])
    ds.data, ds.mask = ds.data.iloc[:, order], ds.mask.iloc[:, order]
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module("python", "correction", inputs, dict(ADJUST_BATCHWISE, adjust_covariates_onebyone=onebyone),
                     str(tmp_path))
    check_outputs(run, ds)
    assert list(run.read().columns) == list(ds.data.columns)
    assert list(run.read("_mask").columns) == list(ds.data.columns)


def test_batchwise_all_at_once_over_same_ids(tmp_path):
    ds = correction_dataset(per_batch=12, batch_shift=0.0)
    add_covariate(ds)
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    parameters = dict(ADJUST_BATCHWISE, adjust_covariates_onebyone=0,
                      adjust_covariates_over_same_ids_per_batch=1)
    run = run_module("python", "correction", inputs, parameters, str(tmp_path))
    data = check_outputs(run, ds)
    age = ds.metadata.set_index("Sample.Name")["Age"]
    assert mean_abs_corr(data.T, age.loc[data.columns]) < 0.2
    associations = pd.read_csv(os.path.join(run.out_dir, "covariate_associations.tsv"), sep="\t", index_col=0)
    assert sorted(associations.index) == sorted(ds.data.index)
    assert "pval_Age" in associations.columns


@pytest.mark.parametrize("method", ["adjust_confounders", "adjust_confounders_batchwise"])
@pytest.mark.parametrize("covariate, dtype", [("Group", "nominal"), ("Dose", "continuous")])
def test_loess_with_unsuitable_covariate_fails(method, covariate, dtype, tmp_path):
    ds = correction_dataset(per_batch=12)
    ds.metadata["Dose"] = np.arange(len(ds.metadata)) % 3  # only 3 distinct values
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    base = ADJUST if method == "adjust_confounders" else ADJUST_BATCHWISE
    parameters = dict(base, adjust_model="loess", adjust_cols=[covariate], adjust_cols_dtypes=[dtype])
    run = run_module("python", "correction", inputs, parameters, str(tmp_path))
    assert run.returncode == 1
    assert f"###ERROR###: LOESS cannot be applied to covariate '{covariate}'" in run.log
    assert not os.path.exists(run.output())


def test_loess_all_at_once_is_switched_to_one_by_one(tmp_path):
    ds = correction_dataset(per_batch=12, batch_shift=0.0)
    add_covariate(ds)
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    parameters = dict(ADJUST, adjust_model="loess", adjust_covariates_onebyone=0)
    run = run_module("python", "correction", inputs, parameters, str(tmp_path))
    check_outputs(run, ds)
    assert "###WARNING###: 'adjust_covariates_onebyone' set to 1 for 'adjust_model' LOESS." in run.log


@pytest.mark.parametrize("change, message", [
    ({"adjust_cols_dtypes": ["continuous", "nominal"]},
     "###ERROR###: Number of columns in 'adjust_cols' and number of datatypes in 'adjust_cols_dtypes' are different."),
    ({"adjust_cols_dtypes": ["numeric"]},
     "###ERROR###: The following datatypes in 'adjust_cols_dtypes' are not valid: ['numeric']."),
    ({"adjust_cols": ["Group"]}, "###ERROR###: Column 'Group' could not be cast to continuous."),
    ({"adjust_model": "logistic"}, "###ERROR###: Model 'logistic' not implemented, no correction applied."),
    ({"adjust_cols": ["Weight"]}, "###ERROR###: Column 'Weight' contains 1 missing value(s)."),
])
def test_adjust_confounders_invalid_setup_fails(change, message, tmp_path):
    ds = correction_dataset(per_batch=12)
    add_covariate(ds)
    ds.metadata["Weight"] = np.arange(len(ds.metadata), dtype=float)
    ds.metadata.loc[3, "Weight"] = np.nan
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module("python", "correction", inputs, dict(ADJUST, **change), str(tmp_path))
    assert run.returncode == 1
    assert message in run.log
    assert not os.path.exists(run.output())


def test_batchwise_fit_level_not_found_fails(tmp_path):
    ds = correction_dataset(per_batch=12)
    add_covariate(ds)
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    parameters = dict(ADJUST_BATCHWISE, adjust_fitsamples_meta_column="Sample.Type",
                      adjust_fitsamples_meta_level="Pool")
    run = run_module("python", "correction", inputs, parameters, str(tmp_path))
    assert run.returncode == 1
    assert "###ERROR###: Value 'Pool' as defined by 'adjust_fitsamples_meta_level' not found" in run.log


def _age_with_nan(ds):
    ds.metadata.loc[ds.metadata.index[:2], "Age"] = np.nan


def _age_not_numeric(ds):
    ds.metadata["Age"] = ds.metadata["Age"].astype(str)
    ds.metadata.loc[ds.metadata.index[0], "Age"] = "unknown"


@pytest.mark.parametrize("method", ["adjust_confounders", "adjust_confounders_batchwise"])
@pytest.mark.parametrize("params, prepare, message", [
    pytest.param({"adjust_cols": None}, None,
                 "###ERROR###: No correction variable defined in 'adjust_cols'.", id="no-adjust-cols"),
    pytest.param({"adjust_cols_dtypes": ["continuous", "nominal"]}, None,
                 "###ERROR###: Number of columns in 'adjust_cols' and number of datatypes in 'adjust_cols_dtypes' are different.",
                 id="length-mismatch"),
    pytest.param({"adjust_cols_dtypes": ["numeric"]}, None,
                 "###ERROR###: The following datatypes in 'adjust_cols_dtypes' are not valid: ['numeric'].",
                 id="invalid-dtype"),
    pytest.param({"adjust_cols": ["Agee"]}, None,
                 "###ERROR###: Column(s) in 'adjust_cols' not found in metadata: Agee.", id="unknown-column"),
    pytest.param({}, _age_not_numeric, "###ERROR###: Column 'Age' could not be cast to continuous.", id="cast"),
    pytest.param({"adjust_model": "olss"}, None, "###ERROR###: Model 'olss' not implemented", id="unknown-model"),
    pytest.param({"adjust_model": "OLS"}, None, "###ERROR###: Model 'OLS' not implemented", id="model-case"),
])
def test_adjust_parameter_checks(method, params, prepare, message, tmp_path):
    # both adjust methods check covariates, datatypes and model before correcting
    ds = correction_dataset(per_batch=12)
    add_covariate(ds)
    if prepare:
        prepare(ds)
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    base = ADJUST if method == "adjust_confounders" else ADJUST_BATCHWISE
    run = run_module("python", "correction", inputs, dict(base, **params), str(tmp_path))
    assert run.returncode == 1
    assert message in run.log, run.log
    assert "ran into an error" not in run.log
    assert not os.path.exists(run.output())


def test_adjust_confounders_covariate_with_missing_values_fails(tmp_path):
    ds = correction_dataset(per_batch=12)
    add_covariate(ds)
    _age_with_nan(ds)
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module("python", "correction", inputs, ADJUST, str(tmp_path))
    assert run.returncode == 1
    assert "###ERROR###: Column 'Age' contains 2 missing value(s)." in run.log
    assert "ran into an error" not in run.log
    assert not os.path.exists(run.output())


@pytest.mark.parametrize("onebyone", [1, 0])
@pytest.mark.parametrize("dtype", ["continuous", "ordinal", "nominal"])
def test_batchwise_covariate_with_missing_values_is_dropped_with_warning(onebyone, dtype, tmp_path):
    # 'Weight' has missing values: not used, result identical to a run with 'Age' only
    ds = correction_dataset(per_batch=12, batch_shift=0.0)
    add_covariate(ds)
    ds.metadata["Weight"] = np.arange(len(ds.metadata)) % 4
    ds.metadata["Weight"] = ds.metadata["Weight"].astype(float)
    ds.metadata.loc[ds.metadata.index[:3], "Weight"] = np.nan
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    os.makedirs(tmp_path / "both")
    os.makedirs(tmp_path / "age")
    parameters = dict(ADJUST_BATCHWISE, adjust_covariates_onebyone=onebyone,
                      adjust_cols=["Age", "Weight"], adjust_cols_dtypes=["continuous", dtype])
    run = run_module("python", "correction", inputs, parameters, str(tmp_path / "both"))
    data = check_outputs(run, ds)
    assert "###WARNING###: Column 'Weight' contains 3 missing value(s), 'Weight' is not used for the correction." in run.log
    reference = run_module("python", "correction", inputs, dict(ADJUST_BATCHWISE, adjust_covariates_onebyone=onebyone),
                           str(tmp_path / "age"))
    pd.testing.assert_frame_equal(data, check_outputs(reference, ds))


def test_batchwise_all_covariates_with_missing_values_passes_data_on_with_warning(tmp_path):
    ds = correction_dataset(per_batch=12)
    add_covariate(ds)
    _age_with_nan(ds)
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module("python", "correction", inputs, ADJUST_BATCHWISE, str(tmp_path))
    data = check_outputs(run, ds)
    assert "###WARNING###: Column 'Age' contains 2 missing value(s), 'Age' is not used for the correction." in run.log
    assert "###WARNING###: No covariate without missing values left, no correction applied." in run.log
    np.testing.assert_allclose(data.to_numpy(), ds.data[data.columns].to_numpy())


@pytest.mark.parametrize("onebyone", [1, 0])
def test_batchwise_batch_without_fit_samples_is_skipped_with_warning(onebyone, tmp_path):
    # batch 3 has no fit samples: its samples are passed on uncorrected, the other batches are corrected
    ds = correction_dataset(per_batch=12, batch_shift=0.0)
    add_covariate(ds)
    ds.metadata["Fit"] = np.where(ds.metadata["MS.Batch"] == 3, "no", "yes")
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    parameters = dict(ADJUST_BATCHWISE, adjust_covariates_onebyone=onebyone,
                      adjust_fitsamples_meta_column="Fit", adjust_fitsamples_meta_level="yes")
    run = run_module("python", "correction", inputs, parameters, str(tmp_path))
    data = check_outputs(run, ds)
    assert "###WARNING###: No samples for model fitting in batch(es) of 'MS.Batch': 3." in run.log
    batch3 = list(ds.data.columns[ds.batch == 3])
    np.testing.assert_allclose(data[batch3].to_numpy(), ds.data[batch3].to_numpy())
    age = ds.metadata.set_index("Sample.Name")["Age"]
    corrected = list(ds.data.columns[ds.batch != 3])
    assert mean_abs_corr(data[corrected].T, age.loc[corrected]) < 0.2


# --------------------------------------------------------------------------- #
# unknown method                                                              #
# --------------------------------------------------------------------------- #
def test_python_unknown_method_passes_data_on_with_warning(tmp_path):
    ds = correction_dataset(per_batch=8, missing_rate=0.05)
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module("python", "correction", inputs, {"correct_method": "foo"}, str(tmp_path))
    data = check_outputs(run, ds)
    assert "###WARNING###: Unknown correction method 'foo', no correction applied." in run.log
    np.testing.assert_allclose(data.to_numpy(), ds.data.to_numpy())


@requires_rscript
def test_R_unknown_method_passes_data_on_with_warning(tmp_path):
    ds = correction_dataset(per_batch=8)
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module("R", "correction", inputs,
                     {"correct_method": "foo", "batch_cols_meta": ["MS.Batch"]}, str(tmp_path))
    data = check_outputs(run, ds)
    assert "###WARNING###: Unknown correction method 'foo', no correction applied. Allowed: limma, combat_r"\
        " (harmony, combat, adjust_confounders and adjust_confounders_batchwise run in Python)." in run.log
    np.testing.assert_allclose(data.to_numpy(), ds.data.to_numpy())


@requires_rscript
def test_R_failing_correction_is_logged_as_error(tmp_path):
    ds = correction_dataset(per_batch=8)
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module("R", "correction", inputs, dict(COMBAT_R, batch_cols_meta=["Plate"]), str(tmp_path))
    assert run.returncode != 0
    assert "###ERROR###" in run.log, run.log
    assert not os.path.exists(run.output())


@requires_rscript
@pytest.mark.parametrize("parameters", [pytest.param(LIMMA, id="limma"), pytest.param(COMBAT_R, id="combat_r")])
def test_R_samples_not_in_metadata_are_removed_and_marked_in_mask(parameters, tmp_path):
    ds = correction_dataset(per_batch=10)
    removed = ["S2_03"]
    ds.metadata = ds.metadata[~ds.metadata["Sample.Name"].isin(removed)]
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module("R", "correction", inputs, parameters, str(tmp_path))
    assert run.returncode == 0, run.log + run.stdout
    assert "###ERROR###" not in run.log
    assert list(run.read().columns) == [s for s in ds.data.columns if s not in removed]
    check_removed_samples_in_mask(run, ds, removed)
    assert "S2_03" in run.log


@requires_rscript
def test_R_limma_preserves_class_effect(tmp_path):
    ds = correction_dataset(per_batch=8)
    is_a = (ds.metadata["Group"] == "A").to_numpy()
    ds.data.loc[:, is_a] += 2.0
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module("R", "correction", inputs, dict(LIMMA, Class="Group"), str(tmp_path))
    data = check_outputs(run, ds)
    group_diff = (data.loc[:, is_a].mean(axis=1) - data.loc[:, ~is_a].mean(axis=1)).mean()
    assert group_diff == pytest.approx(2.0, abs=0.3)
    assert spread(data, ds) < 0.4 * spread(ds.data, ds)

"""
Unit tests for modules_python/module_correction.py (functions only, no main()).

Data orientation for all correction functions: samples x features
(the module transposes the wide precursors x samples data before correcting).

ComBat
------
Main concern: pycombat estimates its priors across all features, so a single
problematic feature can turn the whole output into NaN (any NaN reaching
pycombat, or a feature with the same value in all samples). These tests make
sure the corrected matrix is never all-NaN for valid input, and that an all-NaN
result is reported (None + ###ERROR###) instead of being passed on silently.

Harmony, adjust_confounders, adjust_confounders_batchwise
---------------------------------------------------------
Batch / covariate effects are reduced, samples, features and missing values are
kept, guards (Harmony >= 20 samples, LOESS covariates) give clear errors.
"""
import importlib.util

import numpy as np
import pandas as pd
import pytest
from scipy import stats

import module_correction as corr
from synthetic import make_dataset
from synthetic_correction import add_covariate, batch_spread as spread, correction_dataset, mean_abs_corr

requires_pycombat = pytest.mark.skipif(importlib.util.find_spec("pycombat") is None,
                                       reason="pycombat not installed")
requires_harmony = pytest.mark.skipif(importlib.util.find_spec("harmony") is None,
                                      reason="harmony-pytorch not installed")
requires_skmisc = pytest.mark.skipif(importlib.util.find_spec("skmisc") is None,
                                     reason="scikit-misc (LOESS) not installed")


# =========================================================================== #
# ComBat                                                                      #
# =========================================================================== #
def combat_input(missing_rate=0.0, **kwargs):
    ds = make_dataset(n_precursors=80, n_batches=3, per_batch=10,
                      missing_rate=missing_rate, batch_shift=1.5, **kwargs)
    metadata = ds.metadata.set_index("Sample.Name", drop=False)
    return ds.data.T, metadata


def batch_spread(samples_x_features, metadata):
    """Spread of the per-batch means, averaged over features."""
    means = samples_x_features.groupby(metadata["MS.Batch"]).mean()
    return (means.max() - means.min()).mean()


@requires_pycombat
def test_combat_complete_data_returns_finite_matrix():
    data, metadata = combat_input()
    result, log = corr.batchcorrect_combat(data, metadata, "MS.Batch")
    assert result is not None, log
    assert result.shape == data.shape
    assert list(result.index) == list(data.index)
    assert np.isfinite(result.to_numpy()).all()
    assert "###ERROR###" not in log


@requires_pycombat
def test_combat_reduces_batch_differences():
    data, metadata = combat_input()
    result, _ = corr.batchcorrect_combat(data, metadata, "MS.Batch")
    assert batch_spread(result, metadata) < 0.25 * batch_spread(data, metadata)


@requires_pycombat
def test_combat_scattered_missing_values_not_all_nan():
    data, metadata = combat_input(missing_rate=0.1)
    result, log = corr.batchcorrect_combat(data, metadata, "MS.Batch")
    assert result is not None, log
    assert not result.isna().all().all()
    # missing values are only filled temporarily: NaN exactly where the input had NaN
    assert result.isna().equals(data.isna())
    assert "###WARNING###: Missing values detected for ComBat" in log


@requires_pycombat
def test_combat_preserve_covariate_not_all_nan():
    data, metadata = combat_input(missing_rate=0.05)
    result, log = corr.batchcorrect_combat(data, metadata, "MS.Batch", cov_preserve_list=["Group"])
    assert result is not None, log
    assert not result.isna().all().all()


@requires_pycombat
def test_combat_precursor_missing_in_whole_batch_not_all_nan():
    # filled with the overall median in that batch; must not spoil the other precursors
    data, metadata = combat_input()
    batch1 = metadata.index[metadata["MS.Batch"] == 1]
    data.loc[batch1, data.columns[0]] = np.nan
    result, log = corr.batchcorrect_combat(data, metadata, "MS.Batch")
    assert result is not None, log
    assert result.isna().equals(data.isna())


@requires_pycombat
def test_combat_precursor_constant_within_one_batch_not_all_nan():
    data, metadata = combat_input()
    batch1 = metadata.index[metadata["MS.Batch"] == 1]
    data.loc[batch1, data.columns[0]] = 12.0
    result, log = corr.batchcorrect_combat(data, metadata, "MS.Batch")
    assert result is not None, log
    assert not result.isna().any().any()


# pycombat estimates its priors across all precursors: a single precursor without
# any variance turns the COMPLETE output into NaN. The module must report this as
# ###ERROR### and return None, never pass an all-NaN matrix on.
@requires_pycombat
@pytest.mark.parametrize("value", [12.0, np.nan], ids=["constant", "all-missing"])
def test_combat_all_nan_result_is_reported_not_returned(value):
    data, metadata = combat_input()
    data.iloc[:, 0] = value
    result, log = corr.batchcorrect_combat(data, metadata, "MS.Batch")
    assert result is None
    assert "###ERROR###: All values were transformed to NA by ComBat" in log


@requires_pycombat
def test_combat_requires_two_samples_per_batch():
    data, metadata = combat_input()
    metadata.loc[metadata.index[0], "MS.Batch"] = 99  # batch with a single sample
    with pytest.raises(ValueError, match="at least 2 samples per batch"):
        corr.batchcorrect_combat(data, metadata, "MS.Batch")


@requires_pycombat
def test_combat_fit_on_subset_checks_batches_of_fit_samples():
    data, metadata = combat_input()
    # fit samples: only one sample of batch 1
    fit = [metadata.index[0]] + list(metadata.index[metadata["MS.Batch"] != 1])
    with pytest.raises(ValueError, match="at least 2 samples per batch"):
        corr.batchcorrect_combat(data, metadata, "MS.Batch", fitsamples_idx_list=fit)


@requires_pycombat
def test_combat_fit_on_subset_reduces_batch_differences_of_all_samples():
    # fit on group A only, transform all samples: group B is corrected as well
    data, metadata = combat_input()
    fit = list(metadata.index[metadata["Group"] == "A"])
    result, log = corr.batchcorrect_combat(data, metadata, "MS.Batch", fitsamples_idx_list=fit)
    assert result is not None, log
    assert "Fit ComBat Class on defined samples" in log
    assert list(result.index) == list(data.index)
    not_fit = metadata.index[metadata["Group"] == "B"]
    assert batch_spread(result.loc[not_fit], metadata.loc[not_fit]) \
        < 0.3 * batch_spread(data.loc[not_fit], metadata.loc[not_fit])


@requires_pycombat
def test_combat_preserves_covariate_effect():
    # group effect of 2 in every batch: preserved with cov_preserve_list, not removed
    data, metadata = combat_input()
    is_a = (metadata["Group"] == "A").to_numpy()
    data[is_a] += 2.0
    result, log = corr.batchcorrect_combat(data, metadata, "MS.Batch", cov_preserve_list=["Group"])
    assert result is not None, log
    group_diff = (result[is_a].mean() - result[~is_a].mean()).mean()
    assert group_diff == pytest.approx(2.0, abs=0.3)


# =========================================================================== #
# Harmony                                                                     #
# =========================================================================== #
def harmony_input(per_batch=8, n_batches=3, missing_rate=0.0):
    ds = make_dataset(n_precursors=40, n_batches=n_batches, per_batch=per_batch,
                      missing_rate=missing_rate, batch_shift=1.5)
    return ds.data.T, ds.metadata.set_index("Sample.Name", drop=False)


@pytest.mark.parametrize("n_samples", [2, 12, 19])
def test_harmony_fewer_than_20_samples_raises(n_samples):
    data, metadata = harmony_input(per_batch=10, n_batches=2)
    data, metadata = data.iloc[:n_samples], metadata.iloc[:n_samples]
    with pytest.raises(ValueError, match="at least 20 samples"):
        corr.batchcorrect_harmony(data, metadata, ["MS.Batch"], seed=1)
    assert corr.HARMONY_MIN_SAMPLES == 20


@pytest.mark.parametrize("n_samples, expected", [
    (20, 2), (59, 2), (90, 3), (150, 5), (3000, 100), (6000, 100)])
def test_harmony_default_n_clusters(monkeypatch, n_samples, expected):
    # harmonize is replaced: only the arguments passed to it are checked
    harmony = pytest.importorskip("harmony")
    seen = {}

    def fake_harmonize(X, batch_mat, batch_key, **kwargs):
        seen.update(kwargs)
        return X

    monkeypatch.setattr(harmony, "harmonize", fake_harmonize)
    data = pd.DataFrame(np.zeros((n_samples, 3)))
    result, log = corr.batchcorrect_harmony(data, pd.DataFrame(index=data.index), ["b"], seed=3,
                                            n_clusters=None)
    assert seen["n_clusters"] == expected
    assert seen["random_state"] == 3
    assert f"harmony_n_clusters not set, using default of {expected} clusters" in log
    assert result.shape == data.shape


def test_harmony_explicit_n_clusters_is_kept(monkeypatch):
    harmony = pytest.importorskip("harmony")
    seen = {}
    monkeypatch.setattr(harmony, "harmonize",
                        lambda X, batch_mat, batch_key, **kw: seen.update(kw) or X)
    data = pd.DataFrame(np.zeros((30, 3)))
    _, log = corr.batchcorrect_harmony(data, pd.DataFrame(index=data.index), ["b"], seed=1,
                                       n_clusters=7, theta=1.5)
    assert seen["n_clusters"] == 7
    assert seen["theta"] == 1.5
    assert "harmony_n_clusters not set" not in log


@requires_harmony
def test_harmony_reduces_batch_differences_and_keeps_layout():
    data, metadata = harmony_input(per_batch=8)
    result, log = corr.batchcorrect_harmony(data, metadata, ["MS.Batch"], seed=1, n_jobs=1, verbose=False)
    assert list(result.index) == list(data.index)
    assert list(result.columns) == list(data.columns)
    assert np.isfinite(result.to_numpy()).all()
    assert spread(result, metadata["MS.Batch"]) < 0.4 * spread(data, metadata["MS.Batch"])
    assert "Finished HARMONY batch correction" in log


@requires_harmony
def test_harmony_is_reproducible_with_seed():
    data, metadata = harmony_input(per_batch=8)
    a, _ = corr.batchcorrect_harmony(data, metadata, ["MS.Batch"], seed=5, n_jobs=1, verbose=False)
    b, _ = corr.batchcorrect_harmony(data, metadata, ["MS.Batch"], seed=5, n_jobs=1, verbose=False)
    pd.testing.assert_frame_equal(a, b)


# =========================================================================== #
# helpers: get_min_samples, check_loess_covariates, warn_not_corrected        #
# =========================================================================== #
@pytest.mark.parametrize("m", [1, 2, 5])
def test_get_min_samples_is_ten_per_covariate(m):
    assert corr.get_min_samples(m) == 10 * m


def loess_metadata():
    return pd.DataFrame({
        "Age": np.linspace(20, 80, 12),          # continuous, 12 distinct values
        "Dose": [1, 2, 3, 1, 2, 3, 1, 2, 3, 1, 2, 3],  # 3 distinct values
        "Sex": list("MF" * 6),
    })


def test_check_loess_covariates_accepts_continuous_covariate():
    assert corr.check_loess_covariates(["Age"], ["continuous"], loess_metadata()) == ""


@pytest.mark.parametrize("col, dtype", [
    ("Sex", "nominal"), ("Dose", "ordinal"),
    ("Dose", "continuous"),  # continuous, but only 3 distinct values
    ("Age", "nominal"),      # enough values, but not continuous
])
def test_check_loess_covariates_rejects_unsuitable_covariates(col, dtype):
    log = corr.check_loess_covariates([col], [dtype], loess_metadata())
    assert log.startswith(f"###ERROR###: LOESS cannot be applied to covariate '{col}' ({dtype}")
    assert "'ols'" in log


def test_check_loess_covariates_reports_every_failing_covariate():
    log = corr.check_loess_covariates(["Age", "Sex", "Dose"], ["continuous", "nominal", "ordinal"],
                                      loess_metadata())
    assert log.count("###ERROR###") == 2
    assert "'Sex'" in log and "'Dose'" in log and "'Age'" not in log


def test_check_loess_covariates_min_unique():
    md = loess_metadata()
    assert corr.check_loess_covariates(["Dose"], ["continuous"], md, min_unique=3) == ""


def test_warn_not_corrected():
    all_adjusted = pd.DataFrame({"comment_Age": ["adjusted"] * 4})
    assert corr.warn_not_corrected(all_adjusted) == ""
    assert corr.warn_not_corrected(pd.DataFrame({"pval_Age": [0.1]})) == ""

    mixed = pd.DataFrame({
        "comment_Age_batch1": ["adjusted", "no association", "adjusted", "adjusted"],
        "comment_Age_batch2": ["adjusted", "no association", "not adjusted: LOESS fit failed",
                               "adjusted (1 sample(s) outside covariate range of fit samples not corrected)"],
    })
    log = corr.warn_not_corrected(mixed)
    # mean over the 2 fits: (1 + 2) / 2 = 1.5 of 4 precursors
    assert "###WARNING###: 1.5/4 (37.50%) precursors could not be corrected (mean over 2 fit(s)" in log
    assert "LOESS: for 1/4 precursors samples outside the covariate range" in log


# =========================================================================== #
# get_ids_for_correction                                                      #
# =========================================================================== #
def covariate_input(n_affected=10, n_precursors=30, per_batch=10, missing_rate=0.0, slope=0.04):
    ds = correction_dataset(n_precursors=n_precursors, per_batch=per_batch,
                            missing_rate=missing_rate, batch_shift=0.0)
    affected = add_covariate(ds, slope=slope, n_affected=n_affected)
    metadata = ds.metadata.set_index("Sample.Name", drop=False)
    return ds.data.T, metadata, affected


def test_get_ids_for_correction_continuous_matches_pearson():
    data, metadata, affected = covariate_input(missing_rate=0.1)
    corr_df, _ = corr.get_ids_for_correction(data, metadata, ["Age"], ["continuous"])
    assert list(corr_df.index) == sorted(data.columns)
    assert list(corr_df.columns) == ["pearsonr_Age", "pval_Age", "comment_Age"]
    for feature in data.columns[:5]:
        measured = data[feature].notna()
        r, p = stats.pearsonr(metadata.loc[measured, "Age"], data.loc[measured, feature])
        assert corr_df.loc[feature, "pearsonr_Age"] == pytest.approx(r)
        assert corr_df.loc[feature, "pval_Age"] == pytest.approx(p)
    # strong effect: every affected precursor is flagged
    assert (corr_df.loc[affected, "comment_Age"] == "adjusted").all()


def test_get_ids_for_correction_nominal_two_levels_uses_anova():
    data, metadata, _ = covariate_input()
    corr_df, _ = corr.get_ids_for_correction(data, metadata, ["Group"], ["nominal"])
    feature = data.columns[3]
    is_a = metadata["Group"] == "A"
    _, p = stats.f_oneway(data.loc[is_a, feature], data.loc[~is_a, feature])
    assert corr_df.loc[feature, "pval_Group"] == pytest.approx(p)
    assert "pointbiserialr_Group" in corr_df.columns


def test_get_ids_for_correction_too_few_samples():
    data, metadata, _ = covariate_input()
    fit = list(data.index[:9])  # 9 < 10 * 1 covariate
    corr_df, _ = corr.get_ids_for_correction(data, metadata, ["Age"], ["continuous"],
                                             fitsamples_idx_list=fit)
    assert corr_df["pval_Age"].isna().all()
    assert (corr_df["comment_Age"] == "too few samples (n=9 < 10)").all()


# =========================================================================== #
# adjust_confounders                                                          #
# =========================================================================== #
LINEAR_MODELS = ["ols", "ridge", "lasso", "elasticnet", "huber", "bayesian"]


def adjust(data, metadata, model, cols=("Age",), dtypes=("continuous",), **kwargs):
    return corr.adjust_confounders(data, metadata, model, list(cols), list(dtypes), random_state=1,
                                   alphas_models=np.logspace(-3, 3, 7), **kwargs)


@pytest.mark.parametrize("model", LINEAR_MODELS + [pytest.param("loess", marks=requires_skmisc)])
def test_adjust_confounders_removes_continuous_covariate_effect(model):
    data, metadata, affected = covariate_input(n_affected=30, missing_rate=0.05)
    result, log, corr_df = adjust(data, metadata, model)
    assert list(result.index) == list(data.index)
    assert list(result.columns) == list(data.columns)
    assert result.isna().equals(data.isna())
    assert mean_abs_corr(data, metadata["Age"]) > 0.6
    assert mean_abs_corr(result, metadata["Age"]) < 0.15
    # the abundance level of every precursor is kept (median of the measured values)
    np.testing.assert_allclose(result.median(), data.median(), atol=0.3)
    assert "Adjustment finished for covariate(s) Age" in log
    assert (corr_df["comment_Age"] == "adjusted").all()


def test_adjust_confounders_ols_removes_nominal_covariate_effect():
    data, metadata, _ = covariate_input(slope=0.0)
    is_a = (metadata["Group"] == "A").to_numpy()
    data[is_a] += 1.0
    result, _, corr_df = adjust(data, metadata, "ols", cols=["Group"], dtypes=["nominal"])
    assert (data[is_a].mean() - data[~is_a].mean()).mean() == pytest.approx(1.0, abs=0.2)
    np.testing.assert_allclose(result[is_a].mean() - result[~is_a].mean(), 0, atol=1e-8)
    assert (corr_df["comment_Group"].str.startswith("adjusted")).all()


def test_adjust_confounders_leaves_unassociated_features_unchanged():
    data, metadata, affected = covariate_input(n_affected=10)
    result, _, corr_df = adjust(data, metadata, "ols")
    unchanged = corr_df.index[corr_df["comment_Age"] == "no association"]
    assert len(unchanged) > 0
    pd.testing.assert_frame_equal(result[unchanged], data[unchanged])
    assert not np.allclose(result[affected], data[affected])


def test_adjust_confounders_too_few_fit_samples_not_adjusted():
    data, metadata, affected = covariate_input(n_affected=30)
    corr_df, _ = corr.get_ids_for_correction(data, metadata, ["Age"], ["continuous"])
    fit = list(data.index[:9])  # associations from all samples, but only 9 fit samples
    result, _, corr_df = adjust(data, metadata, "ols", fitsamples_idx_list=fit, corr_df=corr_df)
    pd.testing.assert_frame_equal(result, data)
    assert (corr_df["comment_Age"] == "not adjusted: too few fit samples (n=9 < 10)").all()
    assert "could not be corrected" in corr.warn_not_corrected(corr_df)


def test_adjust_confounders_ols_fit_on_subset_corrects_all_samples():
    data, metadata, _ = covariate_input(n_affected=30, per_batch=10)
    fit = list(metadata.index[metadata["Group"] == "A"])  # 15 samples
    result, _, _ = adjust(data, metadata, "ols", fitsamples_idx_list=fit)
    not_fit = metadata.index[metadata["Group"] == "B"]

    def mean_slope(df):
        return np.polyfit(metadata.loc[not_fit, "Age"], df.loc[not_fit], 1)[0].mean()

    assert mean_slope(data) == pytest.approx(0.04, abs=0.01)
    # fit on 15 samples only: the slope is estimated with some error
    assert abs(mean_slope(result)) < 0.012


@requires_skmisc
def test_adjust_confounders_loess_does_not_extrapolate():
    data, metadata, _ = covariate_input(n_affected=30, per_batch=10)
    age = metadata["Age"]
    fit = list(metadata.index[(age >= 30) & (age <= 70)])
    outside = metadata.index[(age < 30) | (age > 70)]
    assert len(fit) >= 10 and len(outside) > 0
    result, _, corr_df = adjust(data, metadata, "loess", fitsamples_idx_list=fit)
    # samples outside the covariate range of the fit samples stay unchanged
    pd.testing.assert_frame_equal(result.loc[outside], data.loc[outside])
    assert not np.allclose(result.loc[fit], data.loc[fit])
    assert corr_df["comment_Age"].str.contains(
        f"{len(outside)} sample\\(s\\) outside covariate range of fit samples not corrected").all()


@requires_skmisc
def test_adjust_confounders_loess_fit_failure_is_documented():
    # nominal covariate coded as 0/1 for LOESS: the local fit fails for every feature
    data, metadata, _ = covariate_input(slope=0.0)
    is_a = (metadata["Group"] == "A").to_numpy()
    data[is_a] += 1.0
    metadata["GroupCode"] = is_a.astype(float)
    result, _, corr_df = adjust(data, metadata, "loess", cols=["GroupCode"], dtypes=["continuous"])
    failed = corr_df.index[corr_df["comment_GroupCode"] == "not adjusted: LOESS fit failed"]
    pd.testing.assert_frame_equal(result[failed], data[failed])
    assert not result.isna().all().all()


# =========================================================================== #
# adjust_confounders_batchwise                                                #
# =========================================================================== #
def batchwise_input(per_batch=12, missing_rate=0.0, shuffle=False):
    ds = correction_dataset(n_precursors=20, per_batch=per_batch, missing_rate=missing_rate,
                            batch_shift=1.5)
    add_covariate(ds, slope=0.04)
    metadata = ds.metadata.set_index("Sample.Name", drop=False)
    data = ds.data.T
    if shuffle:
        order = np.random.default_rng(3).permutation(len(data))
        data, metadata = data.iloc[order], metadata.iloc[order]
    return data, metadata


def batchwise(data, metadata, model="ols", **kwargs):
    return corr.adjust_confounders_batchwise(
        data, metadata, model, ["MS.Batch"], 1, ["Age"], ["continuous"], **kwargs)


@pytest.mark.parametrize("one_by_one, same_ids", [(True, False), (True, True), (False, False)])
def test_batchwise_removes_covariate_effect_and_keeps_batches(one_by_one, same_ids):
    data, metadata = batchwise_input(missing_rate=0.05)
    result, log, corr_df = batchwise(data, metadata, correct_one_by_one=one_by_one,
                                     correct_over_same_ids_per_batch=same_ids)
    result = result.loc[data.index]
    assert sorted(result.index) == sorted(data.index)
    assert list(result.columns) == list(data.columns)
    assert result.isna().equals(data.isna())
    for _, idx in metadata.groupby("MS.Batch").groups.items():
        assert mean_abs_corr(data.loc[idx], metadata.loc[idx, "Age"]) > 0.4
        assert mean_abs_corr(result.loc[idx], metadata.loc[idx, "Age"]) < 0.15
    # batchwise covariate adjustment is not a batch correction: batch offsets stay
    assert spread(result, metadata["MS.Batch"]) == pytest.approx(
        spread(data, metadata["MS.Batch"]), rel=0.2)
    assert "Batchwise Adjustment finished!" in log
    assert any(c.endswith("_batch3") for c in corr_df.columns)


@requires_skmisc
def test_batchwise_loess_removes_covariate_effect():
    data, metadata = batchwise_input()
    result, _, _ = batchwise(data, metadata, model="loess", correct_one_by_one=True)
    for _, idx in metadata.groupby("MS.Batch").groups.items():
        assert mean_abs_corr(result.loc[idx], metadata.loc[idx, "Age"]) < 0.15


@pytest.mark.parametrize("one_by_one", [True, False])
def test_batchwise_unsorted_samples_are_matched_by_name(one_by_one):
    # samples not sorted by batch: the result keeps the input order (as the mask),
    # values must stay with their sample
    data, metadata = batchwise_input(shuffle=True)
    result, _, _ = batchwise(data, metadata, correct_one_by_one=one_by_one)
    sorted_data, sorted_metadata = batchwise_input(shuffle=False)
    expected, _, _ = batchwise(sorted_data, sorted_metadata, correct_one_by_one=one_by_one)
    assert list(result.index) == list(data.index)
    pd.testing.assert_frame_equal(result.loc[expected.index], expected)


def test_batchwise_too_few_samples_per_batch_not_corrected():
    # 8 samples per batch < 10 required for one covariate: nothing is corrected, warning
    data, metadata = batchwise_input(per_batch=8)
    result, log, corr_df = batchwise(data, metadata, correct_one_by_one=True)
    pd.testing.assert_frame_equal(result.loc[data.index], data)
    assert "###WARNING###: 20.0/20 (100.00%) precursors could not be corrected" in log


@pytest.mark.parametrize("one_by_one, same_ids", [(True, False), (True, True), (False, False), (False, True)])
def test_batchwise_batch_without_fit_samples_is_skipped_with_warning(one_by_one, same_ids):
    data, metadata = batchwise_input()
    fit = list(metadata.index[metadata["MS.Batch"] != 2])
    result, log, corr_df = batchwise(data, metadata, correct_one_by_one=one_by_one,
                                     correct_over_same_ids_per_batch=same_ids, fitsamples_idx_list=fit)
    assert "###WARNING###: No samples for model fitting in batch(es) of 'MS.Batch': 2." in log
    assert "###ERROR###" not in log
    assert isinstance(corr_df, pd.DataFrame)
    batch2 = metadata.index[metadata["MS.Batch"] == 2]
    pd.testing.assert_frame_equal(result.loc[batch2], data.loc[batch2])
    for b, idx in metadata.groupby("MS.Batch").groups.items():
        if b != 2:
            assert mean_abs_corr(result.loc[idx], metadata.loc[idx, "Age"]) < 0.15


def test_batchwise_all_covariates_at_once_over_same_ids():
    data, metadata = batchwise_input()
    result, _, corr_df = batchwise(data, metadata, correct_one_by_one=False,
                                   correct_over_same_ids_per_batch=True)
    for _, idx in metadata.groupby("MS.Batch").groups.items():
        assert mean_abs_corr(result.loc[idx], metadata.loc[idx, "Age"]) < 0.15
    # combined p-value = min over batches, R2 per batch, no unsuffixed per-batch leftovers
    batches = sorted(metadata["MS.Batch"].unique())
    per_batch = corr_df[["pval_Age_batch" + str(b) for b in batches]]
    pd.testing.assert_series_equal(corr_df["pval_Age"], per_batch.min(axis=1), check_names=False)
    assert all("R2_batch" + str(b) in corr_df.columns for b in batches)
    assert "R2" not in corr_df.columns and "pval" not in corr_df.columns
    assert corr_df.columns.is_unique

"""
Unit tests for modules_python/module_imputation.py (functions only, no main()).

Data orientation as in the module: precursors x samples, log2 values
(bpca_fill works on the transposed matrix: samples x precursors).
"""
import subprocess
import warnings

import numpy as np
import pandas as pd
import pytest

import module_helper as helper
import module_imputation as imp
from conftest import requires_rscript
from synthetic import make_dataset


@pytest.fixture
def ds():
    return make_dataset(n_precursors=40, n_batches=2, per_batch=6, missing_rate=0.1)


def assert_imputed(result, data, allow_missing=None):
    """Same layout, measured values unchanged, missing values filled (except allow_missing)."""
    assert list(result.index) == list(data.index)
    assert list(result.columns) == list(data.columns)
    measured = data.notna().to_numpy()
    np.testing.assert_allclose(result.to_numpy()[measured], data.to_numpy()[measured])
    still_missing = result.isna()
    if allow_missing is None:
        assert not still_missing.any().any()
    else:
        assert still_missing.equals(allow_missing)
    assert np.isfinite(result.to_numpy()[~still_missing.to_numpy()]).all()


def small_frame():
    """3 precursors x 4 samples with known row statistics."""
    return pd.DataFrame(
        {"s1": [10.0, 20.0, 1.0], "s2": [np.nan, 22.0, 2.0], "s3": [14.0, np.nan, 3.0], "s4": [12.0, 30.0, np.nan]},
        index=pd.Index(["a", "b", "c"], name="Precursor.Id"))


# --------------------------------------------------------------------------- #
# simple value imputation                                                     #
# --------------------------------------------------------------------------- #
def test_minval_without_noise_uses_precursor_minimum():
    df = small_frame()
    result = imp.minval_imputation(df.copy(), axis=1, add_noise=False)
    assert result.loc["a", "s2"] == 10.0
    assert result.loc["b", "s3"] == 20.0
    assert result.loc["c", "s4"] == 1.0
    assert_imputed(result, df)


def test_minval_axis0_uses_column_minimum():
    df = small_frame().T  # precursors as columns
    result = imp.minval_imputation(df.copy(), axis=0, add_noise=False)
    assert result.loc["s2", "a"] == 10.0
    assert result.loc["s4", "c"] == 1.0


def test_minval_noise_follows_shifted_gaussian_and_is_seeded():
    # draws ~ N(min_precursor + shift * sd_sample, (width * sd_sample)^2)
    rng = np.random.default_rng(5)
    df = pd.DataFrame(rng.normal(15, 1, (400, 6)))
    missing = rng.random(df.shape) < 0.3
    df = df.mask(missing)
    np.random.seed(1)
    first = imp.minval_imputation(df.copy(), add_noise=True, shift=0.15, width=0.3)
    np.random.seed(1)
    second = imp.minval_imputation(df.copy(), add_noise=True, shift=0.15, width=0.3)
    pd.testing.assert_frame_equal(first, second)
    assert_imputed(first, df)
    # residuals (value - expected mean) / (width * sd_sample) are standard normal
    mins = df.min(axis=1).to_numpy()[:, None]
    sd = df.std(ddof=1).to_numpy()[None, :]
    z = ((first.to_numpy() - (mins + 0.15 * sd)) / (0.3 * sd))[missing]
    assert abs(z.mean()) < 0.15
    assert 0.85 < z.std() < 1.15


def test_minval_without_missing_values_returns_input():
    df = small_frame().fillna(5.0)
    pd.testing.assert_frame_equal(imp.minval_imputation(df.copy()), df)


def test_minval_rejects_invalid_axis():
    with pytest.raises(ValueError, match="axis must be 0 or 1"):
        imp.minval_imputation(small_frame(), axis=2)


def test_meanval_and_medianval_without_noise_known_values():
    df = small_frame()
    mean = imp.meanval_imputation(df.copy(), axis=1, add_noise=False)
    median = imp.medianval_imputation(df.copy(), axis=1, add_noise=False)
    assert mean.loc["a", "s2"] == pytest.approx(12.0)
    assert mean.loc["b", "s3"] == pytest.approx(24.0)
    assert median.loc["b", "s3"] == pytest.approx(22.0)
    assert median.loc["c", "s4"] == pytest.approx(2.0)
    assert_imputed(mean, df)
    assert_imputed(median, df)


def test_meanval_and_medianval_axis0():
    df = small_frame().T
    assert imp.meanval_imputation(df.copy(), axis=0, add_noise=False).loc["s3", "b"] == pytest.approx(24.0)
    assert imp.medianval_imputation(df.copy(), axis=0, add_noise=False).loc["s3", "b"] == pytest.approx(22.0)


def test_meanval_noise_stays_within_one_sd():
    df = small_frame()
    np.random.seed(3)
    result = imp.meanval_imputation(df.copy(), add_noise=True)
    assert_imputed(result, df)
    for row, col in [("a", "s2"), ("b", "s3"), ("c", "s4")]:
        observed = df.loc[row].dropna()
        assert abs(result.loc[row, col] - observed.mean()) <= observed.std()


def test_medianval_noise_stays_within_one_mad():
    df = small_frame()
    np.random.seed(3)
    result = imp.medianval_imputation(df.copy(), add_noise=True)
    assert_imputed(result, df)
    for row, col in [("a", "s2"), ("b", "s3"), ("c", "s4")]:
        observed = df.loc[row].dropna()
        assert abs(result.loc[row, col] - observed.median()) <= helper.mad(observed.to_numpy())


# --------------------------------------------------------------------------- #
# kNN                                                                         #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("transposed", [True, False])
def test_knn_fills_missing_and_keeps_measured(ds, transposed):
    result = imp.knn_imputation(ds.data.copy(), k=3, transposed=transposed)
    assert_imputed(result, ds.data)


def test_knn_copies_identical_neighbour():
    # precursors b and c equal a where measured, d differs: with k=1 the missing a/s4 comes from b/c
    df = pd.DataFrame({"s1": [1.0, 1.0, 1.0, 9.0], "s2": [2.0, 2.0, 2.0, 1.0],
                       "s3": [3.0, 3.0, 3.0, 5.0], "s4": [np.nan, 4.0, 4.0, 0.0]},
                      index=["a", "b", "c", "d"])
    # transposed=True: neighbours are other precursors (Troyanskaya et al.)
    result = imp.knn_imputation(df.copy(), k=1, weights="uniform", transposed=True)
    assert result.loc["a", "s4"] == pytest.approx(4.0)


# --------------------------------------------------------------------------- #
# graph-based imputation                                                      #
# --------------------------------------------------------------------------- #
def graph_data():
    """Protein P1 with 4 precursors at fixed offsets 0, 1, 2, 3 above a sample level; P2 with one precursor."""
    samples = [f"s{i}" for i in range(1, 6)]
    level = np.array([10.0, 11.0, 12.5, 9.0, 10.5])
    precursors = ["AAAK2", "CCCK2", "DDDK2", "EEEK2", "FFFK2"]
    data = pd.DataFrame([level + off for off in (0, 1, 2, 3)] + [level + 5],
                        index=pd.Index(precursors, name="Precursor.Id"), columns=samples)
    id_mapping = pd.DataFrame({"Precursor.Id": precursors,
                               "Protein.Group": ["P1", "P1", "P1", "P1", "P2"]})
    return data, id_mapping


def test_graphbased_recovers_constant_ratio_exactly():
    truth, id_mapping = graph_data()
    data = truth.copy()
    data.loc["EEEK2", "s2"] = np.nan
    data.loc["AAAK2", "s4"] = np.nan
    result = imp.graphbased_imputation(data, id_mapping, min_precursor_estimates=3)
    np.testing.assert_allclose(result.to_numpy(), truth.to_numpy())


def test_graphbased_respects_min_precursor_estimates():
    truth, id_mapping = graph_data()
    data = truth.copy()
    data.loc[["AAAK2", "CCCK2"], "s2"] = np.nan  # only 2 other precursors present in s2
    data.loc["FFFK2", "s3"] = np.nan  # single precursor protein: never imputed
    result = imp.graphbased_imputation(data, id_mapping, min_precursor_estimates=3)
    pd.testing.assert_frame_equal(result.isna(), data.isna())
    relaxed = imp.graphbased_imputation(data, id_mapping, min_precursor_estimates=2)
    np.testing.assert_allclose(relaxed.loc[["AAAK2", "CCCK2"], "s2"], truth.loc[["AAAK2", "CCCK2"], "s2"])
    assert np.isnan(relaxed.loc["FFFK2", "s3"])


def test_graphbased_does_not_chain_imputed_values():
    truth, id_mapping = graph_data()
    data = truth.copy()
    data.loc["AAAK2", "s2"] = np.nan
    data.loc["CCCK2", "s2"] = np.nan
    result = imp.graphbased_imputation(data, id_mapping, min_precursor_estimates=2)
    # each value estimated from the 2 measured precursors only, input not modified
    np.testing.assert_allclose(result.loc[["AAAK2", "CCCK2"], "s2"], truth.loc[["AAAK2", "CCCK2"], "s2"])
    assert data.loc["AAAK2", "s2"] != data.loc["AAAK2", "s2"]  # still NaN in the input


def test_graphbased_weighted_variants_agree_on_consistent_ratios():
    truth, id_mapping = graph_data()
    data = truth.copy()
    data.loc["DDDK2", "s5"] = np.nan
    for kwargs in ({"weighting": True}, {"consistency_weighting": True}):
        result = imp.graphbased_imputation(data, id_mapping, min_precursor_estimates=3, **kwargs)
        assert result.loc["DDDK2", "s5"] == pytest.approx(truth.loc["DDDK2", "s5"])


def test_graphbased_consistency_weighting_requires_positive_mad_floor():
    data, id_mapping = graph_data()
    with pytest.raises(ValueError, match="mad_floor"):
        imp.graphbased_imputation(data, id_mapping, consistency_weighting=True, mad_floor=0)


def test_graphbased_excludes_modified_peptides_if_requested():
    samples = ["s1", "s2", "s3", "s4"]
    level = np.array([10.0, 11.0, 12.0, 13.0])
    precursors = ["AAAK2", "CCCK2", "DDDK2", "M(UniMod:35)EEK2", "MEEK2", "C(UniMod:4)GGK2"]
    data = pd.DataFrame([level + i for i in range(len(precursors))],
                        index=pd.Index(precursors, name="Precursor.Id"), columns=samples)
    id_mapping = pd.DataFrame({"Precursor.Id": precursors, "Protein.Group": ["P1"] * len(precursors)})
    data.loc[["MEEK2", "C(UniMod:4)GGK2"], "s3"] = np.nan
    result = imp.graphbased_imputation(data, id_mapping, impute_modifications=False, min_precursor_estimates=3)
    # MEEK2 shares the bare sequence with an oxidised form -> excluded; UniMod:4 is fixed -> imputed
    assert np.isnan(result.loc["MEEK2", "s3"])
    assert result.loc["C(UniMod:4)GGK2", "s3"] == pytest.approx(level[2] + 5)
    result_all = imp.graphbased_imputation(data, id_mapping, impute_modifications=True, min_precursor_estimates=3)
    assert result_all.loc["MEEK2", "s3"] == pytest.approx(level[2] + 4)


@pytest.mark.parametrize("precursor, expected", [
    ("(UniMod:1)SDKPDM(UniMod:35)AEIEK3", "SDKPDMAEIEK"),
    ("PEPTIDEK2", "PEPTIDEK"),
    ("_AC[+57.02]K_.2", "ACK"),
])
def test_bare_sequence(precursor, expected):
    assert imp._bare_sequence(precursor) == expected


# --------------------------------------------------------------------------- #
# Bayesian PCA                                                                #
# --------------------------------------------------------------------------- #
def low_rank(n_samples=20, n_ids=8, seed=0):
    rng = np.random.default_rng(seed)
    scores = rng.normal(0, 1, (n_samples, 2))
    loadings = rng.normal(0, 1, (2, n_ids))
    values = 15 + scores @ loadings + rng.normal(0, 0.02, (n_samples, n_ids))
    return pd.DataFrame(values, index=[f"s{i}" for i in range(n_samples)], columns=[f"p{j}" for j in range(n_ids)])


def test_bpca_recovers_low_rank_structure():
    truth = low_rank()
    data = truth.copy()
    rng = np.random.default_rng(1)
    missing = rng.random(data.shape) < 0.1
    data = data.mask(missing)
    result = imp.bpca_fill(data)
    assert_imputed(result, data)
    err = np.abs(result.to_numpy() - truth.to_numpy())[missing]
    # clearly better than mean imputation of every id (rank-2 data, little noise)
    mean_err = np.abs(data.mean().to_numpy()[None, :] - truth.to_numpy())[missing]
    assert err.mean() < 0.2 * mean_err.mean()
    assert not np.allclose(result.to_numpy(), data.fillna(data.mean()).to_numpy())


def low_rank_no_complete_row(n_samples=12, n_ids=30, seed=3):
    """rank-3 data in which every sample (row) has at least one missing value (usual case in the pipeline)."""
    rng = np.random.default_rng(seed)
    truth = pd.DataFrame(20 + rng.normal(0, 1, (n_samples, 3)) @ rng.normal(0, 1, (3, n_ids))
                         + rng.normal(0, 0.05, (n_samples, n_ids)),
                         index=[f"s{i}" for i in range(n_samples)], columns=[f"p{j}" for j in range(n_ids)])
    missing = rng.random(truth.shape) < 0.15
    for i in range(n_samples):
        missing[i, i % n_ids] = True
    return truth, missing


def test_bpca_without_complete_rows():
    truth, missing = low_rank_no_complete_row()
    data = truth.mask(missing)
    assert data.isna().any(axis=1).all()
    result = imp.bpca_fill(data)
    assert_imputed(result, data)
    err = np.abs(result.to_numpy() - truth.to_numpy())[missing].mean()
    mean_err = np.abs(data.mean().to_numpy()[None, :] - truth.to_numpy())[missing].mean()
    assert err < 0.2 * mean_err


def wide_low_rank(n_samples=40, n_ids=200, rank=5, seed=0):
    """typical pipeline shape: many more ids than samples (before the fix: result equal to mean imputation)."""
    rng = np.random.default_rng(seed)
    truth = pd.DataFrame(20 + rng.normal(0, 1, (n_samples, rank)) @ rng.normal(0, 1, (rank, n_ids))
                         + rng.normal(0, 0.2, (n_samples, n_ids)),
                         index=[f"s{i}" for i in range(n_samples)], columns=[f"p{j}" for j in range(n_ids)])
    missing = rng.random(truth.shape) < 0.1
    return truth, missing


def test_bpca_with_more_ids_than_samples():
    truth, missing = wide_low_rank()
    data = truth.mask(missing)
    result = imp.bpca_fill(data)
    assert_imputed(result, data)
    err = np.abs(result.to_numpy() - truth.to_numpy())[missing].mean()
    mean_err = np.abs(data.mean().to_numpy()[None, :] - truth.to_numpy())[missing].mean()
    assert err < 0.2 * mean_err


@requires_rscript
@pytest.mark.parametrize("components", ["all", "15"])
@pytest.mark.parametrize("dataset", ["low_rank", "no_complete_row", "more_ids_than_samples"])
def test_bpca_matches_r_pcamethods(dataset, components, tmp_path):
    # same algorithm (Oba et al.) as pcaMethods::bpca with the same number of components
    # (all: min(d-1, N-2), the default; 15: min(15, d-1, N-2), set via n_components) and unit-variance scaling
    if dataset == "low_rank":
        truth = low_rank()
        missing = np.random.default_rng(1).random(truth.shape) < 0.1
    elif dataset == "no_complete_row":
        truth, missing = low_rank_no_complete_row()
    else:
        truth, missing = wide_low_rank()
    data = truth.mask(missing)
    n_components = None if components == "all" else min(15, data.shape[1] - 1, data.shape[0] - 2)
    data.to_csv(tmp_path / "data.tsv", sep="\t")
    subprocess.run(["Rscript", "-e",
                    "suppressMessages(library(pcaMethods)); x <- as.matrix(read.delim(commandArgs(TRUE)[1], row.names=1)); "
                    "q <- as.numeric(commandArgs(TRUE)[3]); "
                    "r <- suppressWarnings(pca(x, method='bpca', nPcs=if (is.na(q)) max(1, min(ncol(x)-1, nrow(x)-2)) else q, scale='uv', center=TRUE, maxSteps=200)); "
                    "write.table(completeObs(r), commandArgs(TRUE)[2], sep='\\t', quote=FALSE, col.names=NA)",
                    str(tmp_path / "data.tsv"), str(tmp_path / "r.tsv"), str(n_components)], check=True, capture_output=True)
    r_result = pd.read_csv(tmp_path / "r.tsv", sep="\t", index_col=0)
    result = imp.bpca_fill(data, n_components=n_components)
    # same algorithm and number of components; small differences from initialisation and convergence
    diff = np.abs(result.to_numpy() - r_result.to_numpy())[missing]
    assert diff.max() < 0.02 and np.median(diff) < 0.005
    # both clearly better than mean imputation, and of similar quality
    err = np.abs(result.to_numpy() - truth.to_numpy())[missing].mean()
    r_err = np.abs(r_result.to_numpy() - truth.to_numpy())[missing].mean()
    assert err < 1.5 * r_err


def test_bpca_skips_ids_with_fewer_than_two_distinct_values():
    data = low_rank()
    data.iloc[0:3, 0] = np.nan
    data.iloc[:, 1] = 7.0
    data.iloc[2, 1] = np.nan  # constant column with a missing value
    data.iloc[1:, 2] = np.nan  # single observed value
    with pytest.warns(UserWarning, match="2 of 8 ids with fewer than 2 distinct"):
        result = imp.bpca_fill(data)
    expected_missing = data.isna()
    expected_missing.iloc[0:3, 0] = False
    assert_imputed(result, data, allow_missing=expected_missing)


@pytest.mark.parametrize("n_components, expected_q, warns", [
    (None, 18, False),   # all possible components: min(ids - 1, samples - 2) = min(29, 18)
    (5, 5, False),
    (18, 18, False),
    (50, 18, True),      # too large: capped to the maximum
    (0, 1, True),        # too small: at least 1
])
def test_bpca_n_components(n_components, expected_q, warns):
    q, warning_str = imp.bpca_n_components(n_samples=20, n_ids=30, n_components=n_components)
    assert q == expected_q
    if warns:
        assert warning_str == f"###WARNING###: nPCs_impute = {n_components} is outside the possible range 1 to 18"\
            f" (number of ids - 1, number of samples - 2), {expected_q} principal components used.\n"
    else:
        assert warning_str == ""


@pytest.mark.parametrize("n_components, expected_q", [(None, 7), (3, 3), (100, 7)])
def test_bpca_fill_reports_number_of_components(n_components, expected_q):
    # low_rank: 20 samples x 8 ids -> all possible components = min(8 - 1, 20 - 2) = 7
    truth = low_rank()
    data = truth.mask(np.random.default_rng(1).random(truth.shape) < 0.1)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = imp.bpca_fill(data, n_components=n_components)
    assert_imputed(result, data)
    assert result.attrs["n_components"] == expected_q
    assert ("outside the possible range" in result.attrs["n_components_warning"]) == (n_components == 100)
    assert any("outside the possible range" in str(w.message) for w in caught) == (n_components == 100)


def test_bpca_fill_default_uses_all_components():
    truth, missing = wide_low_rank()
    data = truth.mask(missing)
    default = imp.bpca_fill(data)
    explicit = imp.bpca_fill(data, n_components=min(data.shape[1] - 1, data.shape[0] - 2))
    pd.testing.assert_frame_equal(default, explicit)
    assert default.attrs["n_components"] == data.shape[0] - 2


def test_bpca_with_less_than_two_eligible_ids_returns_copy():
    data = pd.DataFrame({"p0": [1.0, 2.0, np.nan], "p1": [5.0, 5.0, np.nan]})
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = imp.bpca_fill(data)
    pd.testing.assert_frame_equal(result, data)


# --------------------------------------------------------------------------- #
# missingness estimation                                                      #
# --------------------------------------------------------------------------- #
def test_assign_missingness_marks_absent_proteins():
    data = pd.DataFrame({"s1": [10.0, 11.0, 12.0, np.nan], "s2": [np.nan, np.nan, 12.5, 13.0],
                         "s3": [10.5, np.nan, np.nan, np.nan]},
                        index=pd.Index(["a", "b", "c", "d"], name="Precursor.Id"))
    id_mapping = pd.DataFrame({"Precursor.Id": ["a", "b", "c", "d"], "Protein.Group": ["P1", "P1", "P2", "P2"]})
    mask = data.notna().astype(float)
    result = imp.assign_missingness(data, id_mapping, mask_df=mask, on_filter_mask=False)
    result.index = result.index.get_level_values("Precursor.Id")
    result = result.loc[data.index, data.columns]
    expected = np.array([["", "ProtAbsence", ""], ["", "ProtAbsence", ""],
                         ["", "", "ProtAbsence"], ["", "", "ProtAbsence"]], dtype=object)
    assert (result.to_numpy() == expected).all()

    # on_filter_mask: a precursor identified before filtering (mask >= 1) counts as presence of the protein
    mask.loc["a", "s2"] = 1.0
    result = imp.assign_missingness(data, id_mapping, mask_df=mask, on_filter_mask=True)
    result.index = result.index.get_level_values("Precursor.Id")
    assert result.loc["b", "s2"] == ""
    assert result.loc["d", "s3"] == "ProtAbsence"


def intensity_dependent_data(seed=0):
    """Low-abundant precursors are mostly missing, high-abundant ones almost complete."""
    rng = np.random.default_rng(seed)
    level = np.linspace(8, 20, 120)[:, None]
    data = pd.DataFrame(level + rng.normal(0, 0.3, (120, 20)))
    prob_missing = 1 / (1 + np.exp((level - 14) * 1.5))
    return data.mask(rng.random(data.shape) < prob_missing)


def test_detection_probability_curve_boundary_near_midpoint():
    data = intensity_dependent_data()
    boundary, res = imp.detection_probability_curve(data, boundary=0.5)
    assert 13 < boundary < 15
    assert {"Avg Log2 Abundance", "Completeness", "Completeness pred"} <= set(res.columns)
    assert res["Avg Log2 Abundance"].is_monotonic_increasing


@pytest.mark.parametrize("method", ["logit-linear", "logit-linear-fit", "logit-linear-splines",
                                    "logit-linear-capped", "response-binned-splines"])
def test_detection_probability_curve_methods_give_boundary_in_range(method):
    data = intensity_dependent_data()
    boundary, _ = imp.detection_probability_curve(data, method=method)
    assert 11 < boundary < 17


def test_intensity_dependent_missingness_classifies_ha_la():
    data = intensity_dependent_data()
    mask, _, boundary = imp.intensity_dependent_missingness_estimation(data)
    means = data.mean(axis=1)
    assert set(np.unique(mask.to_numpy())) <= {"", "HA", "LA"}
    # measured values are never classified
    assert (mask.to_numpy()[data.notna().to_numpy()] == "").all()
    # missing values of low-abundant precursors are LA, of high-abundant precursors HA
    missing = data.isna()
    low = means < boundary
    high = means >= boundary
    assert low.sum() > 0 and high.sum() > 0
    assert (mask[low].to_numpy()[missing[low].to_numpy()] == "LA").all()
    assert (mask[high].to_numpy()[missing[high].to_numpy()] == "HA").all()
    # precursors without any measured value cannot be classified
    unclassified = means.isna()
    assert (mask[unclassified].to_numpy() == "").all()


# --------------------------------------------------------------------------- #
# helpers                                                                     #
# --------------------------------------------------------------------------- #
def test_nanmedian_lastaxis_matches_numpy():
    rng = np.random.default_rng(2)
    values = rng.normal(size=(6, 7, 9))
    values[rng.random(values.shape) < 0.3] = np.nan
    values[0, 0, :] = np.nan
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        expected = np.nanmedian(values, axis=-1)
    np.testing.assert_allclose(imp._nanmedian_lastaxis(values), expected, equal_nan=True)


def test_weighted_nanmedian_lastaxis_matches_helper():
    rng = np.random.default_rng(4)
    values = rng.normal(size=(30, 7))
    values[rng.random(values.shape) < 0.3] = np.nan
    weights = rng.integers(0, 4, size=values.shape).astype(float)
    result = imp._weighted_nanmedian_lastaxis(values, weights)
    for i in range(values.shape[0]):
        np.testing.assert_allclose(result[i], helper.weighted_nanmedian(values[i], weights[i]), equal_nan=True)


def test_weighted_nanmedian_with_equal_weights_is_median():
    values = np.array([[1.0, 5.0, 3.0, np.nan], [4.0, 1.0, 2.0, 3.0], [np.nan] * 4])
    result = imp._weighted_nanmedian_lastaxis(values, np.ones_like(values))
    np.testing.assert_allclose(result, [3.0, 2.5, np.nan], equal_nan=True)


def test_get_indexes_and_obtain_missingness_for_log():
    df = small_frame()
    assert sorted(imp.getIndexes(df.isna(), True)) == [("a", "s2"), ("b", "s3"), ("c", "s4")]
    total, n_missing, locs = imp.obtain_missingness_for_log(df)
    assert (total, n_missing) == (12, 3)
    assert sorted(locs) == [("a", "s2"), ("b", "s3"), ("c", "s4")]


def test_update_mask_adds_value_at_locations():
    mask = small_frame().notna().astype(float)
    result = imp.update_mask(mask.copy(), [("a", "s2"), ("c", "s4")], 0.99)
    expected = mask.copy()
    expected.loc["a", "s2"] = 0.99
    expected.loc["c", "s4"] = 0.99
    pd.testing.assert_frame_equal(result, expected)

"""
Unit tests for modules_python/module_normalisation.py (functions only, no main()).

Data orientation as in the module: precursors x samples, log2 values.
"""
import numpy as np
import pandas as pd
import pytest

import module_normalisation as norm
from synthetic import make_dataset


@pytest.fixture
def ds():
    return make_dataset(n_precursors=60, n_batches=3, per_batch=8, missing_rate=0.05)


@pytest.fixture
def complete():
    """Data without missing values: column-wise statistics are exact."""
    return make_dataset(n_precursors=60, n_batches=3, per_batch=8, missing_rate=0.0).data


def assert_same_layout(result, data):
    """Same precursors, samples and order; missing values stay missing."""
    assert list(result.index) == list(data.index)
    assert list(result.columns) == list(data.columns)
    assert result.isna().equals(data.isna())


# --------------------------------------------------------------------------- #
# median / mean centering                                                     #
# --------------------------------------------------------------------------- #
def test_median_centering_aligns_sample_medians(ds):
    result = norm.median_centering(ds.data)
    assert_same_layout(result, ds.data)
    medians = result.median()
    # all samples end up at the overall median of the input
    np.testing.assert_allclose(medians, ds.data.median().median())


def test_mean_centering_aligns_sample_means(ds):
    result = norm.mean_centering(ds.data)
    assert_same_layout(result, ds.data)
    np.testing.assert_allclose(result.mean(), ds.data.mean().mean())


# --------------------------------------------------------------------------- #
# median scaling                                                              #
# --------------------------------------------------------------------------- #
def test_get_normalization_factors_known_values():
    # three samples shifted by +1, 0, -1 -> factors -1, 0, +1
    df = pd.DataFrame({"a": [11.0, 12, 13], "b": [10.0, 11, 12], "c": [9.0, 10, 11]})
    np.testing.assert_allclose(norm.get_normalization_factors(df), [-1, 0, 1])


def test_get_normalization_factors_rejects_invalid_axis(complete):
    with pytest.raises(ValueError, match="Axis"):
        norm.get_normalization_factors(complete, axis=2)


def test_median_scaling_removes_sample_offsets(complete, tmp_path):
    result, log = norm.normalize_median_scaling(complete, str(tmp_path), "")
    assert_same_layout(result, complete)
    np.testing.assert_allclose(result.median(), result.median().iloc[0])
    # factors are written for every sample
    factors = pd.read_csv(tmp_path / "Normalization_factors.tsv", sep="\t", index_col=0)
    assert list(factors.index) == list(complete.columns)
    assert "precursors that are present in" in log


def test_median_scaling_excludes_outlier_sample(tmp_path):
    # no batch effect and small loading offsets: only the shifted sample is an outlier
    data = make_dataset(n_precursors=60, n_batches=3, per_batch=8, missing_rate=0.0,
                        batch_shift=0.0, offset_sd=0.1).data
    data["S1_03"] += 5  # far outside min_nf/max_nf = -1/1
    result, log = norm.normalize_median_scaling(
        data, str(tmp_path), "", exclude_outlier_nfs=True, on_mad=False, min_nf=-1, max_nf=1)
    assert "S1_03" not in result.columns
    assert result.shape[1] == data.shape[1] - 1
    assert "excluded due to extreme normalization factors" in log
    assert "S1_03" in log


def test_outlier_exclusion_without_remaining_samples_keeps_log(complete):
    factors = np.full(complete.shape[1], 5.0)  # every factor outside -1/1
    with pytest.raises(ValueError, match="No samples remaining") as err:
        norm.exclude_outlier_normalization_factors(
            complete, factors, "previous log\n", on_mad=False, min_nf=-1, max_nf=1)
    # messages collected before the error travel with it (written to the log by main)
    assert err.value.module_output == "previous log\n"


# --------------------------------------------------------------------------- #
# median scaling on a peptide list                                            #
# --------------------------------------------------------------------------- #
def test_peptide_list_uses_only_precursors_present_in_data(ds, tmp_path):
    peptides = ds.id_mapping["Stripped.Sequence"].iloc[:10].tolist()
    # two of the listed precursors were removed by an earlier filter step
    data = ds.data.drop(index=ds.id_mapping["Precursor.Id"].iloc[:2])

    result, log = norm.normalize_from_peptide_list(
        data, peptides, ds.id_mapping, str(tmp_path), normalization_on_intersecting_precs=False)

    assert_same_layout(result, data)
    assert "###WARNING###: 2 of 10 precursors from the peptide list are not present" in log
    # factors computed from the 8 remaining listed precursors only
    used = data.loc[ds.id_mapping["Precursor.Id"].iloc[2:10]]
    np.testing.assert_allclose(result, data + norm.get_normalization_factors(used))


def test_peptide_list_without_any_present_precursor_raises(ds, tmp_path):
    peptides = ds.id_mapping["Stripped.Sequence"].iloc[:3].tolist()
    data = ds.data.drop(index=ds.id_mapping["Precursor.Id"].iloc[:3])
    with pytest.raises(ValueError, match="None of the precursors") as err:
        norm.normalize_from_peptide_list(data, peptides, ds.id_mapping, str(tmp_path))
    assert "3 of 3 precursors" in err.value.module_output


def test_peptide_list_normlabel_selects_precursors(ds, tmp_path):
    # label heavy precursors "-H"; only those may be used for the factors
    id_mapping = ds.id_mapping.copy()
    data = ds.data.copy()
    heavy = id_mapping["Precursor.Id"].iloc[:5] + "-H"
    data = pd.concat([data, data.iloc[:5].set_axis(heavy) + 3])
    id_mapping = pd.concat([id_mapping, id_mapping.iloc[:5].assign(**{"Precursor.Id": heavy.values})])
    peptides = id_mapping["Stripped.Sequence"].iloc[:5].tolist()

    result, _ = norm.normalize_from_peptide_list(
        data, peptides, id_mapping, str(tmp_path), normlabel="-H",
        normalization_on_intersecting_precs=False)
    expected = data + norm.get_normalization_factors(data.loc[heavy])
    np.testing.assert_allclose(result, expected)


# --------------------------------------------------------------------------- #
# quantile normalisation                                                      #
# --------------------------------------------------------------------------- #
def test_quantile_ranked_gives_identical_distributions(complete):
    result = norm.normalize_quantile_ranked(complete)
    assert list(result.index) == list(complete.index)
    sorted_cols = np.sort(result.to_numpy(), axis=0)
    # every sample has the same set of values
    np.testing.assert_allclose(sorted_cols, np.repeat(sorted_cols[:, :1], result.shape[1], axis=1))


def test_quantile_ranked_matches_classical_algorithm(complete):
    # classical quantile normalisation: k-th smallest value of every sample
    # becomes the mean of the k-th smallest values of all samples
    reference = np.sort(complete.to_numpy(), axis=0).mean(axis=1)
    expected = complete.rank().astype(int).apply(lambda col: pd.Series(reference[col - 1], index=col.index))
    np.testing.assert_allclose(norm.normalize_quantile_ranked(complete), expected)


def test_quantile_ranked_keeps_order_of_unsorted_input(complete):
    shuffled = complete.sample(frac=1, random_state=3)[list(reversed(complete.columns))]
    result = norm.normalize_quantile_ranked(shuffled)
    assert_same_layout(result, shuffled)
    pd.testing.assert_frame_equal(result.loc[complete.index, complete.columns],
                                  norm.normalize_quantile_ranked(complete))


@pytest.mark.parametrize("missing_rate", [0.1, 0.3])
def test_quantile_ranked_with_missing_values(missing_rate):
    data = make_dataset(n_precursors=200, missing_rate=missing_rate).data
    result = norm.normalize_quantile_ranked(data)
    assert_same_layout(result, data)
    assert np.isfinite(result.to_numpy()[data.notna().to_numpy()]).all()
    for sample in data.columns:
        measured = data[sample].dropna().sort_values().index
        # order of the values within a sample is kept
        assert (np.diff(result.loc[measured, sample].to_numpy()) >= 0).all(), sample
    # samples with different numbers of values share the same range
    np.testing.assert_allclose(result.min(), result.min().iloc[0])
    np.testing.assert_allclose(result.max(), result.max().iloc[0])


def test_quantile_normal_is_reproducible_and_keeps_location(complete):
    first = norm.normalize_quantile(complete, "normal", seed=42)
    second = norm.normalize_quantile(complete, "normal", seed=42)
    pd.testing.assert_frame_equal(first, second)
    assert first.shape == complete.shape
    assert abs(first.mean().mean() - complete.mean().mean()) < 0.1

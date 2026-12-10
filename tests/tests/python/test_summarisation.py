"""
Unit tests for modules_python/module_summarisation.py (functions only, no main()).

Data orientation as in the module: precursors x samples, log2 values.
Most tests use "parallel" precursors (log2 value = precursor level + protein
profile), for which every pooling method has a closed-form result.
"""
import numpy as np
import pandas as pd
import pytest

import module_summarisation as summ
from synthetic import make_dataset
from synthetic_summarisation import expected_sum, make_parallel_dataset

PROFILE = np.array([0.0, 1.0, -0.5, 2.0, 0.3, -1.2])
SAMPLES = [f"S{i + 1}" for i in range(len(PROFILE))]


def parallel_protein(levels, protein="P1", prefix="A", profile=PROFILE):
    """Precursors <prefix>0, <prefix>1, ... of one protein: value = level + profile."""
    ids = [f"{prefix}{k}" for k in range(len(levels))]
    data = pd.DataFrame(np.add.outer(np.asarray(levels, dtype=float), profile),
                        index=pd.Index(ids, name="Precursor.Id"), columns=SAMPLES)
    mapping = pd.DataFrame({"Precursor.Id": ids, "Protein.Group": protein})
    return data, mapping


def measured_mask(data):
    return data.notna().astype(float)


def top_n(data, mapping, mask=None, **kwargs):
    kwargs.setdefault("seq_col", "Precursor.Id")
    mask = measured_mask(data) if mask is None else mask
    return summ.topN_summarization(data, mapping, mask, "", **kwargs)


# --------------------------------------------------------------------------- #
# small helpers                                                               #
# --------------------------------------------------------------------------- #
def test_weighted_harmonic_mean_known_values():
    assert summ.weighted_harmonic_mean([1, 2, 4]) == pytest.approx(3 / (1 + 0.5 + 0.25))
    # weights: sum(w) / sum(w / x)
    assert summ.weighted_harmonic_mean([1, 2, 4], [2, 1, 1]) == pytest.approx(4 / (2 + 0.5 + 0.25))
    assert summ.weighted_harmonic_mean([5, 5]) == pytest.approx(5)


def test_geometric_mean_known_values_and_zero():
    assert summ.geometric_mean([1, 4, 16]) == pytest.approx(4)
    # computed in log space: no overflow for large intensities
    assert summ.geometric_mean([2.0 ** 1000, 2.0 ** 1010]) == pytest.approx(2.0 ** 1005)
    assert summ.geometric_mean([3, 0, 5]) == 0.0


def test_pairwise_complete_corr_matches_pandas():
    rng = np.random.default_rng(3)
    X = rng.normal(size=(6, 10))
    X[rng.random(X.shape) < 0.25] = np.nan
    X[5, 3:] = np.nan  # only 3 observed values: few shared samples with the others
    expected = pd.DataFrame(X).T.corr(min_periods=3).to_numpy()
    np.testing.assert_allclose(summ._pairwise_complete_corr(X, min_periods=3), expected, atol=1e-12)


# --------------------------------------------------------------------------- #
# aligned pooling                                                             #
# --------------------------------------------------------------------------- #
def test_aligned_pooling_parallel_precursors_give_mean_level_plus_profile():
    levels = np.array([20.0, 17.0, 14.5])
    L = np.add.outer(levels, PROFILE)
    np.testing.assert_allclose(summ.aligned_pooling(L), levels.mean() + PROFILE)


def test_aligned_pooling_skips_missing_values():
    levels = np.array([20.0, 17.0, 14.5])
    L = np.add.outer(levels, PROFILE)
    L[0, 1] = np.nan
    L[2, [1, 4]] = np.nan
    # parallel precursors: the result does not depend on which ones are missing
    np.testing.assert_allclose(summ.aligned_pooling(L), levels.mean() + PROFILE)


def test_aligned_pooling_is_robust_to_single_interference():
    levels = np.array([20.0, 17.0, 14.5, 16.0, 18.0])
    L = np.add.outer(levels, PROFILE)
    L[1, 3] += 6  # interfered value
    np.testing.assert_allclose(summ.aligned_pooling(L), levels.mean() + PROFILE)


def test_aligned_pooling_single_precursor_and_no_co_observation():
    single = np.array([[10.0, np.nan, 12.0]])
    np.testing.assert_array_equal(summ.aligned_pooling(single), single[0])
    # two precursors never observed in the same sample: no offsets, all missing
    disjoint = np.array([[10.0, np.nan], [np.nan, 12.0]])
    assert np.isnan(summ.aligned_pooling(disjoint)).all()


def test_aligned_pooling_does_not_depend_on_chunk_size():
    rng = np.random.default_rng(5)
    L = rng.normal(15, 2, (7, 12))
    L[rng.random(L.shape) < 0.2] = np.nan
    np.testing.assert_allclose(summ.aligned_pooling(L, max_chunk_elements=12),
                               summ.aligned_pooling(L))


# --------------------------------------------------------------------------- #
# topN summarisation: pooling                                                 #
# --------------------------------------------------------------------------- #
LEVELS = [20.0, 18.0, 16.0, 14.0]  # A0 most abundant


@pytest.mark.parametrize("pooling, level", [
    ("mean", np.log2((2.0 ** 20 + 2.0 ** 18) / 2)),
    ("gmean", 19.0),
    ("hmean", np.log2(2 / (2.0 ** -20 + 2.0 ** -18))),
    ("aligned", 19.0),
])
def test_top_n_pooling_exact_values(pooling, level):
    data, mapping = parallel_protein(LEVELS)
    result, id_map, log = top_n(data, mapping, top_n_peptides=2, pooling=pooling)
    assert list(result.index) == ["P1"]
    assert list(result.columns) == SAMPLES
    np.testing.assert_allclose(result.loc["P1"].to_numpy(), level + PROFILE)
    assert "###WARNING###" not in log
    assert "###ERROR###" not in log


def test_top_n_selects_most_abundant_precursors_and_flags_them():
    data, mapping = parallel_protein(LEVELS)
    _, id_map, _ = top_n(data, mapping, top_n_peptides=2, pooling="aligned")
    assert id_map.index.name == "Precursor.Id"
    assert id_map["Summarisation"].to_dict() == {"A0": 1, "A1": 1, "A2": 0, "A3": 0}


def test_top_n_larger_than_protein_uses_all_precursors():
    data, mapping = parallel_protein(LEVELS)
    result, id_map, _ = top_n(data, mapping, top_n_peptides=10, pooling="gmean")
    np.testing.assert_allclose(result.loc["P1"].to_numpy(), np.mean(LEVELS) + PROFILE)
    assert (id_map["Summarisation"] == 1).all()


@pytest.mark.parametrize("pooling", ["mean", "gmean", "hmean", "aligned"])
def test_single_precursor_protein_equals_precursor(pooling):
    data, mapping = parallel_protein([15.3], protein="SOLO")
    result, id_map, _ = top_n(data, mapping, top_n_peptides=3, pooling=pooling)
    np.testing.assert_allclose(result.loc["SOLO"].to_numpy(), data.iloc[0].to_numpy())
    assert id_map.loc["A0", "Summarisation"] == 1


def test_selection_ignores_imputed_values():
    # A0 is the most intense precursor but imputed (mask 0.99) in all but one sample:
    # on measured values it has 1 of 6 values and loses against the complete A1
    data, mapping = parallel_protein([20.0, 15.0])
    mask = measured_mask(data)
    mask.loc["A0", SAMPLES[1:]] = 0.99
    _, id_map, _ = top_n(data, mapping, mask=mask, top_n_peptides=1, pooling="aligned")
    assert id_map["Summarisation"].to_dict() == {"A0": 0, "A1": 1}
    # without the imputation flag A0 is selected
    _, id_map, _ = top_n(data, mapping, top_n_peptides=1, pooling="aligned")
    assert id_map["Summarisation"].to_dict() == {"A0": 1, "A1": 0}


def test_selection_prefers_correlated_precursor():
    # A0 and A1 follow the profile, A2 is the most abundant but anti-correlated
    data, mapping = parallel_protein([16.0, 15.5, 17.0])
    data.loc["A2"] = 17.0 - PROFILE
    assert (2 ** data).sum(axis=1).idxmax() == "A2"
    _, id_map, _ = top_n(data, mapping, top_n_peptides=2, pooling="aligned")
    assert id_map["Summarisation"].to_dict() == {"A0": 1, "A1": 1, "A2": 0}


def test_ties_are_broken_by_precursor_id_independent_of_input_order():
    data, mapping = parallel_protein([15.0, 15.0])  # identical precursors A0, A1
    for order in (["A0", "A1"], ["A1", "A0"]):
        _, id_map, _ = top_n(data.loc[order], mapping.set_index("Precursor.Id").loc[order].reset_index(),
                             top_n_peptides=1, pooling="aligned")
        assert id_map.loc["A0", "Summarisation"] == 1
        assert id_map.loc["A1", "Summarisation"] == 0


# --------------------------------------------------------------------------- #
# topN summarisation: min_peptides, mapping, protein_col                      #
# --------------------------------------------------------------------------- #
def two_proteins(profile2=PROFILE[::-1]):
    d1, m1 = parallel_protein([18.0, 17.0, 16.0], protein="P1", prefix="A")
    d2, m2 = parallel_protein([19.0, 15.0], protein="P2", prefix="B", profile=profile2)
    return pd.concat([d1, d2]), pd.concat([m1, m2], ignore_index=True)


def test_min_peptides_drops_protein_and_flags_precursors():
    data, mapping = two_proteins()
    result, id_map, _ = top_n(data, mapping, top_n_peptides=3, min_peptides=3, pooling="aligned")
    assert list(result.index) == ["P1"]
    assert id_map["Summarisation"].to_dict() == {"A0": 1, "A1": 1, "A2": 1, "B0": -1, "B1": -1}


def test_min_peptides_flags_all_precursors_of_dropped_protein():
    # top_n_peptides < precursors of the protein < min_peptides: every precursor of the
    # dropped protein is flagged -1, not only the top_n_peptides selected ones
    data, mapping = two_proteins()
    result, id_map, _ = top_n(data, mapping, top_n_peptides=1, min_peptides=3, pooling="aligned")
    assert list(result.index) == ["P1"]
    assert id_map.loc[["B0", "B1"], "Summarisation"].tolist() == [-1, -1]
    assert id_map.loc[["A0", "A1", "A2"], "Summarisation"].tolist() == [1, 0, 0]


def test_min_peptides_counts_only_precursors_in_data():
    # P1 has 3 precursors in the id_mapping but only 2 left in the data
    data, mapping = two_proteins()
    data = data.drop(index="A2")
    result, id_map, _ = top_n(data, mapping, top_n_peptides=3, min_peptides=3, pooling="aligned")
    assert result.empty
    assert id_map.loc["A2", "Summarisation"] == 0  # not in data: not used
    assert (id_map.loc[["A0", "A1", "B0", "B1"], "Summarisation"] == -1).all()


def test_mapping_and_data_need_not_match_exactly():
    data, mapping = two_proteins()
    # precursor only in the data (no protein) and protein only in the id_mapping
    data.loc["ORPHAN"] = 12.0
    mapping = pd.concat([mapping, pd.DataFrame({"Precursor.Id": ["C0"], "Protein.Group": ["P3"]})],
                        ignore_index=True)
    result, id_map, _ = top_n(data, mapping, top_n_peptides=3, pooling="gmean")
    # proteins in the order of the id_mapping, only those with precursors in the data
    assert list(result.index) == ["P1", "P2"]
    assert id_map.loc["C0", "Summarisation"] == 0
    assert "ORPHAN" not in id_map.index
    np.testing.assert_allclose(result.loc["P2"].to_numpy(), 17.0 + PROFILE[::-1])


def test_top_n_does_not_change_inputs():
    data, mapping = two_proteins()
    data.iloc[0, 1] = np.nan
    data_copy, mapping_copy = data.copy(), mapping.copy()
    top_n(data, mapping, top_n_peptides=2, pooling="mean")
    pd.testing.assert_frame_equal(data, data_copy)
    pd.testing.assert_frame_equal(mapping, mapping_copy)


def test_top_n_uses_protein_col_as_index_name_and_in_log():
    data, mapping = two_proteins()
    mapping["Genes"] = mapping["Protein.Group"].map({"P1": "GENE1", "P2": "GENE2"})
    result, _, log = top_n(data, mapping, top_n_peptides=3, pooling="aligned", protein_col="Genes")
    assert result.index.name == "Genes"
    assert list(result.index) == ["GENE1", "GENE2"]
    assert "Summarizing precursor quantities to Genes intensities" in log


def test_top_n_protein_col_can_merge_protein_groups():
    # two protein groups map to the same gene: summarised together
    data, mapping = two_proteins(profile2=PROFILE)
    mapping["Genes"] = "GENE"
    result, id_map, _ = top_n(data, mapping, top_n_peptides=1, pooling="aligned", protein_col="Genes")
    assert list(result.index) == ["GENE"]
    assert id_map["Summarisation"].sum() == 1
    assert id_map.loc["B0", "Summarisation"] == 1  # 19: most abundant


def test_top_n_missing_protein_col_logs_error():
    data, mapping = two_proteins()
    result, _, log = top_n(data, mapping, pooling="aligned", protein_col="Genes")
    assert "###ERROR###: Column 'Genes' (protein_col) not found in id_mapping.\n" in log
    # input returned unchanged
    pd.testing.assert_frame_equal(result, data)


def test_top_n_missing_seq_col_logs_error():
    data, mapping = two_proteins()
    _, _, log = top_n(data, mapping, pooling="aligned", seq_col="Precursor.ID")
    assert "###ERROR###: Column 'Precursor.ID' (seq_col) not found in id_mapping.\n" in log


def test_top_n_rejects_unknown_pooling():
    data, mapping = two_proteins()
    with pytest.raises(ValueError, match="pooling must be one of"):
        top_n(data, mapping, pooling="median")


def test_top_n_rejects_duplicate_precursor_ids():
    data, mapping = two_proteins()
    data = pd.concat([data, data.iloc[:1]])
    with pytest.raises(ValueError, match="must be unique"):
        top_n(data, mapping, pooling="aligned", mask=measured_mask(data.iloc[:-1]))


# --------------------------------------------------------------------------- #
# topN summarisation: missing values                                          #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("pooling", ["mean", "hmean", "gmean"])
def test_linear_pooling_warns_on_missing_values(pooling):
    data, mapping = parallel_protein(LEVELS)
    data.loc["A1", "S2"] = np.nan
    result, _, log = top_n(data, mapping, top_n_peptides=2, pooling=pooling)
    assert "###WARNING### Summarisation with pooling='" + pooling + "'" in log
    assert "in 1 of 6 protein x sample values" in log
    if pooling == "mean":
        # missing value pooled as 0: half of the intensity of A0
        assert result.loc["P1", "S2"] == pytest.approx(20 + PROFILE[1] - 1)
    else:
        assert np.isnan(result.loc["P1", "S2"])


def test_aligned_pooling_handles_missing_values_without_warning():
    data, mapping = parallel_protein(LEVELS)
    data.loc["A1", "S2"] = np.nan
    data.loc[["A0", "A1"], "S4"] = np.nan  # no selected precursor observed in S4
    result, _, log = top_n(data, mapping, top_n_peptides=2, pooling="aligned")
    assert "###WARNING###" not in log
    expected = 19.0 + PROFILE
    expected[3] = np.nan
    np.testing.assert_allclose(result.loc["P1"].to_numpy(), expected)


def test_top_n_on_noisy_dataset_with_missing_values():
    ds = make_dataset(n_precursors=60, missing_rate=0.1)
    result, id_map, log = top_n(ds.data, ds.id_mapping, mask=ds.mask, top_n_peptides=2, pooling="aligned")
    assert result.shape == (20, ds.data.shape[1])
    assert result.index.name == "Protein.Group"
    # exactly 2 precursors used per protein
    assert (id_map.groupby("Protein.Group")["Summarisation"].sum() == 2).all()
    # a protein value is missing only if both selected precursors are missing
    selected = id_map[id_map["Summarisation"] == 1]
    both_missing = ds.data.loc[selected.index].isna().groupby(selected["Protein.Group"].to_numpy()).all()
    pd.testing.assert_frame_equal(result.isna(), both_missing.loc[result.index], check_names=False)


# --------------------------------------------------------------------------- #
# sum                                                                         #
# --------------------------------------------------------------------------- #
def test_precursor_sum_is_log2_of_linear_sum():
    ds = make_parallel_dataset()
    result, log = summ.precursor_sum(ds.data, ds.id_mapping, "")
    assert result.index.name == "Protein.Group"
    pd.testing.assert_frame_equal(result, expected_sum(ds), check_names=False)
    # closed form for parallel precursors
    for protein, levels in ds.levels.groupby(ds.id_mapping["Protein.Group"].to_numpy()):
        np.testing.assert_allclose(result.loc[protein],
                                   np.log2((2.0 ** levels).sum()) + ds.profiles.loc[protein])
    assert "Precursors summarized to Protein.Group as sum of precursor intensities" in log


def test_precursor_sum_single_precursor_and_missing_values():
    ds = make_parallel_dataset(precursors_per_protein=(2, 1))
    data = ds.data.copy()
    data.iloc[0, 0] = np.nan          # one of two precursors missing: sum of the other
    data.iloc[0:2, 1] = np.nan        # all precursors missing: missing
    data_copy = data.copy()
    result, _ = summ.precursor_sum(data, ds.id_mapping, "")
    assert result.loc["P00000", "S01"] == pytest.approx(data.iloc[1, 0])
    assert np.isnan(result.loc["P00000", "S02"])
    # protein with a single precursor equals the precursor
    np.testing.assert_allclose(result.loc["P00001"], data.iloc[2])
    pd.testing.assert_frame_equal(data, data_copy)


def test_precursor_sum_uses_protein_col():
    ds = make_parallel_dataset()
    result, log = summ.precursor_sum(ds.data, ds.id_mapping, "", protein_col="Genes")
    assert result.index.name == "Genes"
    pd.testing.assert_frame_equal(result, expected_sum(ds, "Genes"), check_names=False)
    assert "Precursors summarized to Genes" in log


def test_precursor_sum_unknown_precursor_raises():
    ds = make_parallel_dataset()
    with pytest.raises(KeyError):
        summ.precursor_sum(ds.data, ds.id_mapping.iloc[1:], "")

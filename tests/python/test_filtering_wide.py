"""
Unit tests for modules_python/module_filtering_wide.py (functions only, no main()).

Data: the hand-made 8 precursors x 6 samples set of synthetic_filtering_wide
(the docstring there shows which values are missing), so every filter has an
exactly known result. Data orientation as in the module: precursors x samples.
"""
import numpy as np
import pandas as pd
import pytest
import scipy.stats as stats

import module_filtering_wide as fw
from synthetic import MASK_DESCRIPTION
from synthetic_filtering_wide import PRECURSORS, SAMPLES, make_filtering_dataset


@pytest.fixture
def ds():
    return make_filtering_dataset()


def without(ids, removed):
    """ids in their original order, without the removed ones."""
    return [i for i in ids if i not in removed]


def assert_values_unchanged(result, data):
    """Filtering only removes rows/columns, the remaining values are untouched."""
    pd.testing.assert_frame_equal(result, data.loc[result.index, result.columns])


# --------------------------------------------------------------------------- #
# missingness statistics                                                      #
# --------------------------------------------------------------------------- #
def test_condition_on_detection_proportion_known_values(ds):
    per_sample = fw.condition_on_detection_proportion(ds.data)
    expected = pd.Series([12.5, 25, 37.5, 25, 12.5, 75], index=SAMPLES)
    pd.testing.assert_series_equal(per_sample.sort_index(), expected, check_names=False)
    # sorted ascending
    assert list(per_sample) == sorted(per_sample)

    per_precursor = fw.condition_on_detection_proportion(ds.data.T)
    expected = pd.Series(np.array([1, 1, 3, 0, 2, 1, 5, 2]) / 6 * 100, index=PRECURSORS)
    pd.testing.assert_series_equal(per_precursor[PRECURSORS], expected, check_names=False)


def test_calculate_optimum_threshold_parametric_and_non_parametric(ds):
    missingness, bound = fw.calculate_optimum_threshold(ds.data, alpha=0.95)
    values = np.array([12.5, 25, 37.5, 25, 12.5, 75])
    assert bound == pytest.approx(values.mean() + stats.norm.ppf(0.95) * values.std(ddof=1))

    _, bound = fw.calculate_optimum_threshold(ds.data.T, alpha=0.95, statistics="non-parametric")
    assert bound == pytest.approx(np.quantile(np.array([1, 1, 3, 0, 2, 1, 5, 2]) / 6 * 100, 0.95))


# --------------------------------------------------------------------------- #
# sample missingness                                                          #
# --------------------------------------------------------------------------- #
def test_sample_missingness_user_threshold(ds):
    result, log = fw.filter_samples_by_detection_proportion(ds.data, sample_thresh=0.5)
    # S06 (75 % missing) removed; PEPEK2 was only measured in S06 -> all missing -> removed
    assert list(result.columns) == without(SAMPLES, ["S06"])
    assert list(result.index) == without(PRECURSORS, ["PEPEK2"])
    assert_values_unchanged(result, ds.data)
    assert "user-defined thresholding at 50.00% missingness" in log
    assert "###ERROR###" not in log


def test_sample_missingness_threshold_is_strict(ds):
    # missingness must be < threshold: S02 / S04 at exactly 25 % are removed
    result, _ = fw.filter_samples_by_detection_proportion(ds.data, sample_thresh=0.25)
    assert list(result.columns) == ["S01", "S05"]
    assert list(result.index) == without(PRECURSORS, ["PEPEK2"])


def test_sample_missingness_automated_threshold(ds):
    # mean + z(0.95) * sd of [12.5, 25, 37.5, 25, 12.5, 75] = 69.7 % -> only S06 removed
    result, log = fw.filter_samples_by_detection_proportion(ds.data, sample_thresh=None, sample_alpha=0.95)
    assert list(result.columns) == without(SAMPLES, ["S06"])
    assert "automated thresholding 69.72% missingness" in log


@pytest.mark.parametrize("kwargs, message", [
    ({"sample_thresh": 1.5}, "Invalid value for sample_thresh"),
    ({"sample_thresh": "0.5"}, "Invalid type for sample_thresh"),
    ({"sample_thresh": None, "sample_alpha": 2}, "Invalid value for sample_alpha"),
    ({"sample_thresh": None, "sample_alpha": "x"}, "Invalid type for sample_alpha"),
])
def test_sample_missingness_invalid_parameters_return_unfiltered_with_error(ds, kwargs, message):
    result, log = fw.filter_samples_by_detection_proportion(ds.data, **kwargs)
    assert "###ERROR###" in log and message in log
    pd.testing.assert_frame_equal(result, ds.data)


# --------------------------------------------------------------------------- #
# precursor missingness                                                       #
# --------------------------------------------------------------------------- #
def test_precursor_missingness_user_threshold(ds):
    result, log = fw.filter_precursors_by_detection_proportion(ds.data, precursor_thresh=0.4)
    # PEPBK2 (50 %) and PEPEK2 (83 %) removed, 33 % kept; samples untouched
    assert list(result.index) == without(PRECURSORS, ["PEPBK2", "PEPEK2"])
    assert list(result.columns) == SAMPLES
    assert_values_unchanged(result, ds.data)
    assert "user-defined thresholding at 40.00% missingness" in log


def test_precursor_missingness_automated_threshold(ds):
    # 95 % quantile of precursor missingness = 71.7 % -> only PEPEK2 (83 %) removed
    result, log = fw.filter_precursors_by_detection_proportion(ds.data, precursor_thresh=None, precursor_alpha=0.95)
    assert list(result.index) == without(PRECURSORS, ["PEPEK2"])
    assert "automated thresholding 71.67% missingness" in log


def test_precursor_missingness_per_protein_recovers_precursor(ds):
    # global 45 %: PEPBK2 (50 %) and PEPEK2 (83 %) above. PEPBK2 is counted only in samples with
    # another P1 precursor measured (S01-S05): 2/5 = 40 % < 45 % -> recovered.
    # PEPEK2 is counted where PEPFK2 is measured (S01,S02,S03,S05): 100 % -> not recovered.
    result, log = fw.filter_precursors_by_detection_proportion(
        ds.data, id_mapping_df=ds.id_mapping, precursor_thresh=0.45, filter_per_protein=True, min_precursors=3)
    assert list(result.index) == without(PRECURSORS, ["PEPEK2"])
    assert "1 precursors of 1 proteins recovered" in log

    # same with min_precursors 1 and 2 (the precursor itself never counts)
    for n in (1, 2):
        r, _ = fw.filter_precursors_by_detection_proportion(
            ds.data, id_mapping_df=ds.id_mapping, precursor_thresh=0.45, filter_per_protein=True, min_precursors=n)
        assert list(r.index) == list(result.index)


def test_precursor_missingness_per_protein_min_precursors_blocks_recovery(ds):
    # P1 has 3 precursors < 4 -> not eligible, PEPBK2 stays removed (same as global filtering)
    result, _ = fw.filter_precursors_by_detection_proportion(
        ds.data, id_mapping_df=ds.id_mapping, precursor_thresh=0.45, filter_per_protein=True, min_precursors=4)
    assert list(result.index) == without(PRECURSORS, ["PEPBK2", "PEPEK2"])


def test_precursor_missingness_per_protein_exact_result_low_threshold(ds):
    # global 10 %: only PEPCK2 kept. Recovered: PEPAK2/PEPAK3 (0 % where another P1 precursor is
    # measured). Not recovered: PEPBK2 40 %, PEPCK3 33 %, P4 100 %, PEPDK2 (single-precursor protein).
    result, _ = fw.filter_precursors_by_detection_proportion(
        ds.data, id_mapping_df=ds.id_mapping, precursor_thresh=0.1, filter_per_protein=True)
    assert list(result.index) == ["PEPAK2", "PEPAK3", "PEPCK2"]


@pytest.mark.parametrize("kwargs, message", [
    ({"precursor_thresh": -0.1}, "Invalid value for precursor_thresh"),
    ({"precursor_thresh": "0.4"}, "Invalid type for precursor_thresh"),
    ({"precursor_thresh": None, "precursor_alpha": 1.5}, "Invalid value for precursor_alpha"),
    ({"precursor_thresh": 0.4, "filter_per_protein": True, "min_precursors": 0}, "Invalid value for min_precursors"),
    ({"precursor_thresh": 0.4, "filter_per_protein": True, "min_precursors": 2.5}, "Invalid value for min_precursors"),
])
def test_precursor_missingness_invalid_parameters_return_unfiltered_with_error(ds, kwargs, message):
    result, log = fw.filter_precursors_by_detection_proportion(ds.data, id_mapping_df=ds.id_mapping, **kwargs)
    assert "###ERROR###" in log and message in log
    pd.testing.assert_frame_equal(result, ds.data)


def test_precursor_missingness_per_protein_without_id_mapping_returns_error(ds):
    result, log = fw.filter_precursors_by_detection_proportion(
        ds.data, id_mapping_df=None, precursor_thresh=0.4, filter_per_protein=True)
    assert "###ERROR###" in log
    pd.testing.assert_frame_equal(result, ds.data)


# --------------------------------------------------------------------------- #
# minimum peptides / precursors per protein                                   #
# --------------------------------------------------------------------------- #
def test_min_peptides_per_protein(ds):
    # peptides: P1 2, P2 1, P3 1, P4 2 -> P2 and P3 removed
    result, log = fw.filter_proteins_by_id_count(ds.data, ds.id_mapping, min_ids=2, id_col="Peptide.Id")
    assert list(result.index) == without(PRECURSORS, ["PEPCK2", "PEPCK3", "PEPDK2"])
    assert list(result.columns) == SAMPLES
    assert_values_unchanged(result, ds.data)
    assert "Filtered out 3 precursors (kept 5 out of 8)" in log
    assert "Filtered out 2 proteins (kept 2 out of 4)" in log


@pytest.mark.parametrize("min_ids, removed", [
    (1, []),
    (2, ["PEPDK2"]),
    (3, ["PEPCK2", "PEPCK3", "PEPDK2", "PEPEK2", "PEPFK2"]),
])
def test_min_precursors_per_protein(ds, min_ids, removed):
    # precursors: P1 3, P2 2, P3 1, P4 2
    result, _ = fw.filter_proteins_by_id_count(ds.data, ds.id_mapping, min_ids=min_ids, id_col="Precursor.Id")
    assert list(result.index) == without(PRECURSORS, removed)


def test_min_ids_counts_only_precursors_in_data(ds):
    # without PEPBK2 in the data, P1 has only 1 peptide left -> removed with min 2 peptides
    data = ds.data.drop(index="PEPBK2")
    result, _ = fw.filter_proteins_by_id_count(data, ds.id_mapping, min_ids=2, id_col="Peptide.Id")
    assert list(result.index) == ["PEPEK2", "PEPFK2"]


# --------------------------------------------------------------------------- #
# exclusion list                                                              #
# --------------------------------------------------------------------------- #
def test_exclusion_list_removes_precursors_of_listed_ids(ds):
    result, log = fw.filter_precursors_by_exclusionlist(ds.data, ds.id_mapping, "Protein.Group", ["P2", "NOTINDATA"])
    assert list(result.index) == without(PRECURSORS, ["PEPCK2", "PEPCK3"])
    assert list(result.columns) == SAMPLES
    assert "1 Protein.Group out of 2 in exclusion list filtered" in log


def test_exclusion_list_on_precursor_ids(ds):
    result, _ = fw.filter_precursors_by_exclusionlist(ds.data, ds.id_mapping, "Precursor.Id", ["PEPFK2", "PEPAK2"])
    assert list(result.index) == without(PRECURSORS, ["PEPAK2", "PEPFK2"])


# --------------------------------------------------------------------------- #
# precursor labels                                                            #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("label, regex, removed", [
    ("^PEPA", True, ["PEPAK2", "PEPAK3"]),
    ("K3", False, ["PEPAK3", "PEPCK3"]),
    ("K.", False, []),            # literal: no precursor contains "K."
    ("K.", True, PRECURSORS),     # regex: every precursor matches
])
def test_filter_precursors_by_peptide_labels(ds, label, regex, removed):
    result, log = fw.filter_precursors_by_peptide_labels(ds.data, remove_label=label, regex=regex)
    assert list(result.index) == without(PRECURSORS, removed)
    if removed:
        assert f"{len(removed)} precursors excluded" in log
    else:
        assert "No precursors excluded" in log


@pytest.mark.parametrize("label", [None, ""])
def test_filter_precursors_by_peptide_labels_empty_label_warns(ds, label):
    result, log = fw.filter_precursors_by_peptide_labels(ds.data, remove_label=label)
    assert "###WARNING###" in log
    pd.testing.assert_frame_equal(result, ds.data)


def labelled_set(label):
    ids = [f"PEPAK{label}2", "PEPCK2"]
    data = pd.DataFrame([[1.0, 2.0], [3.0, 4.0]], index=pd.Index(ids, name="Precursor.Id"), columns=["S01", "S02"])
    id_mapping = pd.DataFrame({"Precursor.Id": ids + [f"PEPXK{label}3"], "Protein.Group": ["P1", "P2", "P3"]})
    return data, id_mapping, data.copy()


def test_replace_labelled_precursors_renames_data_mask_and_id_mapping():
    data, id_mapping, mask = labelled_set("-L")
    result, log = fw.replace_labelled_precursors(data, id_mapping, mask, target_label="-L", replace_label="")
    assert list(result.index) == ["PEPAK2", "PEPCK2"]
    assert list(mask.index) == ["PEPAK2", "PEPCK2"]       # renamed in place
    assert list(id_mapping["Precursor.Id"]) == ["PEPAK2", "PEPCK2", "PEPXK3"]
    assert "2 precursors replaced" in log
    assert "1 precursors were present in the data matrix" in log
    np.testing.assert_array_equal(result.to_numpy(), [[1.0, 2.0], [3.0, 4.0]])


def test_replace_labelled_precursors_is_literal():
    data, id_mapping, mask = labelled_set("(SILAC-K-L)")
    result, _ = fw.replace_labelled_precursors(data, id_mapping, mask, target_label="(SILAC-K-L)", replace_label="")
    assert list(result.index) == ["PEPAK2", "PEPCK2"]


@pytest.mark.parametrize("target, replace", [(None, "K"), ("", "K"), ("-L", None)])
def test_replace_labelled_precursors_missing_labels_warn(target, replace):
    data, id_mapping, mask = labelled_set("-L")
    result, log = fw.replace_labelled_precursors(data, id_mapping, mask, target_label=target, replace_label=replace)
    assert "###WARNING###" in log
    assert list(result.index) == ["PEPAK-L2", "PEPCK2"]


# --------------------------------------------------------------------------- #
# samples by metadata                                                         #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("column, op, value, removed_samples, removed_precursors", [
    ("Corrupted", "!=", "True", ["S03"], []),
    ("Corrupted", "!=", "1", ["S03"], []),
    ("Corrupted", "==", "False", ["S03"], []),
    ("Batch", "!=", "2", ["S04", "S05", "S06"], ["PEPEK2"]),   # PEPEK2 only measured in S06
    ("Batch", "<=", "1", ["S04", "S05", "S06"], ["PEPEK2"]),
    ("Batch", ">", "1", ["S01", "S02", "S03"], []),
    ("Note", "!=", "None", ["S02"], []),                       # remove samples with missing Note
    ("Note", "==", "None", without(SAMPLES, ["S02"]), ["PEPBK2", "PEPEK2"]),
    ("Sample.Type", "==", "QC", ["S02", "S03", "S05", "S06"], ["PEPEK2"]),
])
def test_filter_samples_based_on_metadata(ds, column, op, value, removed_samples, removed_precursors):
    result, log = fw.filter_samples_based_on_metadata(ds.data, ds.metadata, index_column="Sample.Name",
                                                      key_column=column, key_operator=op, key_value=value)
    assert "###" not in log, log
    assert list(result.columns) == without(SAMPLES, removed_samples)
    assert list(result.index) == without(PRECURSORS, removed_precursors)
    assert_values_unchanged(result, ds.data)


def test_filter_samples_based_on_metadata_missing_key_column_warns(ds):
    result, log = fw.filter_samples_based_on_metadata(ds.data, ds.metadata, index_column="Sample.Name",
                                                      key_column="NotAColumn", key_operator="!=", key_value="1")
    assert "###WARNING###" in log
    pd.testing.assert_frame_equal(result, ds.data)


def test_filter_samples_based_on_metadata_invalid_operator_errors(ds):
    result, log = fw.filter_samples_based_on_metadata(ds.data, ds.metadata, index_column="Sample.Name",
                                                      key_column="Batch", key_operator="=~", key_value="1")
    assert "###ERROR###" in log
    pd.testing.assert_frame_equal(result, ds.data)


def test_filter_samples_based_on_metadata_none_with_other_operator_warns(ds):
    result, log = fw.filter_samples_based_on_metadata(ds.data, ds.metadata, index_column="Sample.Name",
                                                      key_column="Note", key_operator=">", key_value="None")
    assert "###WARNING###" in log
    pd.testing.assert_frame_equal(result, ds.data)


# --------------------------------------------------------------------------- #
# precursors by id_mapping metadata                                           #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("column, op, value, removed", [
    ("Proteotypic", "==", "1", ["PEPDK2"]),
    ("Proteotypic", "!=", "0", ["PEPDK2"]),
    ("Charge", "<", "3", ["PEPAK3", "PEPCK3"]),
    ("Protein.Group", "!=", "P4", ["PEPEK2", "PEPFK2"]),
])
def test_filter_precursors_by_metadata(ds, column, op, value, removed):
    result, log = fw.filter_precursors_by_metadata(ds.data.copy(), ds.id_mapping, filter_col=column,
                                                   filter_value=value, filter_operator=op)
    assert "###" not in log, log
    assert list(result.index) == without(PRECURSORS, removed)
    assert list(result.columns) == SAMPLES
    assert_values_unchanged(result, ds.data)


def test_filter_precursors_by_metadata_drops_samples_left_empty(ds):
    # keep only PEPEK2 (measured only in S06) -> S01..S05 have no values left and are removed
    result, _ = fw.filter_precursors_by_metadata(ds.data.copy(), ds.id_mapping, filter_col="Stripped.Sequence",
                                                 filter_value="PEPEK", filter_operator="==")
    assert list(result.index) == ["PEPEK2"]
    assert list(result.columns) == ["S06"]


def test_filter_precursors_by_metadata_removes_missing_values(ds):
    result, _ = fw.filter_precursors_by_metadata(ds.data.copy(), ds.id_mapping, filter_col="Genes",
                                                 filter_value="None", filter_operator="!=")
    assert list(result.index) == without(PRECURSORS, ["PEPBK2"])


def test_filter_precursors_by_metadata_keeps_only_missing_values(ds):
    result, log = fw.filter_precursors_by_metadata(ds.data.copy(), ds.id_mapping, filter_col="Genes",
                                                   filter_value="None", filter_operator="==")
    assert "###" not in log, log
    assert list(result.index) == ["PEPBK2"]


def test_filter_precursors_by_metadata_none_with_other_operator_warns(ds):
    result, log = fw.filter_precursors_by_metadata(ds.data, ds.id_mapping, filter_col="Genes",
                                                   filter_value="None", filter_operator=">")
    assert "###WARNING###" in log
    pd.testing.assert_frame_equal(result, ds.data)


def test_filter_precursors_by_metadata_does_not_modify_input(ds):
    data = ds.data.copy()
    result, _ = fw.filter_precursors_by_metadata(data, ds.id_mapping, filter_col="Proteotypic",
                                                 filter_value="1", filter_operator="==")
    assert "PEPDK2" not in result.index
    pd.testing.assert_frame_equal(data, ds.data)


@pytest.mark.parametrize("call", [
    lambda d: fw.filter_samples_based_on_metadata(d.data, None, index_column="Sample.Name",
                                                  key_column="Batch", key_operator="!=", key_value="2"),
    lambda d: fw.filter_precursors_by_metadata(d.data, None, filter_col="Proteotypic", filter_value="1"),
], ids=["samples_by_metadata", "precursors_by_metadata"])
def test_metadata_not_a_dataframe_returns_error(ds, call):
    result, log = call(ds)
    assert "###ERROR###" in log and "not a dataframe" in log
    pd.testing.assert_frame_equal(result, ds.data)


# --------------------------------------------------------------------------- #
# error handling of missing columns (shared pattern: log ###ERROR###, return unfiltered)
# --------------------------------------------------------------------------- #
MISSING_COLUMN_CALLS = [
    pytest.param(lambda d: fw.filter_samples_based_on_metadata(d.data, d.metadata, index_column="NotAColumn",
                                                               key_column="Batch", key_operator="!=", key_value="2"),
                 id="samples_by_metadata-index_column"),
    pytest.param(lambda d: fw.filter_precursors_by_exclusionlist(d.data, d.id_mapping, "NotAColumn", ["P1"]),
                 id="exclusionlist-id_col"),
    pytest.param(lambda d: fw.filter_proteins_by_id_count(d.data, d.id_mapping, min_ids=2, id_col="NotAColumn"),
                 id="id_count-id_col"),
    pytest.param(lambda d: fw.filter_precursors_by_metadata(d.data.copy(), d.id_mapping, filter_col="NotAColumn",
                                                            filter_value="1"),
                 id="precursors_by_metadata-filter_col"),
]


@pytest.mark.parametrize("call", MISSING_COLUMN_CALLS)
def test_missing_column_returns_unfiltered_data_with_error(ds, call):
    result, log = call(ds)
    assert "###ERROR###" in log
    pd.testing.assert_frame_equal(result, ds.data)


# --------------------------------------------------------------------------- #
# update_mask                                                                 #
# --------------------------------------------------------------------------- #
def mask_with_imputed(ds):
    mask = ds.mask.copy()
    mask.loc["PEPBK2", "S02"] = 0.99   # an imputed value must keep its code
    return mask


def test_update_mask_samples_new_method_gets_next_code(ds):
    mask = mask_with_imputed(ds)
    description = MASK_DESCRIPTION.copy()          # highest code 22
    kept = ds.data.drop(columns=["S02", "S06"])
    new_mask, new_description, flags = fw.update_mask(kept, "samples", "my filter", mask.copy(), description,
                                                      pre_method_columns=ds.data.columns, pre_method_rows=ds.data.index)
    assert list(flags) == ["S02", "S06"]
    assert new_description.loc["my filter", "value"] == 23
    # in removed samples only "measured and kept" (1.0) becomes 23; 0 and 0.99 stay
    expected = mask.copy()
    expected[["S02", "S06"]] = expected[["S02", "S06"]].replace(1.0, 23.0)
    pd.testing.assert_frame_equal(new_mask, expected, check_dtype=False)
    assert new_mask.loc["PEPBK2", "S02"] == 0.99
    assert new_mask.loc["PEPEK2", "S02"] == 0.0
    assert new_mask.shape == ds.mask.shape


def test_update_mask_precursors_reuses_existing_code(ds):
    description = ds.mask_description.copy()       # contains "precursor missingness" = 18
    kept = ds.data.drop(index=["PEPBK2", "PEPEK2"])
    new_mask, new_description, flags = fw.update_mask(kept, "precursors", "precursor missingness", ds.mask.copy(),
                                                      description, pre_method_columns=ds.data.columns,
                                                      pre_method_rows=ds.data.index)
    assert list(flags) == ["PEPBK2", "PEPEK2"]
    pd.testing.assert_frame_equal(new_description, ds.mask_description)   # no new entry
    expected = ds.mask.copy()
    expected.loc[["PEPBK2", "PEPEK2"]] = expected.loc[["PEPBK2", "PEPEK2"]].replace(1.0, 18.0)
    pd.testing.assert_frame_equal(new_mask, expected, check_dtype=False)


def test_update_mask_nothing_removed_adds_code_but_keeps_mask(ds):
    new_mask, new_description, flags = fw.update_mask(ds.data, "precursors", "other filter", ds.mask.copy(),
                                                      MASK_DESCRIPTION.copy(), pre_method_columns=ds.data.columns,
                                                      pre_method_rows=ds.data.index)
    assert flags.empty
    pd.testing.assert_frame_equal(new_mask, ds.mask)
    assert new_description.loc["other filter", "value"] == 23

"""
Unit tests for modules_python/module_filtering_long.py (functions only, no main()).

The module works column-wise on the long-format report (one entry per
precursor x run): every filter writes its mask code into mask_arr for the
rows it removes, create_mask() / long_to_wide_format() turn the arrays into
precursors x samples tables. The report is built in synthetic_filtering_long
(4 runs x 8 precursors, all quality columns passing), failures are planted
per (precursor, run) so the expected codes are known exactly.
"""
import numpy as np
import pandas as pd
import pytest

import module_filtering_long as fl
import synthetic_filtering_long as syn
from synthetic_filtering_long import CODE, FILES, PRECURSORS, RUN_SAMPLES, set_value

N_PREC, N_RUNS = len(PRECURSORS), len(FILES)


@pytest.fixture
def report():
    return syn.make_report()


def write(report, tmp_path, name="report.tsv"):
    fp = tmp_path / name
    if name.endswith(".parquet"):
        report.to_parquet(fp, index=False)
    else:
        report.to_csv(fp, sep="\t", index=False)
    return str(fp)


def factorize(fp, report_like=None):
    """precursor/file codes and labels as main() derives them."""
    files, _ = fl.data_read_column(fp, "File.Name", dtype=str)
    precs, _ = fl.data_read_column(fp, "Precursor.Id", dtype=str)
    file_codes, file_labels = pd.factorize(files)
    precursor_codes, precursor_labels = pd.factorize(precs)
    return precursor_codes, precursor_labels, file_codes, file_labels


def run_filters(report, tmp_path, values_col="Precursor.Quantity", **params):
    """select_filtering_columns() + filtering() on the written report; returns codes as a
    precursors x runs frame (report order) and the log."""
    fp = write(report, tmp_path)
    ops = fl.select_filtering_columns(syn.default_parameters(**params), values_col=values_col)
    mask_arr = np.ones(len(report), dtype="float32")
    mask_arr, log = fl.filtering(fp, ops, syn.mask_description_like_main(values_col), mask_arr,
                                 values_col=values_col)
    codes = pd.DataFrame({"prec": report["Precursor.Id"], "file": report["File.Name"], "code": mask_arr}) \
        .pivot(index="prec", columns="file", values="code").loc[PRECURSORS, FILES]
    return codes, log


def expected_codes(planted):
    """All entries 1 (kept) except planted {(precursor, run): code}."""
    codes = pd.DataFrame(1.0, index=PRECURSORS, columns=FILES)
    for (i, j), code in planted.items():
        codes.iloc[i, j] = code
    return codes


def assert_codes(codes, planted):
    np.testing.assert_array_equal(codes.to_numpy(), expected_codes(planted).to_numpy())


# --------------------------------------------------------------------------- #
# reading                                                                     #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("name", ["report.tsv", "report.parquet"])
def test_read_input_and_data_read_column_tsv_and_parquet(report, tmp_path, name):
    fp = write(report, tmp_path, name)
    df = fl.read_input(fp, ["Precursor.Id", "Q.Value"])
    assert list(df.columns) == ["Precursor.Id", "Q.Value"]
    assert len(df) == len(report)

    column, log = fl.data_read_column(fp, "Precursor.Quantity", dtype=float)
    assert log == ""
    assert column.shape == (len(report),)
    np.testing.assert_allclose(column, report["Precursor.Quantity"])


def test_data_read_column_invalid_dtype_falls_back_to_string(report, tmp_path):
    fp = write(report, tmp_path)
    column, log = fl.data_read_column(fp, "Genes", dtype=float)
    assert "###WARNING###: dtype not valid. Genes was read-in as string." in log
    assert list(column[:2]) == ["GENE1", "GENE1"]


def test_data_read_column_missing_column_raises(report, tmp_path):
    # filtering() relies on this to skip filters on absent columns
    with pytest.raises(ValueError):
        fl.data_read_column(write(report, tmp_path), "NotAColumn")


# --------------------------------------------------------------------------- #
# filter definitions                                                          #
# --------------------------------------------------------------------------- #
def test_select_filtering_columns_default_parameters():
    ops = fl.select_filtering_columns(syn.default_parameters(), values_col="Precursor.Normalised")
    assert list(ops) == ["filter_proteotypic", "filter_by_qvalue", "filter_by_global_qvalue",
                         "filter_by_lib_qvalue", "filter_by_zero_values"]
    assert ops["filter_proteotypic"] == {"column": "Proteotypic", "operator": "==", "value": 1, "dtype": int}
    assert ops["filter_by_qvalue"] == {"column": "Q.Value", "operator": "<=", "value": 0.01, "dtype": float}
    # zero filter works on the selected values column
    assert ops["filter_by_zero_values"] == {"column": "Precursor.Normalised", "operator": ">",
                                            "value": 0, "dtype": float}


def test_select_filtering_columns_thresholds_and_all_filters():
    params = syn.default_parameters(
        filter_by_gg_qvalue=1, filter_by_pg_qvalue=1, filter_by_global_pg_qvalue=1, filter_by_p_qvalue=1,
        filter_by_lib_pg_qvalue=1, filter_by_PEP=1, filter_by_MScorr=1, filter_by_evidence=1,
        qvalue_thresh=0.05, lib_qvalue_thresh=0.02, pep_thresh=0.3, MScorr_thresh=0.7, evidence_thresh=1.5)
    ops = fl.select_filtering_columns(params)
    columns = {key: (op["column"], op["operator"], op["value"]) for key, op in ops.items()}
    assert columns == {
        "filter_proteotypic": ("Proteotypic", "==", 1),
        "filter_by_qvalue": ("Q.Value", "<=", 0.05),
        "filter_by_global_qvalue": ("Global.Q.Value", "<=", 0.05),
        "filter_by_gg_qvalue": ("GG.Q.Value", "<=", 0.05),
        "filter_by_pg_qvalue": ("PG.Q.Value", "<=", 0.05),
        "filter_by_global_pg_qvalue": ("Global.PG.Q.Value", "<=", 0.05),
        "filter_by_p_qvalue": ("Protein.Q.Value", "<=", 0.05),
        "filter_by_lib_qvalue": ("Lib.Q.Value", "<=", 0.02),
        "filter_by_lib_pg_qvalue": ("Lib.PG.Q.Value", "<=", 0.02),
        "filter_by_PEP": ("PEP", "<=", 0.3),
        "filter_by_MScorr": ("Ms1.Profile.Corr", ">=", 0.7),
        "filter_by_evidence": ("Mass.Evidence", ">=", 1.5),
        "filter_by_zero_values": ("Precursor.Quantity", ">", 0),
    }


def test_select_filtering_columns_combined_switches_on_both_single_filters():
    ops = fl.select_filtering_columns(syn.default_parameters(filter_by_MScorr_evidence_combined=1))
    assert {"filter_by_MScorr", "filter_by_evidence", "filter_by_MScorr_evidence_combined"} <= set(ops)
    assert ops["filter_by_MScorr_evidence_combined"]["value"] == 0.9


def test_select_filtering_columns_without_zero_filter():
    ops = fl.select_filtering_columns(syn.default_parameters(filter_by_zero_values=0))
    assert ops is not None
    assert "filter_by_zero_values" not in ops
    assert "filter_by_qvalue" in ops


def test_select_custom_filtering_columns_adds_filters_and_codes():
    description = syn.mask_description_like_main()
    ops, new_description, log = fl.select_custom_filtering_columns(
        "Precursor.Charge; RT", "<=;>", "2;5", "int;float",
        mask_description_df=description, filtering_operation_dict={})
    assert log == ""
    assert ops["filter_by_Precursor.Charge"] == {"column": "Precursor.Charge", "operator": "<=",
                                                 "value": "2", "dtype": "int"}
    assert ops["filter_by_RT"]["column"] == "RT"  # key and column are stripped
    assert "filter_by_ RT" not in ops
    # Precursor.Charge already has a code (16); a new column gets a new code after the defaults
    values = new_description["value"]
    assert values["Precursor.Charge"] == 16
    assert values["RT"] == len(description) + 1
    assert len(new_description) == len(description) + 1
    # same form as the input (index "filter", float32, sorted); the input is not modified
    assert new_description.index.name == "filter" and new_description["value"].dtype == np.float32
    assert new_description["value"].is_monotonic_increasing
    assert "RT" not in description.index


def test_select_custom_filtering_columns_adds_to_given_dict():
    ops = {"filter_by_qvalue": {"column": "Q.Value"}}
    ops, _, _ = fl.select_custom_filtering_columns("Genes", "!=", "GENE2", "str", filtering_operation_dict=ops)
    assert list(ops) == ["filter_by_qvalue", "filter_by_Genes"]


def test_select_custom_filtering_columns_mismatching_lengths_reports_error():
    result = fl.select_custom_filtering_columns("Q.Value;PEP", "<=", "0.01;0.1", "float;float",
                                                filtering_operation_dict={})
    assert result is not None
    assert "###ERROR###: length of filters" in result[2]
    assert "ms_filter_columns: 2, ms_filter_operators: 1" in result[2]


def test_select_custom_filtering_columns_default_dict_not_shared():
    first, _, _ = fl.select_custom_filtering_columns("Q.Value", "<=", "0.01", "float")
    second, _, _ = fl.select_custom_filtering_columns("PEP", "<=", "0.1", "float")
    assert list(first) == ["filter_by_Q.Value"]
    assert list(second) == ["filter_by_PEP"]


# --------------------------------------------------------------------------- #
# filtering: one planted failure per filter -> known mask codes               #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("switch, column, bad, code", [
    ("filter_by_qvalue", "Q.Value", 0.02, "Q.Value"),
    ("filter_by_global_qvalue", "Global.Q.Value", 0.5, "Global.Q.Value"),
    ("filter_by_gg_qvalue", "GG.Q.Value", 0.5, "GG.Q.Value"),
    ("filter_by_pg_qvalue", "PG.Q.Value", 0.5, "PG.Q.Value"),
    ("filter_by_p_qvalue", "Protein.Q.Value", 0.5, "Protein.Q.Value"),
    ("filter_by_global_pg_qvalue", "Global.PG.Q.Value", 0.5, "Global.PG.Q.Value"),
    ("filter_by_lib_qvalue", "Lib.Q.Value", 0.5, "Lib.Q.Value"),
    ("filter_by_lib_pg_qvalue", "Lib.PG.Q.Value", 0.5, "Lib.PG.Q.Value"),
    ("filter_by_PEP", "PEP", 0.9, "PEP"),
    ("filter_by_MScorr", "Ms1.Profile.Corr", 0.1, "Ms1.Profile.Corr"),
    ("filter_by_evidence", "Mass.Evidence", 0.5, "Mass.Evidence"),
    ("filter_proteotypic", "Proteotypic", 0, "Proteotypic"),
    ("filter_by_zero_values", "Precursor.Quantity", 0.0, "Zero"),
])
def test_single_filter_removes_planted_entries(report, tmp_path, switch, column, bad, code):
    # only the filter under test is switched on
    off = {k: 0 for k in ["filter_proteotypic", "filter_by_qvalue", "filter_by_global_qvalue",
                          "filter_by_lib_qvalue"]}
    set_value(report, 2, 1, column, bad)
    set_value(report, 5, 3, column, bad)
    codes, log = run_filters(report, tmp_path, **{**off, switch: 1})
    assert_codes(codes, {(2, 1): CODE[code], (5, 3): CODE[code]})
    assert "###WARNING###" not in log
    assert "Filtering completed. 2(6.25%) Peptides were excluded" in log


def test_qvalue_threshold_is_inclusive(report, tmp_path):
    set_value(report, 0, 0, "Q.Value", 0.01)    # == threshold: kept (documented)
    set_value(report, 1, 0, "Q.Value", 0.0101)  # above: removed
    codes, _ = run_filters(report, tmp_path)
    assert_codes(codes, {(1, 0): CODE["Q.Value"]})


def test_ms1corr_and_evidence_thresholds_are_inclusive(report, tmp_path):
    set_value(report, 0, 0, "Ms1.Profile.Corr", 0.5)
    set_value(report, 1, 0, "Ms1.Profile.Corr", 0.49)
    set_value(report, 2, 0, "Mass.Evidence", 1.0)
    set_value(report, 3, 0, "Mass.Evidence", 0.99)
    codes, _ = run_filters(report, tmp_path, filter_by_MScorr=1, filter_by_evidence=1)
    assert_codes(codes, {(1, 0): CODE["Ms1.Profile.Corr"], (3, 0): CODE["Mass.Evidence"]})


def test_default_filters_combined_and_overlap_takes_last_filter(report, tmp_path):
    set_value(report, 0, 0, "Proteotypic", 0)
    set_value(report, 1, 1, "Q.Value", 0.5)
    set_value(report, 2, 2, "Lib.Q.Value", 0.5)
    set_value(report, 3, 3, "Precursor.Quantity", 0)
    # fails proteotypic and q-value: the later filter (q-value) writes its code
    set_value(report, 4, 0, "Proteotypic", 0)
    set_value(report, 4, 0, "Q.Value", 0.5)
    for j in range(N_RUNS):  # one precursor removed in every run
        set_value(report, 7, j, "Global.Q.Value", 0.5)
    codes, log = run_filters(report, tmp_path)
    planted = {(0, 0): CODE["Proteotypic"], (1, 1): CODE["Q.Value"], (2, 2): CODE["Lib.Q.Value"],
               (3, 3): CODE["Zero"], (4, 0): CODE["Q.Value"]}
    planted.update({(7, j): CODE["Global.Q.Value"] for j in range(N_RUNS)})
    assert_codes(codes, planted)
    # tracker table: remaining entries after the last filter
    assert "filter_by_zero_values" in log
    assert f"Filtering completed. {len(planted)}(" in log


def test_filter_on_missing_column_is_skipped_with_warning(report, tmp_path):
    report = report.drop(columns=["Global.Q.Value"])
    set_value(report, 0, 0, "Q.Value", 0.5)
    codes, log = run_filters(report, tmp_path)
    assert_codes(codes, {(0, 0): CODE["Q.Value"]})
    assert "###WARNING###: Global.Q.Value not in input_df, filter skipped" in log


def test_ms1corr_evidence_combined_filter(report, tmp_path):
    # corr + 0.5*evidence = 0.15 (also corr*0.5*evidence < 0.9): removed by the combined filter only
    set_value(report, 2, 1, "Ms1.Profile.Corr", 0.1)
    set_value(report, 2, 1, "Mass.Evidence", 0.1)
    codes, log = run_filters(report, tmp_path, filter_by_MScorr_evidence_combined=1,
                             MScorr_thresh=0.05, evidence_thresh=0.05)
    assert "###WARNING###" not in log
    assert_codes(codes, {(2, 1): CODE["Ms1.Profile.Corr + Mass.Evidence"]})


def test_custom_charge_filter_uses_precursor_charge_code(report, tmp_path):
    # filter_by_precursorcharge is not implemented in this module; a charge filter is
    # possible as custom filter and gets the "Precursor.Charge" code
    fp = write(report, tmp_path)
    ops, description, log = fl.select_custom_filtering_columns(
        "Precursor.Charge", "<=", "2", "int", mask_description_df=syn.mask_description_like_main(),
        filtering_operation_dict={})
    mask_arr, log = fl.filtering(fp, ops, description, np.ones(len(report), "float32"), "Precursor.Quantity")
    expected = np.where(report["Precursor.Charge"] == 3, CODE["Precursor.Charge"], 1)
    np.testing.assert_array_equal(mask_arr, expected)


def test_custom_string_filter_and_new_code(report, tmp_path):
    fp = write(report, tmp_path)
    ops, description, _ = fl.select_custom_filtering_columns(
        "Genes", "!=", "GENE2", "str", mask_description_df=syn.mask_description_like_main(),
        filtering_operation_dict={})
    mask_arr, log = fl.filtering(fp, ops, description, np.ones(len(report), "float32"), "Precursor.Quantity")
    new_code = description.loc["Genes", "value"]
    assert new_code == 24
    np.testing.assert_array_equal(mask_arr, np.where(report["Genes"] == "GENE2", new_code, 1))


def test_filter_with_uncastable_value_is_skipped_with_warning(report, tmp_path):
    fp = write(report, tmp_path)
    ops, description, _ = fl.select_custom_filtering_columns(
        "Q.Value", "<=", "abc", "float", mask_description_df=syn.mask_description_like_main(),
        filtering_operation_dict={})
    mask_arr, log = fl.filtering(fp, ops, description, np.ones(len(report), "float32"), "Precursor.Quantity")
    assert (mask_arr == 1).all()
    assert "###WARNING###: Filtering failed for Q.Value<=abc" in log


# --------------------------------------------------------------------------- #
# mask, long -> wide                                                          #
# --------------------------------------------------------------------------- #
@pytest.fixture
def filtered(report, tmp_path):
    """Report with planted failures, missing entry (precursor 3, run 3), filtered with defaults."""
    set_value(report, 0, 0, "Q.Value", 0.5)
    set_value(report, 1, 1, "Proteotypic", 0)
    set_value(report, 2, 2, "Precursor.Quantity", 0)
    report = report.drop(index=syn.row_index(report, 3, 3)).reset_index(drop=True)
    fp = write(report, tmp_path)
    ops = fl.select_filtering_columns(syn.default_parameters())
    description = syn.mask_description_like_main()
    mask_arr, _ = fl.filtering(fp, ops, description, np.ones(len(report), "float32"), "Precursor.Quantity")
    return fp, report, mask_arr, description


def test_create_mask_layout_codes_and_cleaned_description(filtered):
    fp, report, mask_arr, description = filtered
    pc, pl, fc, flab = factorize(fp)
    mask_df, new_description, keep = fl.create_mask(mask_arr, description, pc, pl, fc, flab,
                                                     keep_filters=syn.LATER_MODULE_FILTERS)
    mask_df = mask_df.sparse.to_dense()

    assert list(mask_df.index) == PRECURSORS
    assert list(mask_df.columns) == FILES
    expected = expected_codes({(0, 0): CODE["Q.Value"], (1, 1): CODE["Proteotypic"],
                               (2, 2): CODE["Zero"], (3, 3): CODE["not measured"]})
    np.testing.assert_array_equal(mask_df.to_numpy(), expected.to_numpy())
    # keep array: True exactly for code 1
    np.testing.assert_array_equal(keep, mask_arr == 1)
    # kept: not measured / measured and kept, filters used in the mask, filters of later modules;
    # dropped: every other filter of this module (incl. Precursor.Charge)
    assert set(new_description.index) == {"not measured", "measured and kept", "Proteotypic", "Q.Value",
                                          "Zero Precursor.Quantity"} | set(syn.LATER_MODULE_FILTERS)
    assert "Lib.Q.Value" not in new_description.index
    assert new_description.index.name == "filter"
    # input description is not modified
    assert "Lib.Q.Value" in description.index


def test_long_to_wide_format_values_columns_and_missing(filtered):
    fp, report, mask_arr, description = filtered
    pc, pl, fc, flab = factorize(fp)
    keep = mask_arr == 1
    wide = fl.long_to_wide_format(keep, pc, pl, fc, flab, syn.make_metadata(), data_fp=fp,
                                  values_col="Precursor.Quantity").sparse.to_dense()
    # columns renamed to sample names and sorted
    assert list(wide.columns) == sorted(RUN_SAMPLES)
    assert list(wide.index) == PRECURSORS
    for i in range(N_PREC):
        for j, sample in enumerate(RUN_SAMPLES):
            value = wide.loc[PRECURSORS[i], sample]
            if (i, j) in [(0, 0), (1, 1), (2, 2)]:
                assert np.isnan(value), (i, j)  # filtered -> NaN
            elif (i, j) == (3, 3):
                assert not value > 0, value     # never measured: no value
            else:
                assert value == pytest.approx(2 ** syn.expected_log2(i, j)), (i, j)


def test_long_to_wide_format_values_column_and_zero_replacement(report, tmp_path):
    set_value(report, 0, 0, "Precursor.Normalised", 0)
    fp = write(report, tmp_path)
    pc, pl, fc, flab = factorize(fp)
    keep = np.ones(len(report), bool)
    wide = fl.long_to_wide_format(keep, pc, pl, fc, flab, syn.make_metadata(), data_fp=fp,
                                  values_col="Precursor.Normalised").sparse.to_dense()
    assert np.isnan(wide.loc[PRECURSORS[0], RUN_SAMPLES[0]])  # zero -> NaN
    assert wide.loc[PRECURSORS[1], RUN_SAMPLES[0]] == pytest.approx(2 * 2 ** syn.expected_log2(1, 0))
    # without replacement the zero stays
    wide = fl.long_to_wide_format(keep, pc, pl, fc, flab, syn.make_metadata(), data_fp=fp,
                                  values_col="Precursor.Normalised", replace_zeroes=False).sparse.to_dense()
    assert wide.loc[PRECURSORS[0], RUN_SAMPLES[0]] == 0


def test_long_to_wide_format_without_renaming(report, tmp_path):
    fp = write(report, tmp_path)
    pc, pl, fc, flab = factorize(fp)
    wide = fl.long_to_wide_format(np.ones(len(report), bool), pc, pl, fc, flab, syn.make_metadata(),
                                  data_fp=fp, metadata_filename_col="File.Name",
                                  metadata_sample_col="File.Name")
    assert list(wide.columns) == FILES


def test_long_to_wide_format_with_filter_codes(report, tmp_path):
    # rows without precursor id are removed through filter_codes (as in main)
    report.loc[syn.row_index(report, 0, 0), "Precursor.Id"] = np.nan
    fp = write(report, tmp_path)
    pc, pl, fc, flab = factorize(fp)
    assert (pc == -1).sum() == 1
    filter_codes = pc != -1
    wide = fl.long_to_wide_format(np.ones(filter_codes.sum(), bool), pc[filter_codes], pl, fc[filter_codes],
                                  flab, syn.make_metadata(), data_fp=fp, filter_codes=filter_codes)
    wide = wide.sparse.to_dense()
    assert wide.loc[PRECURSORS[0], RUN_SAMPLES[1]] == pytest.approx(2 ** syn.expected_log2(0, 1))
    assert not wide.loc[PRECURSORS[0], RUN_SAMPLES[0]] > 0


# --------------------------------------------------------------------------- #
# id mapping                                                                  #
# --------------------------------------------------------------------------- #
IDS = ["Precursor.Id", "Protein.Group", "Stripped.Sequence", "Genes", "Proteotypic"]


def test_generate_id_mapping_one_row_per_precursor(report, tmp_path):
    fp = write(report, tmp_path)
    pc, *_ = factorize(fp)
    id_mapping, log = fl.generate_id_mapping(fp, IDS, pc)
    assert log == ""
    assert list(id_mapping.columns) == IDS
    assert list(id_mapping["Precursor.Id"]) == PRECURSORS
    assert list(id_mapping["Protein.Group"]) == syn.PROTEINS
    assert list(id_mapping["Stripped.Sequence"]) == [p for p in syn.PEPTIDES for _ in (2, 3)]
    assert list(id_mapping["Genes"]) == syn.GENES


def test_generate_id_mapping_warnings(report, tmp_path):
    # the most frequent precursor maps to two genes -> non-unique warning; absent column skipped
    report = pd.concat([report, report.iloc[[0]].assign(Genes="OTHER", **{"File.Name": "/data/raw/x.raw"})],
                       ignore_index=True)
    fp = write(report, tmp_path)
    pc, *_ = factorize(fp)
    id_mapping, log = fl.generate_id_mapping(fp, IDS + ["NotAColumn"], pc)
    assert "###WARNING###: ID mapping contained non-unique precursor-column combination for column Genes" in log
    assert "###WARNING###: NotAColumn not found in input data. Skipped." in log
    assert id_mapping.loc[0, "Genes"] == "GENE1"  # first entry is used
    assert len(id_mapping) == N_PREC


def test_generate_id_mapping_with_suffix(report, tmp_path):
    report["Channel"] = np.where(np.arange(len(report)) % 2 == 0, "L", "H")
    fp = write(report, tmp_path)
    pc, *_ = factorize(fp)
    id_mapping, _ = fl.generate_id_mapping(fp, IDS, pc, precursor_suffix_col="Channel",
                                           separator="-", exclude="L")
    # precursor 0 is first seen with channel L (excluded), precursor 1 with H
    assert id_mapping.loc[0, "Precursor.Id"] == PRECURSORS[0]
    assert id_mapping.loc[1, "Precursor.Id"] == PRECURSORS[1] + "-H"
    # the suffix is added to the first two id columns (precursor and protein) only
    assert id_mapping.loc[1, "Protein.Group"] == "P1-H"
    assert id_mapping.loc[1, "Stripped.Sequence"] == "AAAPEPK"


def test_create_peptide_ids_strips_trailing_charge():
    assert fl.create_peptide_ids(["AAAPEPK2", "C(UniMod:4)PEPR13", "PEPK"]) == ["AAAPEPK", "C(UniMod:4)PEPR", "PEPK"]


# --------------------------------------------------------------------------- #
# samples / mask description                                                  #
# --------------------------------------------------------------------------- #
def test_exclude_runs_not_in_metadata_drops_extra_samples():
    wide = pd.DataFrame(1.0, index=["a", "b"], columns=["S_a", "S_b", "S_x"])
    result, log = fl.exclude_runs_not_in_metadata(wide, syn.make_metadata(), "Sample.Name")
    assert list(result.columns) == ["S_a", "S_b"]
    assert "###WARNING###: Not all files in input_df are found in metadata. Analysis performed only on 2 files" in log


def test_exclude_runs_not_in_metadata_all_present_and_no_overlap():
    wide = pd.DataFrame(1.0, index=["a"], columns=["S_a", "S_b"])
    result, log = fl.exclude_runs_not_in_metadata(wide, syn.make_metadata(), "Sample.Name")
    assert log == "" and list(result.columns) == ["S_a", "S_b"]

    wide = pd.DataFrame(1.0, index=["a"], columns=["X", "Y"])
    result, log = fl.exclude_runs_not_in_metadata(wide, syn.make_metadata(), "Sample.Name")
    assert "###ERROR###: No overlap between samples in metadata" in log
    assert list(result.columns) == ["X", "Y"]


def test_create_mask_drops_unused_zero_and_custom_filters():
    # only code 1 and a custom filter code 24 occur; custom filter 25 and the zero filter are unused
    description = syn.mask_description_like_main()
    description.loc["RT", "value"] = 24
    description.loc["IM", "value"] = 25
    mask_arr = np.array([1, 24, 1, 1], dtype="float32")
    codes, labels = np.array([0, 0, 1, 1]), np.array(["a", "b"], dtype=object)
    _, cleaned, _ = fl.create_mask(mask_arr, description, codes, labels, np.array([0, 1, 0, 1]),
                                   np.array(["r1", "r2"], dtype=object), keep_filters=syn.LATER_MODULE_FILTERS)
    assert set(cleaned.index) == {"not measured", "measured and kept", "RT"} | set(syn.LATER_MODULE_FILTERS)
    # without keep_filters the later-module filters are dropped as well
    _, cleaned, _ = fl.create_mask(mask_arr, description, codes, labels, np.array([0, 1, 0, 1]),
                                   np.array(["r1", "r2"], dtype=object))
    assert set(cleaned.index) == {"not measured", "measured and kept", "RT"}

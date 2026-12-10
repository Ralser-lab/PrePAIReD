"""
Contract tests for the FILTERING_LONG step: the script is run exactly as
nextflow.nf calls it for the first step (-d report.tsv, -i empty seed
id_mapping.tsv, -c 01) and the outputs are checked against what the next
step expects:
    data_01.tsv (log2, precursors x samples, index Precursor.Id, columns = sample names),
    data_01_mask.tsv (mask codes, index Precursor.Id), data_01_mask_description.tsv
    (index filter), id_mapping.tsv (Precursor.Id, Protein.Group, ..., Peptide.Id),
    exit code 0 and no ###ERROR### in step_log.txt.
"""
import os

import numpy as np
import pandas as pd
import pytest

from conftest import run_module
import synthetic_filtering_long as syn
from synthetic_filtering_long import CODE, FILES, PRECURSORS, RUN_SAMPLES, set_value

SAMPLES_SORTED = sorted(RUN_SAMPLES)


def run(report, tmp_path, metadata=None, name="report.tsv", **params):
    metadata = syn.make_metadata() if metadata is None else metadata
    inputs = syn.write_report_input(report, metadata, str(tmp_path / "in"), name=name)
    return run_module("python", "filtering_long", inputs, syn.default_parameters(**params),
                      str(tmp_path), counter="01")


def expected_frame(planted, values="log2"):
    """precursors x sorted samples; planted {(i, j): code} entries are NaN (values) or the code (mask)."""
    out = pd.DataFrame(index=PRECURSORS, columns=SAMPLES_SORTED, dtype=float)
    for i, prec in enumerate(PRECURSORS):
        for j, sample in enumerate(RUN_SAMPLES):
            if values == "log2":
                out.loc[prec, sample] = np.nan if (i, j) in planted else syn.expected_log2(i, j)
            else:
                out.loc[prec, sample] = planted.get((i, j), 1.0)
    return out


def check_outputs(result, planted, values_scale=0.0):
    """Common output contract; returns data, mask, description, id_mapping."""
    assert result.returncode == 0, result.log + result.stdout
    assert "###ERROR###" not in result.log, result.log
    assert "Module finished as expected" in result.log

    data, mask = result.read(), result.read("_mask")
    description = result.read("_mask_description")
    id_mapping = pd.read_csv(f"{result.out_dir}/id_mapping.tsv", sep="\t")

    assert result.first_header_field() == "Precursor.Id"
    assert result.first_header_field("_mask") == "Precursor.Id"
    assert result.first_header_field("_mask_description") == "filter"

    # mask: every precursor of the report, codes per (precursor, sample)
    expected_mask = expected_frame(planted, values="mask")
    pd.testing.assert_frame_equal(mask.loc[PRECURSORS, SAMPLES_SORTED], expected_mask,
                                  check_names=False, check_dtype=False)
    assert list(mask.columns) == SAMPLES_SORTED

    # data: log2 values, filtered / not measured entries NaN, precursors without any value dropped
    expected = expected_frame(planted) + values_scale
    expected = expected.dropna(how="all")
    assert list(data.columns) == SAMPLES_SORTED
    assert list(data.index) == list(expected.index)
    pd.testing.assert_frame_equal(data, expected, check_names=False, atol=1e-9)
    assert not np.isinf(data.to_numpy()).any()

    # mask description: codes used in the mask are described
    assert set(np.unique(mask.to_numpy())) <= set(description["value"])
    assert {"not measured", "measured and kept"} <= set(description.index)

    # id mapping: one row per precursor of the report, peptide id without charge
    assert list(id_mapping.columns[:2]) == ["Precursor.Id", "Protein.Group"]
    assert {"Stripped.Sequence", "Genes", "Proteotypic", "Peptide.Id"} <= set(id_mapping.columns)
    assert sorted(id_mapping["Precursor.Id"]) == sorted(mask.index)
    assert set(data.index) <= set(id_mapping["Precursor.Id"])
    assert (id_mapping["Peptide.Id"] == id_mapping["Precursor.Id"].str[:-1]).all()
    return data, mask, description, id_mapping


# --------------------------------------------------------------------------- #
# successful runs                                                             #
# --------------------------------------------------------------------------- #
def test_default_filters_output_contract(tmp_path):
    report = syn.make_report()
    set_value(report, 0, 0, "Q.Value", 0.5)
    set_value(report, 1, 1, "Proteotypic", 0)
    set_value(report, 2, 2, "Precursor.Quantity", 0)
    set_value(report, 4, 3, "Global.Q.Value", 0.5)
    for j in range(len(FILES)):  # precursor 7 removed in every run
        set_value(report, 7, j, "Lib.Q.Value", 0.5)
    report = report.drop(index=syn.row_index(report, 3, 3))  # never measured

    result = run(report, tmp_path)
    planted = {(0, 0): CODE["Q.Value"], (1, 1): CODE["Proteotypic"], (2, 2): CODE["Zero"],
               (3, 3): CODE["not measured"], (4, 3): CODE["Global.Q.Value"]}
    planted.update({(7, j): CODE["Lib.Q.Value"] for j in range(len(FILES))})
    data, mask, description, id_mapping = check_outputs(result, planted)

    # full-size mask for provenance: precursor 7 (removed in every run) stays in the mask
    assert PRECURSORS[7] not in data.index and PRECURSORS[7] in mask.index
    # description: filters that removed something are kept, unused filters of this module are dropped,
    # filters of later modules are always kept
    assert description.loc["Q.Value", "value"] == 3
    assert description.loc["Zero Precursor.Quantity", "value"] == 15
    assert "PEP" not in description.index and "Ms1.Profile.Corr" not in description.index
    assert "Precursor.Charge" not in description.index
    assert set(syn.LATER_MODULE_FILTERS) <= set(description.index)
    assert description.loc["Imputed", "value"] == pytest.approx(0.99)
    assert list(id_mapping["Precursor.Id"]) == PRECURSORS
    assert list(id_mapping["Protein.Group"]) == syn.PROTEINS
    # 8 of the 31 report rows removed (the never measured entry is not a row)
    assert "Filtering completed. 8(25.81%)" in result.log


def test_normalised_values_from_parquet(tmp_path):
    report = syn.make_report()
    set_value(report, 5, 1, "Precursor.Normalised", 0)
    result = run(report, tmp_path, name="report.parquet", input_values_column="Precursor.Normalised")
    # Precursor.Normalised = 2 * Precursor.Quantity -> log2 values + 1; zero filter on that column
    _, _, description, _ = check_outputs(result, {(5, 1): CODE["Zero"]}, values_scale=1.0)
    assert "Zero Precursor.Normalised" in description.index


def test_all_quality_filters_switched_on(tmp_path):
    report = syn.make_report()
    bad = {"GG.Q.Value": 0.5, "PG.Q.Value": 0.5, "Protein.Q.Value": 0.5, "Global.PG.Q.Value": 0.5,
           "Lib.PG.Q.Value": 0.5, "PEP": 0.9, "Ms1.Profile.Corr": 0.1, "Mass.Evidence": 0.1}
    planted = {}
    for k, (column, value) in enumerate(bad.items()):
        set_value(report, k, k % 4, column, value)
        planted[(k, k % 4)] = CODE[column]
    result = run(report, tmp_path, filter_by_gg_qvalue=1, filter_by_pg_qvalue=1, filter_by_p_qvalue=1,
                 filter_by_global_pg_qvalue=1, filter_by_lib_pg_qvalue=1, filter_by_PEP=1,
                 filter_by_MScorr=1, filter_by_evidence=1)
    check_outputs(result, planted)


def test_custom_charge_filter(tmp_path):
    # filter_by_precursorcharge is ignored by this module; charge filtering via custom filters
    report = syn.make_report()
    result = run(report, tmp_path, ms_filter_columns="Precursor.Charge", ms_filter_operators="<=",
                 ms_filter_values="2", ms_filter_dtypes="int")
    planted = {(i, j): CODE["Precursor.Charge"] for i in range(1, len(PRECURSORS), 2) for j in range(len(FILES))}
    data, _, _, _ = check_outputs(result, planted)
    assert list(data.index) == PRECURSORS[::2]


def test_missing_filter_column_warns_and_runs(tmp_path):
    report = syn.make_report().drop(columns=["Lib.Q.Value"])
    set_value(report, 0, 0, "Q.Value", 0.5)
    result = run(report, tmp_path)
    check_outputs(result, {(0, 0): CODE["Q.Value"]})
    assert "###WARNING###: Lib.Q.Value not in input_df, filter skipped" in result.log


def test_expand_precursor_name_with_channel(tmp_path):
    # plexDIA-like: every precursor measured in a light (L) and heavy (H) channel
    light = syn.make_report().assign(Channel="L")
    heavy = light.assign(Channel="H", **{"Precursor.Quantity": light["Precursor.Quantity"] * 4})
    report = pd.concat([light, heavy], ignore_index=True)
    result = run(report, tmp_path, expand_precursor_name=1, precursor_suffix_col="Channel",
                 precursor_suffix_separator="-", precursor_suffix_exclude="L")
    assert result.returncode == 0, result.log + result.stdout
    assert "###ERROR###" not in result.log
    data = result.read()
    id_mapping = pd.read_csv(f"{result.out_dir}/id_mapping.tsv", sep="\t")
    assert list(data.index) == PRECURSORS + [p + "-H" for p in PRECURSORS]
    # heavy = light * 4 -> +2 in log2
    np.testing.assert_allclose(data.loc[[p + "-H" for p in PRECURSORS]].to_numpy(),
                               data.loc[PRECURSORS].to_numpy() + 2)
    assert list(id_mapping["Precursor.Id"]) == list(data.index)


def test_multiplexed_without_expand_precursor_name_fails_with_error(tmp_path):
    # same report as above without expand_precursor_name: each precursor twice per run;
    # values and mask codes would be summed silently (L + H, mask 1 + 1 = 2 "Proteotypic")
    light = syn.make_report().assign(Channel="L")
    heavy = light.assign(Channel="H", **{"Precursor.Quantity": light["Precursor.Quantity"] * 4})
    result = run(pd.concat([light, heavy], ignore_index=True), tmp_path)
    assert result.returncode != 0
    assert not os.path.exists(result.output())
    assert "###ERROR###: 32 duplicate entries of Precursor.Id within the same run found" in result.log
    assert "expand_precursor_name" in result.log


def test_rows_without_precursor_id_are_dropped(tmp_path):
    report = syn.make_report()
    extra = report.iloc[[0]].assign(**{"Precursor.Id": np.nan})
    report = pd.concat([report, extra], ignore_index=True)
    result = run(report, tmp_path)
    data, mask, _, _ = check_outputs(result, {})
    assert list(mask.index) == PRECURSORS


def test_run_not_in_metadata_is_excluded(tmp_path):
    report = syn.make_report()
    metadata = syn.make_metadata().iloc[:3]  # run_4 (S_c) not annotated
    result = run(report, tmp_path, metadata=metadata)
    assert result.returncode == 0, result.log + result.stdout
    assert list(result.read().columns) == ["S_a", "S_b", "S_d"]
    assert list(result.read("_mask").columns) == ["S_a", "S_b", "S_d"]
    assert "###WARNING###: Not all files in input_df are found in metadata" in result.log


def test_no_run_in_metadata_fails_with_error(tmp_path):
    metadata = syn.make_metadata().assign(**{"File.Name": lambda df: "/other/" + df["File.Name"]})
    result = run(syn.make_report(), tmp_path, metadata=metadata)
    assert result.returncode != 0
    assert "###ERROR###: No overlap between samples in metadata and DIA-NN report" in result.log
    assert not os.path.exists(result.output())


def test_metadata_with_extra_sample_is_ignored(tmp_path):
    metadata = pd.concat([syn.make_metadata(), pd.DataFrame(
        {"File.Name": ["/data/raw/not_measured.raw"], "Sample.Name": ["S_z"], "Sample.Type": ["biological"],
         "MS.Batch": [2], "Group": ["A"]})], ignore_index=True)
    result = run(syn.make_report(), tmp_path, metadata=metadata)
    check_outputs(result, {})


# --------------------------------------------------------------------------- #
# failing runs                                                                #
# --------------------------------------------------------------------------- #
def assert_failed(result):
    assert result.returncode != 0
    assert not os.path.exists(result.output())


def test_everything_filtered_fails(tmp_path):
    report = syn.make_report().assign(**{"Q.Value": 0.5})
    result = run(report, tmp_path)
    assert_failed(result)
    assert "###ERROR###: Long format Filtering failed: no precursor left after filtering" in result.log


def test_without_zero_filter_runs(tmp_path):
    report = syn.make_report()
    set_value(report, 2, 2, "Precursor.Quantity", 0)
    result = run(report, tmp_path, filter_by_zero_values=0)
    assert result.returncode == 0, result.log
    # zero is still not a value (replace_zeroes), the mask keeps it as measured
    assert np.isnan(result.read().loc[PRECURSORS[2], RUN_SAMPLES[2]])
    # unused zero filter is removed from the mask description
    assert "Zero Precursor.Quantity" not in result.read("_mask_description").index


ALL_DIANN_FILTERS_OFF = {key: 0 for key in [
    "filter_proteotypic", "filter_by_qvalue", "filter_by_global_qvalue", "filter_by_gg_qvalue",
    "filter_by_pg_qvalue", "filter_by_global_pg_qvalue", "filter_by_p_qvalue", "filter_by_lib_qvalue",
    "filter_by_lib_pg_qvalue", "filter_by_PEP", "filter_by_MScorr", "filter_by_evidence",
    "filter_by_MScorr_evidence_combined", "filter_by_zero_values"]}


def test_no_filter_selected_fails_with_error(tmp_path):
    result = run(syn.make_report(), tmp_path, **ALL_DIANN_FILTERS_OFF)
    assert_failed(result)
    assert "###ERROR###: No filter selected for long format filtering" in result.log


def test_only_custom_filter_selected_runs(tmp_path):
    result = run(syn.make_report(), tmp_path, **ALL_DIANN_FILTERS_OFF,
                 ms_filter_columns="Precursor.Charge", ms_filter_operators=">=",
                 ms_filter_values="2", ms_filter_dtypes="int")
    assert result.returncode == 0, result.log
    assert "No filter selected" not in result.log


def test_mismatching_custom_filter_lengths_fail_with_error(tmp_path):
    result = run(syn.make_report(), tmp_path, ms_filter_columns="Q.Value;PEP", ms_filter_operators="<=",
                 ms_filter_values="0.01;0.1", ms_filter_dtypes="float;float")
    assert_failed(result)
    assert "###ERROR###" in result.log


def test_wrong_metadata_filename_column_fails_with_error(tmp_path):
    result = run(syn.make_report(), tmp_path, metadata_filename_column="Raw.File")
    assert_failed(result)
    assert "###ERROR###" in result.log


def test_wrong_metadata_filename_column_reports_specific_error(tmp_path):
    result = run(syn.make_report(), tmp_path, metadata_filename_column="Raw.File")
    assert "###ERROR###: Metadata does not contain specified metadata_filename_column Raw.File" in result.log

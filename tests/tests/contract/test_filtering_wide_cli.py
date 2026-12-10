"""
Contract tests for the FILTERING_WIDE step: the module is run as a script,
exactly as nextflow.nf calls it, on the hand-made data set of
synthetic_filtering_wide (known missing values), and the outputs are checked:
    data_XX.tsv          remaining precursors / samples in input order, values untouched
    data_XX_mask.tsv     same shape as the input mask, removed entries recoded
                         ("measured and kept" 1.0 -> code of the filter)
    data_XX_mask_description.tsv  index "filter", sorted by value, codes of the filters
    filtered_samples.tsv / id_mapping.tsv  flags of removed samples / precursors
    step_log.txt         ###WARNING### / ###ERROR###, exit code != 0 on errors
"""
import os

import numpy as np
import pandas as pd
import pytest

from conftest import run_module
from synthetic import MASK_DESCRIPTION, write_step_input
from synthetic_filtering_wide import PRECURSORS, SAMPLES, make_filtering_dataset

SAMPLE_MISSINGNESS = {"sample_missingness_thresh": 0.5, "sample_missingness_confidence": 0.95}
PRECURSOR_MISSINGNESS = {"precursor_missingness_thresh": 0.4, "precursor_missingness_confidence": 0.95,
                         "proteinwise_precursor_missingness": 0,
                         "proteinwise_precursor_missingness_min_precursors": 1}


def without(ids, removed):
    return [i for i in ids if i not in removed]


def run_filtering(tmp_path, methods, parameters=None, ds=None):
    ds = ds or make_filtering_dataset()
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    params = {"filtering_wide_methods": methods, **(parameters or {})}
    return ds, run_module("python", "filtering_wide", inputs, params, str(tmp_path))


def expected_mask(ds, steps):
    """steps: list of (axis, ids, code) applied in order, as update_mask does."""
    mask = ds.mask.copy()
    for axis, ids, code in steps:
        if axis == "samples":
            mask[ids] = mask[ids].replace(1.0, code)
        else:
            mask.loc[ids] = mask.loc[ids].replace(1.0, code)
    return mask


def check_outputs(run, ds, removed_samples=(), removed_precursors=(), mask_steps=(), codes=None):
    assert run.returncode == 0, run.log + run.stdout
    assert "###ERROR###" not in run.log, run.log
    assert "Module finished as expected" in run.log

    data, mask, description = run.read(), run.read("_mask"), run.read("_mask_description")
    assert run.first_header_field() == "Precursor.Id"
    assert run.first_header_field("_mask") == "Precursor.Id"
    assert run.first_header_field("_mask_description") == "filter"

    # remaining ids in input order, values untouched
    assert list(data.columns) == without(SAMPLES, removed_samples)
    assert list(data.index) == without(PRECURSORS, removed_precursors)
    pd.testing.assert_frame_equal(data, ds.data.loc[data.index, data.columns], check_names=False)

    # mask keeps the full input shape, removed entries carry the filter code
    pd.testing.assert_frame_equal(mask, expected_mask(ds, mask_steps), check_names=False, check_dtype=False)

    # description: sorted by value, codes unique, filters have the expected code
    assert list(description["value"]) == sorted(description["value"])
    assert description["value"].is_unique
    for name, code in (codes or {}).items():
        assert description.loc[name, "value"] == code, description
    return data, mask, description


def read_id_mapping(run):
    # written without index (as FILTERING_LONG), first column is the precursor column
    path = os.path.join(run.out_dir, "id_mapping.tsv")
    with open(path) as fh:
        assert fh.readline().split("\t")[0] == "Precursor.Id"
    id_mapping = pd.read_csv(path, sep="\t")
    assert not any(str(c).startswith("Unnamed") for c in id_mapping.columns)
    return id_mapping


def read_filtered_samples(run):
    path = os.path.join(run.out_dir, "filtered_samples.tsv")
    with open(path) as fh:
        assert fh.readline().split("\t")[0] == "Sample.Name"
    return pd.read_csv(path, sep="\t", index_col=0)


def flagged(table, column):
    return list(table.index[table[column].astype(bool)]) if "Precursor.Id" not in table \
        else list(table.loc[table[column].astype(bool), "Precursor.Id"])


# --------------------------------------------------------------------------- #
# single filters                                                              #
# --------------------------------------------------------------------------- #
def test_sample_missingness(tmp_path):
    ds, run = run_filtering(tmp_path, "filter_samples_by_detection_proportion", SAMPLE_MISSINGNESS)
    # S06 (75 %) removed; PEPEK2 only measured in S06 -> removed as well
    check_outputs(run, ds, ["S06"], ["PEPEK2"], [("samples", ["S06"], 17.0)], {"sample missingness": 17.0})
    samples = read_filtered_samples(run)
    assert list(samples.index) == SAMPLES
    assert flagged(samples, "sample missingness") == ["S06"]


def test_precursor_missingness(tmp_path):
    ds, run = run_filtering(tmp_path, "filter_precursors_by_detection_proportion", PRECURSOR_MISSINGNESS)
    check_outputs(run, ds, [], ["PEPBK2", "PEPEK2"], [("precursors", ["PEPBK2", "PEPEK2"], 18.0)],
                  {"precursor missingness": 18.0})
    id_mapping = read_id_mapping(run)
    assert list(id_mapping["Precursor.Id"]) == PRECURSORS
    assert flagged(id_mapping, "precursor missingness") == ["PEPBK2", "PEPEK2"]
    assert "2 (25.0%) precursors excluded" in run.log
    assert not os.path.exists(os.path.join(run.out_dir, "filtered_samples.tsv"))


def test_precursor_missingness_per_protein(tmp_path):
    parameters = dict(PRECURSOR_MISSINGNESS, precursor_missingness_thresh=0.45,
                      proteinwise_precursor_missingness=1, proteinwise_precursor_missingness_min_precursors=3)
    ds, run = run_filtering(tmp_path, "filter_precursors_by_detection_proportion", parameters)
    # PEPBK2 recovered (40 % in samples where another P1 precursor is measured)
    check_outputs(run, ds, [], ["PEPEK2"], [("precursors", ["PEPEK2"], 18.0)])


def test_min_peptides_per_protein(tmp_path):
    ds, run = run_filtering(tmp_path, "filter_proteins_by_peptide_count", {"min_peptides": 2})
    removed = ["PEPCK2", "PEPCK3", "PEPDK2"]
    _, _, description = check_outputs(run, ds, [], removed, [("precursors", removed, 19.0)], {"Min. 2 Peptides": 19.0})
    assert "Min. XXX Peptides" not in description.index   # predefined entry renamed
    assert flagged(read_id_mapping(run), "Less than 2 Peptides") == removed


def test_min_precursors_per_protein(tmp_path):
    ds, run = run_filtering(tmp_path, "filter_proteins_by_precursor_count", {"min_precursors": 3})
    removed = ["PEPCK2", "PEPCK3", "PEPDK2", "PEPEK2", "PEPFK2"]
    check_outputs(run, ds, [], removed, [("precursors", removed, 20.0)], {"Min. 3 Precursors": 20.0})
    assert flagged(read_id_mapping(run), "Less than 3 Precursors") == removed


def test_precursors_by_id_mapping_column(tmp_path):
    parameters = {"precursor_filter_col": "Proteotypic", "precursor_filter_operator": "==", "precursor_filter_value": 1}
    ds, run = run_filtering(tmp_path, "filter_precursors_by_metadata", parameters)
    # own code (not FILTERING_LONG's "Proteotypic" code 2), same name as flag column in id_mapping
    name = "precursor filter: Proteotypic==1"
    check_outputs(run, ds, [], ["PEPDK2"], [("precursors", ["PEPDK2"], 23.0)], {name: 23.0})
    id_mapping = read_id_mapping(run)
    assert flagged(id_mapping, name) == ["PEPDK2"]
    # the filtered column itself is not overwritten
    pd.testing.assert_series_equal(id_mapping["Proteotypic"], ds.id_mapping["Proteotypic"], check_dtype=False)


def test_exclusion_list(tmp_path):
    exclusion_fp = str(tmp_path / "contaminants.txt")
    with open(exclusion_fp, "w") as fh:
        fh.write("P2\nNOTINDATA\n")
    parameters = {"exclusion_list_fp": exclusion_fp, "exclusion_list_id_col": "Protein.Group"}
    ds, run = run_filtering(tmp_path, "filter_precursors_by_exclusion_list", parameters)
    name = "Exclusion by " + exclusion_fp
    # new filter -> highest code (22) + 1
    check_outputs(run, ds, [], ["PEPCK2", "PEPCK3"], [("precursors", ["PEPCK2", "PEPCK3"], 23.0)], {name: 23.0})
    assert flagged(read_id_mapping(run), name) == ["PEPCK2", "PEPCK3"]


def test_peptide_labels(tmp_path):
    ds, run = run_filtering(tmp_path, "filter_precursors_by_peptide_labels",
                            {"remove_label": "K3", "is_remove_label_regex": 0})
    removed = ["PEPAK3", "PEPCK3"]
    check_outputs(run, ds, [], removed, [("precursors", removed, 23.0)], {"precursor label: K3": 23.0})
    assert flagged(read_id_mapping(run), "precursor label: K3") == removed


def test_samples_by_metadata_two_columns(tmp_path):
    parameters = {"sample_filter_cols": "Corrupted;Batch", "sample_filter_operators": "!=;!=",
                  "sample_filter_values": "True;2"}
    ds, run = run_filtering(tmp_path, "filter_samples_by_metadata", parameters)
    # S03 corrupted (code 23), then batch 2 removed (code 24); PEPEK2 only measured in S06
    check_outputs(run, ds, ["S03", "S04", "S05", "S06"], ["PEPEK2"],
                  [("samples", ["S03"], 23.0), ("samples", ["S04", "S05", "S06"], 24.0)],
                  {"Corrupted!=True": 23.0, "Batch!=2": 24.0})
    samples = read_filtered_samples(run)
    assert list(samples.index) == SAMPLES
    assert flagged(samples, "Corrupted!=True") == ["S03"]
    assert flagged(samples, "Batch!=2") == ["S04", "S05", "S06"]


def test_samples_by_metadata_same_column_different_operators_get_own_codes(tmp_path):
    # name = condition the kept samples satisfy; same column and value with another operator -> own code
    parameters = {"sample_filter_cols": "Batch;Batch", "sample_filter_operators": "<=;>=",
                  "sample_filter_values": "2;2"}
    ds, run = run_filtering(tmp_path, "filter_samples_by_metadata", parameters)
    # Batch <= 2 keeps all samples (code added, nothing flagged); Batch >= 2 then removes batch 1
    check_outputs(run, ds, ["S01", "S02", "S03"], [],
                  [("samples", ["S01", "S02", "S03"], 24.0)], {"Batch<=2": 23.0, "Batch>=2": 24.0})
    assert flagged(read_filtered_samples(run), "Batch>=2") == ["S01", "S02", "S03"]


def test_samples_by_metadata_missing_values(tmp_path):
    parameters = {"sample_filter_cols": "Note", "sample_filter_operators": "!=", "sample_filter_values": "None"}
    ds, run = run_filtering(tmp_path, "filter_samples_by_metadata", parameters)
    check_outputs(run, ds, ["S02"], [], [("samples", ["S02"], 23.0)], {"Note!=None": 23.0})


# --------------------------------------------------------------------------- #
# chained filters                                                             #
# --------------------------------------------------------------------------- #
def test_chain_sample_precursor_and_protein_filters(tmp_path):
    methods = ("filter_samples_by_detection_proportion; filter_precursors_by_detection_proportion;"
               "filter_proteins_by_precursor_count")
    ds, run = run_filtering(tmp_path, methods, {**SAMPLE_MISSINGNESS, **PRECURSOR_MISSINGNESS, "min_precursors": 2})
    # 1) S06 (+ PEPEK2) removed  2) on S01-S05 PEPBK2 has 40 % missing -> removed
    # 3) P3 (PEPDK2) and P4 (only PEPFK2 left) have < 2 precursors -> removed
    check_outputs(run, ds, ["S06"], ["PEPBK2", "PEPDK2", "PEPEK2", "PEPFK2"],
                  [("samples", ["S06"], 17.0), ("precursors", ["PEPBK2"], 18.0),
                   ("precursors", ["PEPDK2", "PEPFK2"], 20.0)],
                  {"sample missingness": 17.0, "precursor missingness": 18.0, "Min. 2 Precursors": 20.0})
    id_mapping = read_id_mapping(run)
    assert flagged(id_mapping, "precursor missingness") == ["PEPBK2"]
    assert flagged(id_mapping, "Less than 2 Precursors") == ["PEPDK2", "PEPFK2"]


def test_new_codes_without_predefined_mask_description(tmp_path):
    ds = make_filtering_dataset()
    ds.mask_description = MASK_DESCRIPTION.copy()     # highest code 22, no wide filter entries
    ds, run = run_filtering(tmp_path, "filter_samples_by_detection_proportion;filter_precursors_by_detection_proportion",
                            {**SAMPLE_MISSINGNESS, **PRECURSOR_MISSINGNESS}, ds=ds)
    check_outputs(run, ds, ["S06"], ["PEPBK2", "PEPEK2"],
                  [("samples", ["S06"], 23.0), ("precursors", ["PEPBK2"], 24.0)],
                  {"sample missingness": 23.0, "precursor missingness": 24.0})


# --------------------------------------------------------------------------- #
# warnings: module runs, data unchanged                                       #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("methods, parameters, message", [
    ("filter_does_not_exist", {}, "Unknown filtering method: filter_does_not_exist"),
    ("", {}, "No filtering methods provided"),
    (" ; ", {}, "No filtering methods provided"),
    ("filter_samples_by_metadata",
     {"sample_filter_cols": "NotAColumn", "sample_filter_operators": "!=", "sample_filter_values": "1"},
     "key_column 'NotAColumn' not found in metadata"),
], ids=["unknown-method", "no-method", "only-separators", "missing-sample-filter-column"])
def test_warning_cases_keep_data(tmp_path, methods, parameters, message):
    ds, run = run_filtering(tmp_path, methods, parameters)
    check_outputs(run, ds)
    assert "###WARNING###" in run.log and message in run.log
    assert not os.path.exists(os.path.join(run.out_dir, "filtered_samples.tsv"))


# --------------------------------------------------------------------------- #
# errors: exit code != 0 and ###ERROR### in step_log.txt                      #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("methods, parameters, message", [
    ("filter_precursors_by_detection_proportion", dict(PRECURSOR_MISSINGNESS, precursor_missingness_thresh=0),
     "Processed data are empty"),
    ("filter_samples_by_detection_proportion", dict(SAMPLE_MISSINGNESS, sample_missingness_thresh=0), None),
    ("filter_proteins_by_peptide_count", {"min_peptides": 3}, "Processed data are empty"),
    ("filter_samples_by_detection_proportion", dict(SAMPLE_MISSINGNESS, sample_missingness_thresh=1.5),
     "Invalid value for sample_thresh"),
    ("filter_precursors_by_detection_proportion", dict(PRECURSOR_MISSINGNESS, precursor_missingness_thresh="0.4"),
     "Invalid type for precursor_thresh"),
    ("filter_precursors_by_detection_proportion",
     dict(PRECURSOR_MISSINGNESS, proteinwise_precursor_missingness=1, proteinwise_precursor_missingness_min_precursors=0),
     "Invalid value for min_precursors"),
    ("filter_samples_by_detection_proportion", dict(SAMPLE_MISSINGNESS, metadata_filename_column="NotAColumn"),
     "does not contain specified metadata_filename_column NotAColumn"),
    ("filter_samples_by_metadata", {"metadata_sample_column": "NotAColumn", "sample_filter_cols": "Batch",
                                    "sample_filter_operators": "!=", "sample_filter_values": "2"},
     "index_column 'NotAColumn' not found in metadata"),
    ("filter_precursors_by_metadata", {"precursor_filter_col": "NotAColumn", "precursor_filter_operator": "==",
                                       "precursor_filter_value": 1}, "column 'NotAColumn' not found in id_mapping_df"),
    ("filter_precursors_by_exclusion_list", {"exclusion_list_fp": "/does/not/exist.txt",
                                             "exclusion_list_id_col": "Protein.Group"},
     "###ERROR###: Exclusion list /does/not/exist.txt not found"),
], ids=["all-precursors-removed", "all-samples-removed", "all-proteins-removed", "sample-thresh-out-of-range",
        "precursor-thresh-wrong-type", "min-precursors-0", "missing-metadata-filename-column",
        "missing-metadata-sample-column", "missing-id-mapping-column", "missing-exclusion-list"])
def test_error_cases_fail(tmp_path, methods, parameters, message):
    _, run = run_filtering(tmp_path, methods, parameters)
    assert run.returncode != 0, run.log
    assert "###ERROR###" in run.log
    if message:
        assert message in run.log, run.log
    assert not os.path.exists(run.output())


# --------------------------------------------------------------------------- #
# log percentage, codes of repeated precursor metadata filters                #
# --------------------------------------------------------------------------- #
def test_sample_missingness_log_percentage(tmp_path):
    _, run = run_filtering(tmp_path, "filter_samples_by_detection_proportion", SAMPLE_MISSINGNESS)
    assert run.returncode == 0
    assert "1 (16.67%) samples filtered" in run.log, run.log


def test_two_precursor_metadata_filters_get_own_codes(tmp_path):
    parameters = {"precursor_filter_col": "Proteotypic;Charge", "precursor_filter_operator": "==;==",
                  "precursor_filter_value": "1;2"}
    ds, run = run_filtering(tmp_path, "filter_precursors_by_metadata;filter_precursors_by_metadata", parameters)
    first, second = "precursor filter: Proteotypic==1", "precursor filter: Charge==2"
    check_outputs(run, ds, [], ["PEPAK3", "PEPCK3", "PEPDK2"],
                  [("precursors", ["PEPDK2"], 23.0), ("precursors", ["PEPAK3", "PEPCK3"], 24.0)],
                  {first: 23.0, second: 24.0})
    id_mapping = read_id_mapping(run)
    assert flagged(id_mapping, first) == ["PEPDK2"]
    assert flagged(id_mapping, second) == ["PEPAK3", "PEPCK3"]

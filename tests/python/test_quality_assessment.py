"""
Unit tests for pure helper functions of modules_python/module_quality_assessment.py
(no plotting; the figures are covered by tests/contract/test_quality_assessment_cli.py).
"""
import numpy as np
import pandas as pd
import pytest

import module_quality_assessment as qa

KEYS = ["Data", "F01", "F02", "F03", "F04", "F05", "F06", "F07", "F08", "F09", "F10", "F11"]


@pytest.fixture
def data():
    return pd.DataFrame({"s1": [1.0, 2.0, np.nan], "s2": [3.0, np.nan, np.nan], "s3": [1.0, 1.0, 1.0]},
                        index=pd.Index(["p1", "p2", "p3"], name="Precursor.Id"))


@pytest.fixture
def metadata():
    # metadata indexed by sample name (as in the QA main), with one sample not in the data
    return pd.DataFrame({"Sample.Type": ["QC", "bio", "QC", "QC"]}, index=["s1", "s2", "s3", "s9"])


# --------------------------------------------------------------------------- #
# get_indices_by_type                                                         #
# --------------------------------------------------------------------------- #
def test_indices_without_sample_type_follow_metadata_order(data, metadata):
    assert qa.get_indices_by_type(data, metadata.loc[["s3", "s1", "s2", "s9"]]) == ["s3", "s1", "s2"]


def test_indices_by_sample_type_origin_and_processed(data, metadata):
    processed = data.drop(columns="s1")
    origin, proc = qa.get_indices_by_type(data, metadata, processed, "Sample.Type", "QC")
    assert origin == ["s1", "s3"]
    assert proc == ["s3"]


def test_indices_sample_type_column_without_type_raises(data, metadata):
    with pytest.raises(ValueError, match="sample_type is not defined"):
        qa.get_indices_by_type(data, metadata, sample_type_column="Sample.Type")


def test_indices_without_match_raise(data, metadata):
    with pytest.raises(ValueError, match="No indices for selection in original"):
        qa.get_indices_by_type(data, metadata, sample_type_column="Sample.Type", sample_type="blank")
    with pytest.raises(ValueError, match="No indices for selection in processed"):
        qa.get_indices_by_type(data, metadata, data[["s2"]], "Sample.Type", "QC")


# --------------------------------------------------------------------------- #
# get_color_values_by_property                                                #
# --------------------------------------------------------------------------- #
def test_color_values_missingness_counts_measured_values(data):
    np.testing.assert_array_equal(qa.get_color_values_by_property(data, "Missingness"), [2, 1, 3])


@pytest.mark.parametrize("prop, expected", [
    ("Mean_Intensities", [1.5, 3.0, 1.0]),
    ("Median_Intensities", [1.5, 3.0, 1.0]),
    ("Sum_Intensities", [np.log2(2 + 4), 3.0, np.log2(6)]),
])
def test_color_values_intensity_properties(prop, expected, data):
    np.testing.assert_allclose(qa.get_color_values_by_property(data, prop), expected)


def test_color_values_for_origin_and_processed(data):
    origin, processed = qa.get_color_values_by_property(data, "Missingness", data_processed=data.fillna(0))
    np.testing.assert_array_equal(origin, [2, 1, 3])
    np.testing.assert_array_equal(processed, [3, 3, 3])


def test_color_values_unknown_property_raises(data):
    with pytest.raises(ValueError, match="Order for coloring type not defined"):
        qa.get_color_values_by_property(data, "Order")


# --------------------------------------------------------------------------- #
# CV on log scale                                                             #
# --------------------------------------------------------------------------- #
def test_cv_log_matches_lognormal_formula():
    values = np.array([10.0, 10.5, 9.5, 10.2])
    sigma = np.std(values, ddof=1) * np.log(2)  # sd on the natural-log scale
    assert qa.get_CV_log(values) == pytest.approx(np.sqrt(np.exp(sigma ** 2) - 1))
    assert qa.get_CV_log(np.array([5.0, 5.0, 5.0])) == 0.0


def test_cv_log_array_per_precursor():
    df = pd.DataFrame([[10.0, 10.5, 9.5, 10.2], [3.0, 3.0, 3.0, 3.0]])
    result = qa.get_CV_log_array(df)
    assert result[0] == pytest.approx(qa.get_CV_log(df.iloc[0].to_numpy()))
    assert result[1] == 0.0


# --------------------------------------------------------------------------- #
# get_config_dict                                                             #
# --------------------------------------------------------------------------- #
CONFIG = """%%%%%%%%%%00_GENERAL%%%%%%%%%%
%-%-%-%
param_fp = Parameter_Files/00_GENERAL_Parameters.json
%%%%%%%%%%03_NORMALISATION%%%%%%%%%%
%-%-%-%
data_origin = data_02.tsv
data_processed = data_03.tsv
%-%-%-%
plot_int_box = 1
outfile = report_folder/F01.png
size = (10,10)
%-%-%-%
plot_filter_mask = 0
%%%%%%%%%%05_CORRECTION%%%%%%%%%%
%-%-%-%
data_origin = data_04.tsv
"""


def test_config_dict_single_step(tmp_path):
    fp = tmp_path / "Config_evaluation.txt"
    fp.write_text(CONFIG)
    config, steps = qa.get_config_dict(str(fp), KEYS, "03_NORMALISATION")
    assert steps == ["03_NORMALISATION"]
    assert config["00_GENERAL"]["Setup"]["param_fp"] == "Parameter_Files/00_GENERAL_Parameters.json"
    assert config["03_NORMALISATION"]["Data"] == {"data_origin": "data_02.tsv", "data_processed": "data_03.tsv"}
    assert config["03_NORMALISATION"]["F01"] == {"plot_int_box": "1", "outfile": "report_folder/F01.png",
                                                 "size": "(10,10)"}
    assert config["03_NORMALISATION"]["F02"] == {"plot_filter_mask": "0"}


def test_config_dict_all_and_unknown_step(tmp_path):
    fp = tmp_path / "Config_evaluation.txt"
    fp.write_text(CONFIG)
    assert qa.get_config_dict(str(fp), KEYS, "All")[1] == ["03_NORMALISATION", "05_CORRECTION"]
    assert qa.get_config_dict(str(fp), KEYS, "04_IMPUTATION")[1] == []

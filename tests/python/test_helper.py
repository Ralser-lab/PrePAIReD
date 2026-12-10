"""
Unit tests for modules_python/module_helper.py: the I/O and utility functions
used by every Python module (loading inputs, init_module/close_module, masks,
log file, small numeric helpers).
"""
import json
import os
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest

import module_helper as helper
from conftest import GENERAL_PARAMETERS, MODULES_PY
from synthetic import make_dataset, write_step_input


@pytest.fixture
def ds():
    return make_dataset(n_precursors=20, n_batches=2, per_batch=4, missing_rate=0.1)


@pytest.fixture
def step(ds, tmp_path):
    """Inputs of a step as written by the previous step + parameter file + log file."""
    paths = write_step_input(ds, str(tmp_path / "in"), counter="02")
    paths["params"] = str(tmp_path / "03_NORMALISATION_Parameters.json")
    with open(paths["params"], "w") as fh:
        json.dump({**GENERAL_PARAMETERS, "normalization_method": "median"}, fh)
    paths["log"] = str(tmp_path / "step_log.txt")
    open(paths["log"], "w").close()
    paths["out"] = str(tmp_path / "out")
    os.makedirs(paths["out"])
    return paths


def init_kwargs(step, **kwargs):
    return dict(skip_parser=True, data_df_fp=step["data"], param_fp=step["params"], out_dir_fp=step["out"],
                meta_df_fp=step["metadata"], log_file=step["log"], idmap_fp=step["id_mapping"],
                counter=3, outname="data_03.tsv", **kwargs)


def read_text(path):
    with open(path) as fh:
        return fh.read()


# --------------------------------------------------------------------------- #
# import                                                                      #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("module", ["module_helper", "module_quality_assessment"])
def test_import_works_without_tkinter(module):
    # tkinter blocked: any import of it at module level raises ImportError
    code = (f"import sys; sys.modules['tkinter'] = None; sys.path.insert(0, {MODULES_PY!r}); "
            f"import {module}; print(any(m.startswith('tkinter.') for m in sys.modules))")
    proc = subprocess.run([sys.executable, "-B", "-c", code], capture_output=True, text=True,
                          env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg"), timeout=120)
    assert proc.returncode == 0, proc.stderr
    assert proc.stdout.strip() == "False"


# --------------------------------------------------------------------------- #
# load_data / load_parameters / load_id_mapping / load_mask                   #
# --------------------------------------------------------------------------- #
def test_load_data_uses_first_column_as_index(ds, step):
    data = helper.load_data(step["data"])
    assert data.index.name == "Precursor.Id"
    pd.testing.assert_frame_equal(data, ds.data)


def test_load_parameters_reads_json_types(tmp_path):
    fp = tmp_path / "p.json"
    fp.write_text(json.dumps({"seed": 42, "flag": 1, "cols": ["MS.Batch"], "none": None, "x": 0.5}))
    p = helper.load_parameters(str(fp))
    assert p == {"seed": 42, "flag": 1, "cols": ["MS.Batch"], "none": None, "x": 0.5}
    assert p["flag"] == True  # noqa: E712  (1/0 are used as switches)


def test_load_id_mapping_and_masks(ds, step):
    pd.testing.assert_frame_equal(helper.load_id_mapping(step["id_mapping"]), ds.id_mapping)
    mask = helper.load_mask(step["data"])
    assert mask.index.name == "Precursor.Id"
    pd.testing.assert_frame_equal(mask, ds.mask)
    description = helper.load_mask_description(step["data"])
    assert description.index.name == "filter"
    pd.testing.assert_frame_equal(description, ds.mask_description)


# --------------------------------------------------------------------------- #
# load_metadata                                                               #
# --------------------------------------------------------------------------- #
def metadata_with_gaps(ds):
    """Metadata with one sample not measured yet (no file name)."""
    metadata = ds.metadata.copy()
    metadata.loc[2, "File.Name"] = np.nan
    return metadata


@pytest.mark.parametrize("ext, sep", [(".tsv", "\t"), (".txt", "\t"), (".csv", ",")])
def test_load_metadata_text_formats_drop_rows_without_filename(ext, sep, ds, tmp_path):
    fp = str(tmp_path / f"MS_setup{ext}")
    metadata_with_gaps(ds).to_csv(fp, sep=sep, index=False)
    metadata, log = helper.load_metadata(fp)
    assert len(metadata) == len(ds.metadata) - 1
    assert ds.metadata.loc[2, "Sample.Name"] not in metadata["Sample.Name"].tolist()
    assert list(metadata.columns) == list(ds.metadata.columns)
    assert "Metadata loaded successfully" in log
    assert "###" not in log


def test_load_metadata_excel_sheet(ds, tmp_path):
    fp = str(tmp_path / "MS_setup.xlsx")
    with pd.ExcelWriter(fp) as writer:
        pd.DataFrame({"other": [1]}).to_excel(writer, sheet_name="Sheet1", index=False)
        metadata_with_gaps(ds).to_excel(writer, sheet_name="Samples", index=False)
    metadata, log = helper.load_metadata(fp, metadata_sheet="Samples")
    assert len(metadata) == len(ds.metadata) - 1
    assert metadata["Sample.Name"].tolist() == ds.metadata["Sample.Name"].drop(2).tolist()
    assert "###" not in log


def test_load_metadata_excel_missing_sheet_returns_error(ds, tmp_path):
    fp = str(tmp_path / "MS_setup.xlsx")
    ds.metadata.to_excel(fp, sheet_name="Sheet1", index=False)
    metadata, log = helper.load_metadata(fp, metadata_sheet="Samples")
    assert metadata is None
    assert "###ERROR### Metadata file " + fp + " does not contain provided metadata_sheet Samples" in log


def test_load_metadata_unknown_file_type_returns_error(ds, tmp_path):
    fp = str(tmp_path / "MS_setup.json")
    ds.metadata.to_json(fp)
    metadata, log = helper.load_metadata(fp)
    assert metadata is None
    assert "###ERROR### Please implement how how to read metadata of filetype" in log


def test_load_metadata_missing_filename_column_warns_and_keeps_rows(ds, tmp_path):
    fp = str(tmp_path / "MS_setup.tsv")
    metadata_with_gaps(ds).to_csv(fp, sep="\t", index=False)
    metadata, log = helper.load_metadata(fp, filename_col="Run")
    assert len(metadata) == len(ds.metadata)  # nothing dropped
    assert "###WARNING### Column Run not found in metadata columns." in log
    assert "###ERROR###" not in log


def test_load_metadata_missing_filename_column_warning_on_own_line(ds, tmp_path):
    fp = str(tmp_path / "MS_setup.tsv")
    ds.metadata.to_csv(fp, sep="\t", index=False)
    _, log = helper.load_metadata(fp, filename_col="Run")
    warning_line = [line for line in log.splitlines() if "###WARNING###" in line][0]
    assert warning_line.endswith("not found in metadata columns.")
    assert log.endswith("\n")


def test_load_metadata_encoding(tmp_path):
    fp = str(tmp_path / "MS_setup.tsv")
    pd.DataFrame({"File.Name": ["a.raw"], "Sample.Name": ["Probe_µ_ä"]}) \
        .to_csv(fp, sep="\t", index=False, encoding="latin-1")
    metadata, _ = helper.load_metadata(fp, encoding="latin-1")
    assert metadata["Sample.Name"].iloc[0] == "Probe_µ_ä"


# --------------------------------------------------------------------------- #
# parser                                                                      #
# --------------------------------------------------------------------------- #
def test_parser_arguments_as_called_by_nextflow(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["module.py", "-d", "C:\\in\\data_02.tsv", "-p", "p.json", "-o", ".",
                                      "-m", "MS_setup.tsv", "-l", "step_log.txt", "-i", "id_mapping.tsv",
                                      "-c", "03"])
    result = helper.get_parser_arguments(helper.get_parser())
    assert result == ("C:/in/data_02.tsv", "p.json", ".", "MS_setup.tsv", "step_log.txt",
                      "id_mapping.tsv", 3, "data_03.tsv")


def test_parser_optional_arguments_default_to_empty(monkeypatch):
    monkeypatch.setattr(sys, "argv", ["module.py", "-d", "d.tsv", "-p", "p.json", "-o", "out", "-l", "log.txt"])
    _, _, _, meta, _, idmap, counter, outname = helper.get_parser_arguments(helper.get_parser())
    assert (meta, idmap, counter, outname) == ("", "", 0, "data_00.tsv")


# --------------------------------------------------------------------------- #
# init_module                                                                 #
# --------------------------------------------------------------------------- #
def test_init_module_with_explicit_paths(ds, step):
    (data, parameters, id_mapping, seed, module_output, metadata, mask, description,
     out_dir, outname, log_file, counter) = helper.init_module(
        "NORMALISATION", get_metadata=True, get_id_mapping=True, get_mask=True, **init_kwargs(step))

    pd.testing.assert_frame_equal(data, ds.data)
    pd.testing.assert_frame_equal(id_mapping, ds.id_mapping)
    pd.testing.assert_frame_equal(mask, ds.mask)
    pd.testing.assert_frame_equal(description, ds.mask_description)
    assert metadata["Sample.Name"].tolist() == ds.metadata["Sample.Name"].tolist()
    # seed = seed + counter, written back to the parameters and set for numpy
    assert seed == 45 and parameters["seed"] == 45
    assert parameters["normalization_method"] == "median"
    first = np.random.rand()
    np.random.seed(45)
    assert first == np.random.rand()
    assert (out_dir, outname, log_file, counter) == (step["out"], "data_03.tsv", step["log"], 3)

    assert "NORMALISATION started." in module_output
    assert "Counter of the run: 03." in module_output
    assert "normalization_method" in module_output
    assert "Metadata loaded successfully" in module_output
    log = read_text(step["log"])
    for message in ["Loading input file " + step["data"], "Parameters loaded successfully",
                    "ID mapping loaded successfully", "Seed was fixed to 45.", "Mask loaded successfully"]:
        assert message in log


def test_init_module_skips_optional_inputs(step):
    result = helper.init_module("NORMALISATION", **init_kwargs(step))
    _, _, id_mapping, _, _, metadata, mask, description, *_ = result
    assert id_mapping == [] and metadata == [] and mask == [] and description == []


def test_init_module_return_data_fp_only(step):
    result = helper.init_module("FILTERING_LONG", return_data_fp_only=True, **init_kwargs(step))
    assert result[0] == step["data"]
    assert "Input file set to " + step["data"] in read_text(step["log"])


@pytest.mark.parametrize("missing, get_metadata, get_id_mapping", [
    ("data_df_fp", False, False), ("param_fp", False, False), ("out_dir_fp", False, False),
    ("log_file", False, False), ("counter", False, False), ("outname", False, False),
    ("meta_df_fp", True, False), ("idmap_fp", False, True),
])
def test_init_module_skip_parser_requires_paths(missing, get_metadata, get_id_mapping, step):
    kwargs = init_kwargs(step)
    kwargs[missing] = None
    with pytest.raises(ValueError, match=f"###ERROR###: {missing} required."):
        helper.init_module("NORMALISATION", get_metadata=get_metadata, get_id_mapping=get_id_mapping, **kwargs)


def test_init_module_skip_parser_accepts_counter_zero(step):
    # as the command line (default 0): only a missing counter is rejected
    kwargs = init_kwargs(step)
    kwargs.update(counter=0, outname="data_00.tsv")
    result = helper.init_module("NORMALISATION", **kwargs)
    assert result[-1] == 0


def test_init_module_optional_paths_not_needed_when_not_loaded(step):
    kwargs = init_kwargs(step)
    kwargs["meta_df_fp"] = kwargs["idmap_fp"] = None
    helper.init_module("NORMALISATION", **kwargs)  # no error


# --------------------------------------------------------------------------- #
# mask description                                                            #
# --------------------------------------------------------------------------- #
def test_create_mask_description_matches_filtering_long():
    import synthetic_filtering_long as syn_long
    description, later = helper.create_mask_description(values_col="Precursor.Normalised")
    # same as the description FILTERING_LONG built before (index filter, float32, Imputed 0.99, sorted)
    pd.testing.assert_frame_equal(description, syn_long.mask_description_like_main("Precursor.Normalised"))
    assert later == syn_long.LATER_MODULE_FILTERS
    # names looked up by later modules
    assert {"Normalisation Factors", "Imputed", "sample missingness", "precursor missingness"} <= set(description.index)


def test_create_mask_description_min_values_and_filtering_matrix():
    description, later = helper.create_mask_description(min_peptides=2, min_precursors=3)
    assert {"Min. 2 Peptides", "Min. 3 Precursors"} <= set(later) <= set(description.index)
    # create_filtering_matrix uses the same description
    report = pd.DataFrame({"Precursor.Id": ["a", "b"], "File.Name": ["r1", "r1"], "Precursor.Quantity": [1.0, 2.0]})
    metadata = pd.DataFrame({"filename": ["r1"]})
    _, matrix_description, _ = helper.create_filtering_matrix(report, metadata, min_peptides=2, min_precursors=3)
    pd.testing.assert_frame_equal(matrix_description, description)


# --------------------------------------------------------------------------- #
# close_module / save_*                                                       #
# --------------------------------------------------------------------------- #
def test_save_mask_and_description_file_and_index_names(ds, tmp_path):
    helper.save_mask(ds.mask, str(tmp_path), "data_04.tsv")
    helper.save_mask_description(ds.mask_description, str(tmp_path), "data_04.tsv")
    assert sorted(os.listdir(tmp_path)) == ["data_04_mask.tsv", "data_04_mask_description.tsv"]
    assert read_text(tmp_path / "data_04_mask.tsv").split("\t")[0] == "Precursor.Id"
    assert read_text(tmp_path / "data_04_mask_description.tsv").split("\t")[0] == "filter"
    pd.testing.assert_frame_equal(helper.load_mask(str(tmp_path / "data_04.tsv")), ds.mask)
    pd.testing.assert_frame_equal(helper.load_mask_description(str(tmp_path / "data_04.tsv")),
                                  ds.mask_description)


def test_close_module_writes_data_and_mask(ds, step):
    helper.close_module(ds.data, ds.mask, ds.mask_description, step["log"], "module log\n",
                        step["out"], "data_03.tsv", mask=True, exit_module=False)
    assert sorted(os.listdir(step["out"])) == ["data_03.tsv", "data_03_mask.tsv", "data_03_mask_description.tsv"]
    data = helper.load_data(os.path.join(step["out"], "data_03.tsv"))
    assert data.index.name == "Precursor.Id"
    pd.testing.assert_frame_equal(data, ds.data)
    assert read_text(step["log"]) == "module log\n"


def test_close_module_without_mask_writes_only_data(ds, step):
    helper.close_module(ds.data, [], [], step["log"], "", step["out"], "data_03.tsv", exit_module=False)
    assert os.listdir(step["out"]) == ["data_03.tsv"]


def test_close_module_exits_with_zero_and_logs_finish(ds, step):
    with pytest.raises(SystemExit) as exit_info:
        helper.close_module(ds.data, ds.mask, ds.mask_description, step["log"], "",
                            step["out"], "data_03.tsv", mask=True)
    assert exit_info.value.code == 0
    log = read_text(step["log"])
    assert "Processed data saved successfully to " + os.path.join(step["out"], "data_03.tsv") in log
    assert "Mask saved successfully" in log
    assert "Module finished as expected." in log


def test_close_module_empty_data_fails_with_error(ds, step):
    with pytest.raises(SystemExit) as exit_info:
        helper.close_module(ds.data.iloc[:0], ds.mask, ds.mask_description, step["log"], "",
                            step["out"], "data_03.tsv", mask=True, exit_module=False)
    assert "###ERROR###: Processed data are empty" in str(exit_info.value.code)
    assert "###ERROR###: Processed data are empty" in read_text(step["log"])
    assert os.listdir(step["out"]) == []


# --------------------------------------------------------------------------- #
# logger, seed, small numeric helpers                                         #
# --------------------------------------------------------------------------- #
def test_logger_appends(tmp_path):
    fp = str(tmp_path / "log.txt")
    with open(fp, "w") as fh:
        fh.write("first\n")
    helper.logger(fp, "second\n")
    helper.logger(fp, "third")
    assert read_text(fp) == "first\nsecond\nthird"


def test_get_seed_adds_counter():
    assert helper.get_seed({"seed": 42}, 5) == 47


def test_mad_known_values_and_nan():
    assert helper.mad(np.array([1.0, 2, 3, 4, 100])) == 1.0
    assert helper.mad(np.array([1.0, np.nan, 3, 5])) == 2.0
    assert helper.mad(np.array([7.0, 7, 7])) == 0.0


def test_unlog_transform_known_values():
    df = pd.DataFrame({"a": [1.0, 3.0, np.nan], "b": [10.0, 0.0, -1.0]})
    result = helper.unlog_transform(df)
    expected = pd.DataFrame({"a": [2.0, 8.0, np.nan], "b": [1024.0, 0.0, 0.5]})
    # a log value of 0 (= intensity 1) is written as 0 ("preserve zeros")
    pd.testing.assert_frame_equal(result, expected)
    np.testing.assert_allclose(helper.unlog_transform(pd.DataFrame({"x": [2.0]}), base=10), [[100.0]])


@pytest.mark.parametrize("base", [0, 1, -2])
def test_unlog_transform_rejects_invalid_base(base):
    with pytest.raises(ValueError, match="Base must be greater than 0"):
        helper.unlog_transform(pd.DataFrame({"x": [1.0]}), base=base)


def test_unlog_inverts_log_transform():
    df = pd.DataFrame({"a": [2.0, 8.0, 1024.0], "b": [3.0, np.nan, 0.5]})
    logged = np.log2(df)
    pd.testing.assert_frame_equal(helper.unlog_transform(logged), df)

"""
Contract tests for the SUMMARISATION step: every method is run as a script,
exactly as nextflow.nf calls it, and the output files are checked against
what the next step expects:
    data_XX.tsv (proteins x samples, index name = protein_col),
    data_XX_unlog.tsv (2^data, index name = protein_col),
    data_XX_precursors_unlog.tsv (2^input, index name Precursor.Id),
    data_XX_mask.tsv (unchanged precursor mask, index name Precursor.Id),
    data_XX_mask_description.tsv (index name filter),
    id_mapping.tsv with column "Summarisation" (Python topN methods),
    no ###ERROR### in step_log.txt.
Input: parallel precursors (log2 value = precursor level + protein profile),
so the protein values are known exactly.
"""
import os

import numpy as np
import pandas as pd
import pytest

from conftest import requires_rscript, run_module
from synthetic_summarisation import expected_sum, make_parallel_dataset
from synthetic import write_step_input

TOPN = {"top_n_peptides": 3, "weights": None, "min_peptides": 1, "seq_col": "Precursor.Id"}
R_PARAMETERS = {"feature_col": "Precursor.Id", "min_feat_per_prot": 1}

METHODS = [
    pytest.param("python", {**TOPN, "summarization_method": m}, id=f"py-{m}")
    for m in ("mean", "gmean", "hmean", "aligned")
] + [
    pytest.param("python", {"seq_col": "Precursor.Id", "summarization_method": "sum"}, id="py-sum"),
] + [
    pytest.param("R", {**R_PARAMETERS, "summarization_method": m}, id=f"R-{m}", marks=requires_rscript)
    for m in ("fastmaxlfq", "medianpolish", "plm")
]

# protein value for parallel precursors with all precursors used
# (top_n_peptides = 3 >= precursors per protein)
EXPECTED_LEVEL = {
    "mean": lambda levels: np.log2((2.0 ** levels).mean()),
    "gmean": np.mean,
    "hmean": lambda levels: np.log2(len(levels) / (2.0 ** -levels).sum()),
    "aligned": np.mean,
    "sum": lambda levels: np.log2((2.0 ** levels).sum()),
    "fastmaxlfq": np.mean,
    "medianpolish": np.median,
    "plm": np.mean,
}


@pytest.fixture
def dataset():
    return make_parallel_dataset(precursors_per_protein=(3, 3, 2, 1, 3))


def expected_proteins(ds, method, protein_col="Protein.Group"):
    proteins = ds.id_mapping.set_index("Precursor.Id")[protein_col]
    rows = {}
    for protein_group, levels in ds.levels.groupby(ds.id_mapping["Protein.Group"].to_numpy()):
        rows[proteins[levels.index[0]]] = EXPECTED_LEVEL[method](levels.to_numpy()) + ds.profiles.loc[protein_group]
    return pd.DataFrame(rows).T


def check_outputs(run, ds, protein_col="Protein.Group"):
    assert run.returncode == 0, run.log + run.stdout
    assert "###ERROR###" not in run.log, run.log

    data = run.read()
    unlog = run.read("_unlog")
    precursors_unlog = run.read("_precursors_unlog")
    mask = run.read("_mask")
    description = run.read("_mask_description")

    # index names: protein tables get protein_col, precursor tables keep Precursor.Id
    assert run.first_header_field() == protein_col
    assert run.first_header_field("_unlog") == protein_col
    assert run.first_header_field("_precursors_unlog") == "Precursor.Id"
    assert run.first_header_field("_mask") == "Precursor.Id"
    assert run.first_header_field("_mask_description") == "filter"

    # one row per protein, same samples
    proteins = ds.id_mapping.drop_duplicates(protein_col)[protein_col]
    assert sorted(data.index) == sorted(proteins)
    assert list(data.columns) == list(ds.data.columns)
    assert np.isfinite(data.to_numpy()).all()

    # unlogged tables
    pd.testing.assert_frame_equal(unlog, 2.0 ** data, check_names=False, rtol=1e-9)
    pd.testing.assert_frame_equal(precursors_unlog, 2.0 ** ds.data, check_names=False, rtol=1e-9)

    # mask and description handed on unchanged (R writes 1/0, Python 1.0/0.0)
    pd.testing.assert_frame_equal(mask, ds.mask, check_names=False, check_dtype=False)
    pd.testing.assert_frame_equal(description, ds.mask_description, check_names=False, check_dtype=False)
    return data


@pytest.mark.parametrize("language, parameters", METHODS)
def test_summarisation_method_output_contract(language, parameters, dataset, tmp_path):
    inputs = write_step_input(dataset, str(tmp_path / "in"), counter="01")
    run = run_module(language, "summarisation", inputs, parameters, str(tmp_path))
    data = check_outputs(run, dataset)
    method = parameters["summarization_method"]
    expected = expected_proteins(dataset, method)
    pd.testing.assert_frame_equal(data.loc[expected.index], expected, check_names=False, atol=1e-6)


@pytest.mark.parametrize("method", ["mean", "aligned"])
def test_python_topn_writes_id_mapping_with_summarisation_flags(method, dataset, tmp_path):
    inputs = write_step_input(dataset, str(tmp_path / "in"), counter="01")
    parameters = {**TOPN, "summarization_method": method, "top_n_peptides": 2}
    run = run_module("python", "summarisation", inputs, parameters, str(tmp_path))
    check_outputs(run, dataset)

    id_mapping_fp = os.path.join(run.out_dir, "id_mapping.tsv")
    with open(id_mapping_fp) as fh:
        assert fh.readline().split("\t")[0] == "Precursor.Id"
    id_mapping = pd.read_csv(id_mapping_fp, sep="\t", index_col=0)
    assert list(id_mapping.index) == list(dataset.id_mapping["Precursor.Id"])
    # the 2 most abundant precursors per protein (k = 0, 1) are used
    expected = [1 if k in "01" else 0 for k in id_mapping.index.str[-3]]
    assert id_mapping["Summarisation"].tolist() == expected
    # other columns kept
    assert {"Protein.Group", "Stripped.Sequence", "Peptide.Id", "Genes"} <= set(id_mapping.columns)


def test_python_min_peptides_drops_proteins_and_flags_precursors(dataset, tmp_path):
    inputs = write_step_input(dataset, str(tmp_path / "in"), counter="01")
    parameters = {**TOPN, "summarization_method": "aligned", "min_peptides": 3}
    run = run_module("python", "summarisation", inputs, parameters, str(tmp_path))
    assert run.returncode == 0, run.log + run.stdout
    data = run.read()
    # proteins with 2 and 1 precursor(s) are dropped
    assert list(data.index) == ["P00000", "P00001", "P00004"]
    id_mapping = pd.read_csv(os.path.join(run.out_dir, "id_mapping.tsv"), sep="\t", index_col=0)
    dropped = id_mapping["Protein.Group"].isin(["P00002", "P00003"])
    assert (id_mapping.loc[dropped, "Summarisation"] == -1).all()
    assert (id_mapping.loc[~dropped, "Summarisation"] == 1).all()


@pytest.mark.parametrize("language, parameters", [
    pytest.param("python", {**TOPN, "summarization_method": "aligned"}, id="py-aligned"),
    pytest.param("python", {"seq_col": "Precursor.Id", "summarization_method": "sum"}, id="py-sum"),
    pytest.param("R", {**R_PARAMETERS, "summarization_method": "medianpolish"},
                 id="R-medianpolish", marks=requires_rscript),
    pytest.param("R", {**R_PARAMETERS, "summarization_method": "fastmaxlfq"},
                 id="R-fastmaxlfq", marks=requires_rscript),
])
def test_non_default_protein_col(language, parameters, dataset, tmp_path):
    inputs = write_step_input(dataset, str(tmp_path / "in"), counter="01")
    run = run_module(language, "summarisation", inputs, {**parameters, "protein_col": "Genes"}, str(tmp_path))
    data = check_outputs(run, dataset, protein_col="Genes")
    assert all(name.startswith("GP") for name in data.index)
    expected = expected_proteins(dataset, parameters["summarization_method"], protein_col="Genes")
    pd.testing.assert_frame_equal(data.loc[expected.index], expected, check_names=False, atol=1e-6)
    if language == "python":
        assert "Genes" in run.log


def test_python_sum_with_missing_values(tmp_path):
    ds = make_parallel_dataset(precursors_per_protein=(3, 2, 1))
    ds.data.iloc[0, 0] = np.nan
    ds.data.iloc[3:5, 1] = np.nan  # protein P00001 missing in S02
    ds.mask = ds.data.notna().astype(float)
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module("python", "summarisation", inputs,
                     {"seq_col": "Precursor.Id", "summarization_method": "sum"}, str(tmp_path))
    assert run.returncode == 0, run.log + run.stdout
    data = run.read()
    pd.testing.assert_frame_equal(data, expected_sum(ds), check_names=False)
    assert np.isnan(data.loc["P00001", "S02"])
    assert np.isnan(run.read("_unlog").loc["P00001", "S02"])


# --------------------------------------------------------------------------- #
# error cases: the step must fail (exit code != 0 or ###ERROR### in the log,  #
# both make nextflow.nf stop)                                                 #
# --------------------------------------------------------------------------- #
def run_failing(language, parameters, ds, tmp_path):
    inputs = write_step_input(ds, str(tmp_path / "in"), counter="01")
    run = run_module(language, "summarisation", inputs, parameters, str(tmp_path))
    assert run.returncode != 0 or "###ERROR###" in run.log, run.log + run.stdout
    return run


@pytest.mark.parametrize("method", ["aligned", "sum"])
@pytest.mark.parametrize("missing", ["protein_col", "seq_col"])
def test_python_missing_mapping_column_fails(method, missing, dataset, tmp_path):
    parameters = {**TOPN, "summarization_method": method, missing: "NotAColumn"}
    run = run_failing("python", parameters, dataset, tmp_path)
    assert run.returncode != 0
    error_line = [l for l in run.log.splitlines() if "###ERROR###" in l]
    assert error_line and f"Column 'NotAColumn' ({missing}) not found in id_mapping" in error_line[0], run.log
    # error on its own line: the next log text is not glued to it
    assert run.log.split("###ERROR###", 1)[1].split("\n", 1)[0].endswith(".")
    assert not os.path.exists(run.output())
    assert not os.path.exists(run.output("_unlog"))


@pytest.mark.parametrize("method", ["aligned", "sum"])
def test_python_no_overlap_between_data_and_id_mapping_fails(method, dataset, tmp_path):
    dataset.id_mapping["Precursor.Id"] = "OTHER_" + dataset.id_mapping["Precursor.Id"]
    run = run_failing("python", {**TOPN, "summarization_method": method}, dataset, tmp_path)
    assert run.returncode != 0
    assert "###ERROR###" in run.log


@requires_rscript
@pytest.mark.parametrize("missing", ["protein_col", "feature_col"])
def test_R_missing_mapping_column_fails(missing, dataset, tmp_path):
    parameters = {**R_PARAMETERS, "summarization_method": "medianpolish", missing: "NotAColumn"}
    run = run_failing("R", parameters, dataset, tmp_path)
    assert run.returncode != 0
    assert "do not exist in id mapping file" in run.stdout
    assert not os.path.exists(run.output())


@requires_rscript
def test_R_no_overlap_between_data_and_id_mapping_fails(dataset, tmp_path):
    dataset.id_mapping["Precursor.Id"] = "OTHER_" + dataset.id_mapping["Precursor.Id"]
    run = run_failing("R", {**R_PARAMETERS, "summarization_method": "fastmaxlfq"}, dataset, tmp_path)
    assert run.returncode != 0
    assert "No overlap between row names of data and feature ids" in run.stdout


@requires_rscript
def test_R_plm_with_missing_values_fails(dataset, tmp_path):
    dataset.data.iloc[0, 0] = np.nan
    dataset.mask = dataset.data.notna().astype(float)
    run = run_failing("R", {**R_PARAMETERS, "summarization_method": "plm"}, dataset, tmp_path)
    assert run.returncode != 0
    assert "###ERROR###" in run.log
    assert "PLM does not tolerate NAs" in run.log


@requires_rscript
@pytest.mark.parametrize("method", ["medianpolish", "fastmaxlfq", "plm"])
def test_R_min_feat_per_prot_sets_proteins_missing(method, dataset, tmp_path):
    inputs = write_step_input(dataset, str(tmp_path / "in"), counter="01")
    run = run_module("R", "summarisation", inputs,
                     {**R_PARAMETERS, "summarization_method": method, "min_feat_per_prot": 3}, str(tmp_path))
    assert run.returncode == 0, run.log + run.stdout
    data = run.read()
    # proteins with fewer than 3 features in every sample have no value left: removed, listed in the log
    assert "P00002" not in data.index and "P00003" not in data.index
    assert data.loc[["P00000", "P00001", "P00004"]].notna().all().all()
    assert "2 protein(s) without any value removed (min_feat_per_prot = 3): P00002, P00003" in run.log, run.log
    assert list(run.read("_unlog").index) == list(data.index)


@requires_rscript
def test_R_no_protein_left_fails(dataset, tmp_path):
    inputs = write_step_input(dataset, str(tmp_path / "in"), counter="01")
    run = run_module("R", "summarisation", inputs,
                     {**R_PARAMETERS, "summarization_method": "medianpolish", "min_feat_per_prot": 100}, str(tmp_path))
    assert run.returncode != 0
    assert "No protein with any value left after summarisation" in run.log + run.stdout
    assert not os.path.exists(run.output())

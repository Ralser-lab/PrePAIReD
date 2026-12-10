"""
Cross-language contract of the TSV files passed between the Python and R modules:
a file written by pandas (DataFrame.to_csv(sep="\\t")) must be read identically by
R read_tsv_pd() and vice versa (R write_tsv_pd() -> pandas.read_csv(sep="\\t", index_col=0)).

Ids are chosen to break naive readers: quotes, tabs, '#', apostrophes, leading zeros.
"""
import os
import subprocess

import numpy as np
import pandas as pd
import pytest

from conftest import MODULES_R, requires_rscript
from synthetic import make_dataset

pytestmark = requires_rscript

# R side: read with read_tsv_pd() and write again with write_tsv_pd()
# (index name taken from the attribute set by read_tsv_pd, as in the modules)
R_PASS_THROUGH = """
args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages(source(file.path(args[1], "helper_functions_R.R")))
df <- read_tsv_pd(args[2])
write_tsv_pd(df, args[3])
cat("INDEX_NAME=", if (is.null(attr(df, "index_name"))) "<none>" else attr(df, "index_name"), "\\n", sep = "")
cat("ROWNAMES=", paste(sprintf("[%s]", rownames(df)), collapse = ""), "\\n", sep = "")
"""

# R side: build a data frame in R and write it
R_WRITE = """
args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages(source(file.path(args[1], "helper_functions_R.R")))
df <- data.frame(`S"1` = c(1.5, NA, 3, 4, 5), S2 = c(NA, 2.25, -0.5, 1e6, 0),
                 txt = c("a\\tb", 'q"x', "#c", "it's", NA), check.names = FALSE)
rownames(df) <- c('PEP"A"K2', "PEP\\tB2", "PEP#C2", "PEP'D2", "007")
index_name <- if (args[3] == "none") NULL else args[3]
write_tsv_pd(df, args[2], index_name = index_name)
"""

TRICKY_IDS = ['PEP"A"K2', "PEP\tB2", "PEP#C2", "PEP'D2", "007"]


def tricky_frame(index_name="Precursor.Id"):
    return pd.DataFrame(
        {'S"1': [1.5, np.nan, 3, 4, 5], "S2": [np.nan, 2.25, -0.5, 1e6, 0],
         "txt": ["a\tb", 'q"x', "#c", "it's", np.nan]},
        index=pd.Index(TRICKY_IDS, name=index_name))


def run_r(code, tmp_path, *args):
    script = tmp_path / "script.R"
    script.write_text(code)
    proc = subprocess.run(["Rscript", "--vanilla", str(script), MODULES_R, *map(str, args)],
                          capture_output=True, text=True, timeout=120)
    assert proc.returncode == 0, proc.stdout + proc.stderr
    return proc.stdout


def read_pd(path):
    return pd.read_csv(path, sep="\t", index_col=0)


def assert_frames_equal(result, expected):
    # R writes 5 / 0 for whole numbers: compare values, not dtypes
    pd.testing.assert_frame_equal(result, expected, check_dtype=False)


# --------------------------------------------------------------------------- #
# R -> pandas                                                                 #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("index_name", ["Precursor.Id", "filter"])
def test_r_written_file_reads_identically_in_pandas(index_name, tmp_path):
    out = tmp_path / "from_r.tsv"
    run_r(R_WRITE, tmp_path, out, index_name)
    result = read_pd(out)
    assert result.index.name == index_name
    assert_frames_equal(result, tricky_frame(index_name))


def test_r_written_file_without_index_name_has_no_index_name_in_pandas(tmp_path):
    out = tmp_path / "from_r.tsv"
    run_r(R_WRITE, tmp_path, out, "none")
    result = read_pd(out)
    assert result.index.name is None
    assert_frames_equal(result, tricky_frame(None))


# --------------------------------------------------------------------------- #
# pandas -> R -> pandas                                                       #
# --------------------------------------------------------------------------- #
def test_pandas_file_passes_through_r_unchanged(tmp_path):
    src, dst = tmp_path / "from_pandas.tsv", tmp_path / "back.tsv"
    original = tricky_frame("Precursor.Id")
    original.to_csv(src, sep="\t")
    stdout = run_r(R_PASS_THROUGH, tmp_path, src, dst)
    assert "INDEX_NAME=Precursor.Id" in stdout
    # R sees exactly the ids pandas wrote
    assert "ROWNAMES=" + "".join(f"[{i}]" for i in TRICKY_IDS) in stdout
    assert_frames_equal(read_pd(dst), original)


def test_pandas_file_without_index_name_passes_through_r(tmp_path):
    src, dst = tmp_path / "from_pandas.tsv", tmp_path / "back.tsv"
    original = tricky_frame(None)
    original.to_csv(src, sep="\t")
    stdout = run_r(R_PASS_THROUGH, tmp_path, src, dst)
    assert "INDEX_NAME=<none>" in stdout
    result = read_pd(dst)
    assert result.index.name is None
    assert_frames_equal(result, original)


def test_pipeline_like_data_and_mask_pass_through_r(tmp_path):
    # wide data with missing values, as passed between the modules
    ds = make_dataset(n_precursors=30, n_batches=2, per_batch=4, missing_rate=0.2)
    for name, frame in [("data", ds.data), ("mask", ds.mask), ("description", ds.mask_description)]:
        src, dst = tmp_path / f"{name}.tsv", tmp_path / f"{name}_back.tsv"
        frame.to_csv(src, sep="\t")
        run_r(R_PASS_THROUGH, tmp_path, src, dst)
        result = read_pd(dst)
        assert result.index.name == frame.index.name
        # values are written with up to 15 significant digits by fwrite
        pd.testing.assert_frame_equal(result, frame, check_dtype=False, rtol=1e-12)


def test_ids_with_surrounding_spaces_pass_through_r(tmp_path):
    src, dst = tmp_path / "from_pandas.tsv", tmp_path / "back.tsv"
    original = pd.DataFrame({"S 1 ": [1.0, 2.0], "txt": [" pad ", "x"]},
                            index=pd.Index([" P1", "P2 "], name="Precursor.Id"))
    original.to_csv(src, sep="\t")
    run_r(R_PASS_THROUGH, tmp_path, src, dst)
    assert_frames_equal(read_pd(dst), original)


def test_numbers_with_surrounding_spaces_stay_numeric_in_r(tmp_path):
    # as pandas: " 30.5" and "2 " are numbers, text keeps its spaces
    src, dst = tmp_path / "spaces.tsv", tmp_path / "back.tsv"
    src.write_text("Sample.Name\tBatch\tAge\n S1\t1\t 30.5\nS2 \t2 \t41\n")
    original = pd.read_csv(src, sep="\t", index_col=0)
    assert original["Batch"].dtype.kind == "i" and original["Age"].dtype.kind == "f"
    run_r(R_PASS_THROUGH, tmp_path, src, dst)
    result = read_pd(dst)
    assert list(result.index) == [" S1", "S2 "]
    pd.testing.assert_frame_equal(result, original, check_dtype=False)

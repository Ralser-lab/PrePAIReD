"""
Contract tests for the quality assessment (QA) script, called as nextflow.nf does
after every module (from the step folder $BASE, where the module wrote data_XX.tsv):

    python module_quality_assessment.py -w . -m $BASE/<metadata> -s <XX_STEP>
                                        -e $BASE/Config_evaluation.txt --docker

The step folder contains report_folder/ (created by nextflow), Parameter_Files/,
Figures_Captions.tsv (read from the working directory with --docker) and the
data_XX.tsv files of the previous and the current step.

Every figure is wrapped in try/except by the script, so a broken figure does not
fail the run: it only prints "Error in ... Skipped.". The tests therefore check the
printed output and the produced files, not just the exit code.
"""
import json
import os
import re
import shutil
import subprocess
import sys

import numpy as np
import pytest

from conftest import GENERAL_PARAMETERS, MODULES_PY
from synthetic import make_dataset, write_step_input

QA_SCRIPT = os.path.join(MODULES_PY, "module_quality_assessment.py")

# figure keys in the order of Config_evaluation.txt and their switch
FIGURES = [
    ("F01", "plot_int_box"), ("F02", "plot_filter_mask"), ("F03", "plot_cv"),
    ("F04", "plot_pca"), ("F05", "plot_distribution"), ("F06", "plot_scatter_series"),
    ("F07", "plot_decision_boundary"), ("F08", "plot_correlation"),
    ("F09", "plot_distribution_hist"), ("F10", "plot_abundance_vs_completeness"),
    ("F11", "plot_overall_completeness"),
]

# F04 settings as in the Config_evaluation.txt written by Initialize.py
PCA_SETTINGS = {
    "NORMALISATION": {"continuous": "True", "coloring_property": "Missingness", "use_metadata_coloring": "False"},
    "CORRECTION": {"continuous": "None", "coloring_property": "None", "use_metadata_coloring": "True"},
}

# figures switched on per step (as in the example configuration)
ENABLED = {
    "NORMALISATION": {"F01", "F03", "F04", "F05", "F06"},
    "CORRECTION": {"F01", "F03", "F04"},
}

SKIPPED_LINE = re.compile(r"^Error in .*Skipped\.$", re.MULTILINE)


def config_block(step_name, origin, processed, param_fp, enabled, pca):
    lines = [f"%%%%%%%%%%{step_name}%%%%%%%%%%", "%-%-%-%",
             f"data_origin = {origin}", f"data_processed = {processed}", f"param_fp = {param_fp}"]
    for key, switch in FIGURES:
        lines += ["%-%-%-%", f"{switch} = {int(key in enabled)}", f"outfile = report_folder/{key}.png"]
        if key == "F01":
            lines.append("size = (10,10)")
        elif key == "F04":
            lines += ["outfile_A = report_folder/F04A.png", "outfile_B = report_folder/F04B.png"]
            lines += [f"{k} = {v}" for k, v in pca.items()]
        elif key == "F06":
            lines.append("plot_by = Correlation")
        elif key == "F10":
            lines += ["gridsize = 25", "n_bins = 25"]
    return lines


def build_step_folder(base, module, counter, step_parameters, general=None, enabled=None, seed=1):
    """
    Write a step folder as nextflow leaves it before the QA call.
    Returns the step name (e.g. "03_NORMALISATION").
    """
    base = str(base)
    prev = f"{int(counter) - 1:02d}"
    step_name = f"{counter}_{module}"
    ds = make_dataset(n_precursors=60, n_batches=3, per_batch=8, missing_rate=0.05, seed=seed)
    write_step_input(ds, base, counter=prev)
    processed = ds
    processed.data = ds.data - np.nanmedian(ds.data, axis=0) + np.nanmedian(ds.data)
    write_step_input(processed, base, counter=counter)
    os.replace(os.path.join(base, "Metadata.tsv"), os.path.join(base, "MS_setup.tsv"))

    general = {**GENERAL_PARAMETERS, **(general or {})}
    os.makedirs(os.path.join(base, "Parameter_Files"), exist_ok=True)
    os.makedirs(os.path.join(base, "report_folder"), exist_ok=True)
    with open(os.path.join(base, "Parameter_Files", "00_GENERAL_Parameters.json"), "w") as fh:
        json.dump(general, fh, indent=4)
    param_rel = f"Parameter_Files/{step_name}_Parameters.json"
    with open(os.path.join(base, param_rel), "w") as fh:
        json.dump({**general, **step_parameters}, fh, indent=4)
    shutil.copy(os.path.join(MODULES_PY, "Figures_Captions.tsv"), base)

    lines = ["%%%%%%%%%%00_GENERAL%%%%%%%%%%", "%-%-%-%",
             "param_fp = Parameter_Files/00_GENERAL_Parameters.json"]
    lines += config_block(step_name, f"data_{prev}.tsv", f"data_{counter}.tsv", param_rel,
                          ENABLED[module] if enabled is None else enabled, PCA_SETTINGS[module])
    with open(os.path.join(base, "Config_evaluation.txt"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return step_name


def run_qa(base, step_name, timeout=300):
    base = str(base)
    cmd = [sys.executable, "-B", QA_SCRIPT, "-w", ".", "-m", os.path.join(base, "MS_setup.tsv"),
           "-s", step_name, "-e", os.path.join(base, "Config_evaluation.txt"), "--docker"]
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg")
    proc = subprocess.run(cmd, cwd=base, capture_output=True, text=True, timeout=timeout, env=env)
    return proc.returncode, proc.stdout + proc.stderr


def figure_captions(base):
    """{figure key: caption} from report_folder/Figure_log.txt."""
    with open(os.path.join(str(base), "report_folder", "Figure_log.txt")) as fh:
        text = fh.read()
    pairs = re.findall(r"###FIGURE###: report_folder/(F\w+)\.png\n###CAPTION###: (.*)\n", text)
    return dict(pairs)


def assert_clean_run(rc, out, base, expected):
    assert rc == 0, out
    assert not SKIPPED_LINE.search(out), out
    assert "###ERROR###" not in out, out
    for key in expected:
        path = os.path.join(str(base), "report_folder", f"{key}.png")
        assert os.path.isfile(path) and os.path.getsize(path) > 0, f"{key}.png missing\n{out}"


# --------------------------------------------------------------------------- #
# NORMALISATION                                                               #
# --------------------------------------------------------------------------- #
def test_qa_normalisation_produces_all_enabled_figures(tmp_path):
    step = build_step_folder(tmp_path, "NORMALISATION", "03", {"normalization_method": "median"})
    rc, out = run_qa(tmp_path, step)
    assert_clean_run(rc, out, tmp_path, ["F01", "F03", "F04", "F04A", "F04B", "F05", "F06"])
    # switched-off figures are not drawn
    for key in ["F02", "F07", "F08", "F09", "F10", "F11"]:
        assert not (tmp_path / "report_folder" / f"{key}.png").exists()
    captions = figure_captions(tmp_path)
    assert set(captions) == {"F01", "F03", "F04", "F05", "F06"}
    assert captions["F04"].endswith("Colored according to: Missingness.")
    assert captions["F01"].endswith("Sample.Type:QC.")


def test_qa_without_sample_type_runs(tmp_path):
    # the example setup has no sample type column (null in the general parameters)
    step = build_step_folder(tmp_path, "NORMALISATION", "03", {"normalization_method": "median"},
                             general={"sample_type_column": None, "sample_type": None})
    rc, out = run_qa(tmp_path, step)
    assert_clean_run(rc, out, tmp_path, ["F01", "F03", "F04", "F04A", "F04B", "F05", "F06"])
    captions = figure_captions(tmp_path)
    assert captions["F01"].endswith(" All.")
    assert captions["F03"].endswith(" None.")


def test_qa_filter_mask_and_completeness_figures(tmp_path):
    # figures used by the filtering steps, here switched on for a later step
    step = build_step_folder(tmp_path, "NORMALISATION", "03", {"normalization_method": "median"},
                             enabled={"F02", "F10", "F11"})
    rc, out = run_qa(tmp_path, step)
    assert_clean_run(rc, out, tmp_path, ["F02", "F10", "F11"])
    assert set(figure_captions(tmp_path)) == {"F02", "F10", "F11"}


def assert_clean_exit(rc, out, message):
    # clean exit: sys.exit(1) with a ###QA_ERROR### message, no traceback
    assert rc == 1, out
    assert "###QA_ERROR###" in out and message in out, out
    assert "Traceback" not in out, out


def test_qa_unknown_step_fails(tmp_path):
    build_step_folder(tmp_path, "NORMALISATION", "03", {"normalization_method": "median"})
    rc, out = run_qa(tmp_path, "04_IMPUTATION")
    assert_clean_exit(rc, out, "Step could not be found")


def test_qa_missing_metadata_exits_cleanly(tmp_path):
    step = build_step_folder(tmp_path, "NORMALISATION", "03", {"normalization_method": "median"})
    os.remove(os.path.join(str(tmp_path), "MS_setup.tsv"))
    rc, out = run_qa(tmp_path, step)
    assert_clean_exit(rc, out, "could not be loaded")


@pytest.mark.parametrize("missing", ["data_03.tsv", "data_03_mask.tsv",
                                     "Parameter_Files/03_NORMALISATION_Parameters.json"])
def test_qa_missing_step_input_exits_cleanly(missing, tmp_path):
    step = build_step_folder(tmp_path, "NORMALISATION", "03", {"normalization_method": "median"})
    os.remove(os.path.join(str(tmp_path), missing))
    rc, out = run_qa(tmp_path, step)
    assert_clean_exit(rc, out, "could not be loaded")


def test_qa_missing_general_parameters_exits_cleanly(tmp_path):
    step = build_step_folder(tmp_path, "NORMALISATION", "03", {"normalization_method": "median"})
    os.remove(os.path.join(str(tmp_path), "Parameter_Files", "00_GENERAL_Parameters.json"))
    rc, out = run_qa(tmp_path, step)
    assert_clean_exit(rc, out, "could not be loaded")


def test_qa_f09_without_normalisation_factors_is_skipped(tmp_path):
    # F09 enabled (median_scaling) but the factor file is missing: figure skipped, QA continues
    step = build_step_folder(tmp_path, "NORMALISATION", "03", {"normalization_method": "median_scaling"},
                             enabled={"F01", "F09"})
    config = os.path.join(str(tmp_path), "Config_evaluation.txt")
    with open(config) as fh:
        text = fh.read().replace("outfile = report_folder/F09.png",
                                 "outfile = report_folder/F09.png\nnormalization_factors = Normalization_factors.tsv")
    with open(config, "w") as fh:
        fh.write(text)
    rc, out = run_qa(tmp_path, step)
    assert rc == 0, out
    assert "Error in normalisation factor plotting. Skipped." in out
    assert (tmp_path / "report_folder" / "F01.png").exists()


# --------------------------------------------------------------------------- #
# CORRECTION: coloring of the PCA                                             #
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("method", ["combat_r", "limma"])
def test_qa_correction_pca_colored_by_batch(method, tmp_path):
    step = build_step_folder(tmp_path, "CORRECTION", "05",
                             {"correct_method": method, "batch_cols_meta": ["MS.Batch"]})
    rc, out = run_qa(tmp_path, step)
    assert_clean_run(rc, out, tmp_path, ["F01", "F03", "F04", "F04A", "F04B"])
    assert "PCA colored by Missingness" not in out
    captions = figure_captions(tmp_path)
    assert captions["F04"].endswith("Colored according to: MS.Batch.")


@pytest.mark.parametrize("parameters, message", [
    pytest.param({"correct_method": "my_own_method", "batch_cols_meta": ["MS.Batch"]},
                 "correct_method 'my_own_method'", id="unknown-method"),
    pytest.param({"correct_method": "combat_r"}, "batch_cols_meta not defined.", id="no-batch_cols_meta"),
    pytest.param({"correct_method": "combat_r", "batch_cols_meta": None}, "batch_cols_meta not defined.",
                 id="batch_cols_meta-null"),
    pytest.param({"correct_method": "combat_r", "batch_cols_meta": []}, "batch_cols_meta not defined.",
                 id="batch_cols_meta-empty"),
])
def test_qa_correction_pca_falls_back_to_missingness(parameters, message, tmp_path):
    step = build_step_folder(tmp_path, "CORRECTION", "05", parameters)
    rc, out = run_qa(tmp_path, step)
    assert_clean_run(rc, out, tmp_path, ["F01", "F03", "F04", "F04A", "F04B"])
    assert message in out
    assert "PCA colored by Missingness" in out
    assert figure_captions(tmp_path)["F04"].endswith("Colored according to: Missingness.")

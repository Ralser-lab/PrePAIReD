"""
Shared pytest setup.

- makes modules_python/ importable (the modules are scripts, not a package):
  `import module_normalisation` works in every test
- run_module(): calls a module script exactly as nextflow.nf does
  (<runner> <script> -d data -p params.json -o out -m metadata -l step_log.txt -i id_mapping -c counter)
"""
import json
import os
import shutil
import subprocess
import sys
from dataclasses import dataclass

import pandas as pd
import pytest

TESTS_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(TESTS_DIR)
MODULES_PY = os.path.join(REPO_ROOT, "modules_python")
MODULES_R = os.path.join(REPO_ROOT, "modules_R")

for path in (MODULES_PY, TESTS_DIR):
    if path not in sys.path:
        sys.path.insert(0, path)

# general parameters every module expects (as written by Initialize.py)
GENERAL_PARAMETERS = {
    "metadata_sheet": "Sheet1",
    "metadata_filename_column": "File.Name",
    "metadata_encoding": "utf-8",
    "metadata_sample_column": "Sample.Name",
    "seed": 42,
    "sample_type_column": "Sample.Type",
    "sample_type": "QC",
    "protein_col": "Protein.Group",
    "precursor_col": "Precursor.Id",
    "peptide_col": "Peptide.Id",
    "input_ids_columns": None,
}


@dataclass
class ModuleRun:
    returncode: int
    stdout: str
    out_dir: str
    log: str
    counter: str

    def output(self, suffix=""):
        """Path of data_XX<suffix>.tsv in the output folder."""
        return os.path.join(self.out_dir, f"data_{self.counter}{suffix}.tsv")

    def read(self, suffix=""):
        return pd.read_csv(self.output(suffix), sep="\t", index_col=0)

    def first_header_field(self, suffix=""):
        with open(self.output(suffix)) as fh:
            return fh.readline().rstrip("\n").split("\t")[0]


def run_module(language, module, inputs, parameters, work_dir, counter="02", timeout=600):
    """
    Run modules_<language>/module_<module>.<py|R> as a subprocess.

    inputs: dict from synthetic.write_step_input(); parameters: module-specific
    parameters (merged with GENERAL_PARAMETERS).
    """
    params_fp = os.path.join(work_dir, f"{counter}_{module.upper()}_Parameters.json")
    with open(params_fp, "w") as fh:
        json.dump({**GENERAL_PARAMETERS, **parameters}, fh, indent=4)

    out_dir = os.path.join(work_dir, "out")
    os.makedirs(out_dir, exist_ok=True)
    log_fp = os.path.join(out_dir, "step_log.txt")
    open(log_fp, "w").close()

    if language == "python":
        cmd = [sys.executable, "-B", os.path.join(MODULES_PY, f"module_{module}.py")]
    elif language == "R":
        cmd = ["Rscript", "--vanilla", os.path.join(MODULES_R, f"module_{module}.R")]
    else:
        raise ValueError(language)
    cmd += ["-d", inputs["data"], "-p", params_fp, "-o", out_dir, "-m", inputs["metadata"],
            "-l", log_fp, "-i", inputs["id_mapping"], "-c", counter]

    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg")
    proc = subprocess.run(cmd, cwd=out_dir, capture_output=True, text=True, timeout=timeout, env=env)
    with open(log_fp) as fh:
        log = fh.read()
    return ModuleRun(proc.returncode, proc.stdout + proc.stderr, out_dir, log, counter)


requires_rscript = pytest.mark.skipif(shutil.which("Rscript") is None, reason="Rscript not available")

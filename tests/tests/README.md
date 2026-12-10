# Tests

Two layers, both run inside the pipeline image (same package versions as Nextflow):

| Layer | Folder | What it tests |
|---|---|---|
| Unit tests | `python/` (pytest), `R/` (testthat) | Functions of a module, imported/sourced without `main()`, on tiny synthetic data with known results |
| Contract tests | `contract/` (pytest) | A module script called exactly like `nextflow.nf` does (`-d -p -o -m -l -i -c`): exit code, output files, index names, missing values, `###ERROR###` in `step_log.txt` |

The full Nextflow run is not part of these tests.

## Run

```bash
# once: test image = pipeline image + pytest + testthat
docker build -t prepaired-tests --build-arg BASE_IMAGE=ghcr.io/ralser-lab/preprocessing:0.2.0 tests/

# all tests (from the repository root)
docker run --rm -v "$PWD":"$PWD" -w "$PWD" prepaired-tests bash tests/run_tests.sh

# only some Python tests (arguments go to pytest)
docker run --rm -v "$PWD":"$PWD" -w "$PWD" prepaired-tests bash tests/run_tests.sh -k combat
```

## Files

```
tests/
  conftest.py              makes modules_python/ importable; run_module() calls a module script
  synthetic.py             shared synthetic data sets (fixed seed) + write_step_input()
  synthetic_<module>.py    module-specific data (filtering_long: DIA-NN report, filtering_wide,
                           correction, summarisation: data with closed-form results)
  pytest.ini
  run_tests.sh             runs pytest and testthat (about 3 min in total)
  Dockerfile               test image
  python/                  unit tests:     test_filtering_long, test_filtering_wide, test_normalisation,
                           test_imputation, test_correction (incl. ComBat), test_summarisation,
                           test_helper, test_quality_assessment
  contract/                contract tests: test_<module>_cli.py for every module (Python and R methods),
                           test_quality_assessment_cli.py (QA script as called by nextflow.nf),
                           test_tsv_roundtrip_cli.py (R <-> pandas file compatibility)
  R/                       testthat: helper-setup.R, test-normalisation, test-imputation,
                           test-correction, test-summarisation, test-helper_functions
```

Test data are built in code (no `.tsv` files: they are excluded by `.gitignore`).

## Adding tests for a module

1. `python/test_<module>.py`: `import module_<module>` and test the functions.
2. `R/test-<module>.R`: `mod <- load_module("module_<module>.R")`, then `mod$<function>()`.
3. `contract/test_<module>_cli.py`: `write_step_input()` + `run_module()` per method.

## Known issues

Mark a test for a known, not yet fixed bug with `@pytest.mark.xfail(strict=True, reason="KNOWN BUG: ...")`.
Once the bug is fixed the test reports XPASS (counted as failure), so the marker cannot be forgotten.

Python: `xfail(strict=True)`; R: `skip("KNOWN BUG: ...")` (remove the skip once fixed).
List the current ones with `bash tests/run_tests.sh -rx` (XFAIL lines) and the "Skipped" block of testthat.

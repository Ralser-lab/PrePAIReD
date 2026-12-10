#!/usr/bin/env bash
# Run all tests (pytest + testthat). Needs pytest and testthat, e.g. in the
# test image built from tests/Dockerfile:
#
#   docker build -t prepaired-tests --build-arg BASE_IMAGE=ghcr.io/ralser-lab/preprocessing:0.2.0 tests/
#   docker run --rm -v "$PWD":"$PWD" -w "$PWD" prepaired-tests bash tests/run_tests.sh
#
# Extra arguments are passed to pytest, e.g.  bash tests/run_tests.sh -k combat
#
# --coverage (first argument): also measure the code coverage of modules_python/ and modules_R/
# (needs pytest-cov and covr, both in the test image). Results in coverage/:
#   coverage_python.xml, coverage_R.xml   Cobertura reports (uploaded to Codecov by the GitHub workflow)
#   html_python/index.html                Python report with the uncovered lines marked
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
export PREPAIRED_ROOT="$ROOT"
export PYTHONDONTWRITEBYTECODE=1
export MPLBACKEND=Agg
cd "$ROOT" || exit 1

coverage=0
if [ "$1" = "--coverage" ]; then
    coverage=1
    shift
    rm -rf "$ROOT/coverage"
    mkdir -p "$ROOT/coverage"
fi

echo "===== Python (pytest) ====="
if [ $coverage -eq 1 ]; then
    python -m pytest tests --cov --cov-config=tests/coverage.ini \
        --cov-report=term --cov-report=xml --cov-report=html "$@"
else
    python -m pytest tests "$@"
fi
py_status=$?

echo
echo "===== R (testthat) ====="
if [ $coverage -eq 1 ]; then
    Rscript tests/coverage_R.R
else
    Rscript -e 'res <- testthat::test_dir("tests/R", reporter = "summary", stop_on_failure = FALSE); df <- as.data.frame(res); quit(status = as.integer(sum(df$failed) > 0 || any(df$error)))'
fi
r_status=$?

echo
echo "pytest: $([ $py_status -eq 0 ] && echo PASSED || echo FAILED)   testthat: $([ $r_status -eq 0 ] && echo PASSED || echo FAILED)"
[ $py_status -eq 0 ] && [ $r_status -eq 0 ]

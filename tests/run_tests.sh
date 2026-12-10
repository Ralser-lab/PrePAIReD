#!/usr/bin/env bash
# Run all tests (pytest + testthat). Needs pytest and testthat, e.g. in the
# test image built from tests/Dockerfile:
#
#   docker build -t prepaired-tests --build-arg BASE_IMAGE=ghcr.io/ralser-lab/preprocessing:0.2.0 tests/
#   docker run --rm -v "$PWD":"$PWD" -w "$PWD" prepaired-tests bash tests/run_tests.sh
#
# Extra arguments are passed to pytest, e.g.  bash tests/run_tests.sh -k combat
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
export PREPAIRED_ROOT="$ROOT"
export PYTHONDONTWRITEBYTECODE=1
export MPLBACKEND=Agg
cd "$ROOT" || exit 1

echo "===== Python (pytest) ====="
python -m pytest tests "$@"
py_status=$?

echo
echo "===== R (testthat) ====="
Rscript -e 'res <- testthat::test_dir("tests/R", reporter = "summary", stop_on_failure = FALSE); df <- as.data.frame(res); quit(status = as.integer(sum(df$failed) > 0 || any(df$error)))'
r_status=$?

echo
echo "pytest: $([ $py_status -eq 0 ] && echo PASSED || echo FAILED)   testthat: $([ $r_status -eq 0 ] && echo PASSED || echo FAILED)"
[ $py_status -eq 0 ] && [ $r_status -eq 0 ]

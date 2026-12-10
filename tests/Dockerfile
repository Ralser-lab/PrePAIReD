# Test image: the pipeline image plus the test frameworks (pytest, testthat).
# Keeps the production image slim; build it only to run the tests.
#
#   docker build -t prepaired-tests --build-arg BASE_IMAGE=ghcr.io/ralser-lab/preprocessing:0.2.0 tests/
#
ARG BASE_IMAGE=ghcr.io/ralser-lab/preprocessing:0.2.0
FROM ${BASE_IMAGE}
RUN pip install --no-cache-dir pytest pytest-cov "coverage>=7.10" \
 && Rscript -e 'install.packages(c("testthat", "covr"), repos = "https://cloud.r-project.org")' \
 && Rscript -e 'library(testthat); library(covr)'

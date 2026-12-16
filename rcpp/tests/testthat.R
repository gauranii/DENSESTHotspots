# -----------------------------------------------------------------------------
# File:    rcpp/tests/testthat.R
# Paper:   Gauran, Park, Lim, Park, Zylstra, Peterson, Kann, Spouge (2018).
#          Biometrics 74:458-471.
# Purpose: Runs the unit tests of the Rcpp version (rcpp/tests/testthat/).
# Usage:   Rscript rcpp/tests/testthat.R   (from the repository root, inside
#          `nix develop`)
# -----------------------------------------------------------------------------

library(testthat)

runner <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
tests_dir <- file.path(dirname(normalizePath(runner)), "testthat")

# R/setup.R finds the repository from the file it is sourced from, so it is
# sourced here, before the tests.
source(file.path(tests_dir, "..", "..", "..", "R", "setup.R"))

test_dir(tests_dir, reporter = "summary", stop_on_failure = TRUE, stop_on_warning = FALSE)

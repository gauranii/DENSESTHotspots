# -----------------------------------------------------------------------------
# File:    rcpp/tests/testthat/test-rcpp.R
# Paper:   Gauran, Park, Lim, Park, Zylstra, Peterson, Kann, Spouge (2018).
#          Biometrics 74:458-471. Tables 1 and 2, Web Tables S2 to S15.
# Purpose: Unit tests of the Rcpp version: em_fit() in C++ against em_fit()
#          in R, and whole simulation replications (seed 889191 + run) with
#          the C++ EM against the R version, for runs 1 to 3 of one ZIP and
#          one ZIGP setting. The two must give identical() values.
# Inputs:  R/*.R, rcpp/src/.
# Outputs: None.
# Usage:   Rscript rcpp/tests/testthat.R
# -----------------------------------------------------------------------------

if (!exists("REPO_ROOT")) {
  stop("run the tests with rcpp/tests/testthat.R, which sources R/setup.R first")
}

# The R functions, kept apart: they call each other, never the C++ functions.
R_VERSION <- new.env(parent = globalenv())
for (file in c("zigp.R", "em.R", "cutoff.R", "fdr.R", "simulation.R")) {
  sys.source(file.path(REPO_ROOT, "R", file), envir = R_VERSION)
}

# From here on em_fit is the C++ function.
source(file.path(REPO_ROOT, "rcpp", "R", "load.R"))

# Replications compared: runs 1 to 3 of ZIP1 and ZIGP1 (Table 1, C = 5).
TEST_RUNS <- 1:3
TEST_SETTINGS <- c("ZIP1", "ZIGP1")
TEST_C <- 5

test_that("the loader replaces em_fit only, with the R arguments", {
  expect_identical(RCPP_FUNCTIONS, "em_fit")
  expect_identical(formals(em_fit), formals(R_VERSION$em_fit))
})

test_that("em_fit gives the R numbers for every model and cutoff", {
  for (name in TEST_SETTINGS) {
    setting <- SIMULATION_SETTINGS[SIMULATION_SETTINGS$setting == name, ]
    x <- simulate_labelled_counts(PAPER$n, TEST_C, setting, PAPER$seed + 1)$value
    for (model in MODELS) {
      start <- em_start(x, model)
      for (C in seq_len(max(x))) {
        expect_identical(em_fit(x, C, model, start), R_VERSION$em_fit(x, C, model, start),
                         label = paste(name, model, "C =", C))
      }
    }
  }
})

test_that("small data: few counts, the last cutoff, a missing start", {
  x <- c(0, 0, 0, 1, 1, 2, 3, 7)
  for (model in MODELS) {
    start <- em_start(x, model)
    for (C in seq_len(max(x))) {
      expect_identical(em_fit(x, C, model, start), R_VERSION$em_fit(x, C, model, start))
    }
  }
  expect_error(em_fit(x, 3, "ZIGP", c(NaN, 1, 0.1)))
  expect_error(R_VERSION$em_fit(x, 3, "ZIGP", c(NaN, 1, 0.1)))
})

test_that("simulation replications are identical to the R version", {
  for (name in TEST_SETTINGS) {
    setting <- SIMULATION_SETTINGS[SIMULATION_SETTINGS$setting == name, ]
    for (run in TEST_RUNS) {
      cpp <- simulation_replication(setting, TEST_C, run, PAPER)
      r <- R_VERSION$simulation_replication(setting, TEST_C, run, PAPER)
      expect_identical(cpp, r, label = paste(name, "run", run))
    }
  }
})

test_that("the C++ replications are the archived replications, to the last digit", {
  for (name in TEST_SETTINGS) {
    setting <- SIMULATION_SETTINGS[SIMULATION_SETTINGS$setting == name, ]
    archived <- read_exact_csv(file.path(REPO_ROOT, "archive", "simulation",
                                         paste0(name, "_C", TEST_C, ".csv.gz")))
    for (run in TEST_RUNS) {
      cpp <- simulation_replication(setting, TEST_C, run, PAPER)
      stored <- archived[archived$run == run, ]
      expect_identical(names(cpp), names(stored))
      for (column in names(cpp)) {
        same_type <- if (is.numeric(cpp[[column]])) as.double else as.character
        expect_identical(same_type(cpp[[column]]), same_type(stored[[column]]),
                         label = paste(name, "run", run, column))
      }
    }
  }
})

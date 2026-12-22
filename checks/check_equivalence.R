# -----------------------------------------------------------------------------
# File:    checks/check_equivalence.R
# Paper:   Gauran, Park, Lim, Park, Zylstra, Peterson, Kann, Spouge (2018).
#          Biometrics 74:458-471.
# Purpose: Run the original 2017 functions (FINAL R CODES.R, sourced unchanged)
#          and the functions of R/ on the same seeds and report whether their
#          results agree: the first replications of the four groups of null
#          settings of the simulation study (Tables 1-2, Web Tables S2-S15:
#          rejections, FDR, TPR and the bias of the estimates) and the six
#          protein domains (Table 3 rejections, Web Table S16 estimates).
#          One known difference is reported apart and not counted: the
#          one-stage R (and so its FDR) is every position with a local FDR
#          below the level, as in the printed tables; FINAL R CODES.R adds
#          its true and false discoveries instead.
# Inputs:  FINAL R CODES.R in the folder named by ZINULL_ORIGINAL_RUNS (the
#          original runs, not part of this repository); data/realdata.txt (or ZINULL_DATA).
# Outputs: prints one line per comparison and a summary; exit status 1 unless
#          every comparison agrees to 1e-12 with the same missing cells.
# Usage:   ZINULL_ORIGINAL_RUNS=/path/to/run/folder Rscript checks/check_equivalence.R
#          [--runs=2] [--cutoffs=5] [--cores=2]
#          --cutoffs=5,1 also checks C = 1. About 4 minutes on 2 cores with
#          the defaults, 7 with C = 1. Only the function definitions of the original file
#          are kept: its top-level script (rm(list = ls()), the 1000-run calls)
#          is skipped, library() is skipped, and xtable() records the tables
#          FDRCalculation() prints, which are what the comparison reads.
# -----------------------------------------------------------------------------

here <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(here)), "..", "R", "setup.R"))

opts <- parse_args(list(runs = 2L, cutoffs = "5", cores = 2L))
runs_dir <- Sys.getenv("ZINULL_ORIGINAL_RUNS")
if (!nzchar(runs_dir))
  stop("Set ZINULL_ORIGINAL_RUNS to the folder holding FINAL R CODES.R (not part of this repository).")
ORIGINAL_FILE <- file.path(runs_dir, "FINAL R CODES.R")
stopifnot(file.exists(ORIGINAL_FILE))
TOLERANCE <- 1e-12

#' The function definitions of the original file, in a new environment.
#' @return The environment, with library() skipped and xtable() recording
#'   every table passed to it in `printed`.
original <- function() {
  env <- new.env()
  env$printed <- list()
  env$library <- function(...) invisible(NULL)
  env$xtable <- function(x, ...) {
    env$printed[[length(env$printed) + 1]] <- x
    x
  }
  for (expr in parse(ORIGINAL_FILE)) {
    is_function <- is.call(expr) && as.character(expr[[1]]) %in% c("<-", "=") &&
      is.call(expr[[3]]) && identical(expr[[3]][[1]], as.name("function"))
    if (is_function) eval(expr, env)
  }
  env
}
ORIGINAL <- original()

quietly <- function(expr) {
  sink(nullfile())
  on.exit(sink())
  suppressWarnings(expr)
}

#' Largest absolute difference, Inf when the missing cells differ.
max_difference <- function(x, y) {
  x <- as.vector(as.matrix(x))
  y <- as.vector(as.matrix(y))
  if (length(x) != length(y) || !identical(is.na(x), is.na(y))) return(Inf)
  max(c(0, abs(x - y)), na.rm = TRUE)
}

results <- data.frame(comparison = character(), difference = numeric())
known <- data.frame(setting = character(), C = integer(), difference = numeric())
report <- function(comparison, difference) {
  cat(sprintf("%-58s max abs difference %g  %s\n", comparison, difference,
              if (difference <= TOLERANCE) "same" else "DIFFERENT"))
  results[nrow(results) + 1, ] <<- list(comparison, difference)
}

# ----- Simulation study: the original call of each group, `runs` replications -----
# A group is the ZIP setting and the two ZIGP settings that share f1 and pi0;
# the original file calls FDRCalculation() once for the ZIP setting and once
# for the two ZIGP settings, with seed 889191 + k for replication k.

groups <- unique(SIMULATION_SETTINGS[c("f1", "shift", "pi0", "eta")])
paths <- project_paths(REPO_ROOT, tempfile("check_equivalence"))
for (C in parse_index_set(opts$cutoffs)) {
  for (i in seq_len(nrow(groups))) {
    g <- groups[i, ]
    group <- SIMULATION_SETTINGS[SIMULATION_SETTINGS$f1 == g$f1 & SIMULATION_SETTINGS$pi0 == g$pi0, ]
    ORIGINAL$printed <- list()
    for (s in split(group, group$theta == 0)) {
      quietly(ORIGINAL$FDRCalculation(PAPER$n, C, g$shift, as.numeric(g$f1 == "binomial"),
                                      g$eta, s$lambda, unique(s$theta), g$pi0,
                                      opts$runs, PAPER$fdr_level))
    }
    # printed: (summary, bias) per setting, ZIGP settings first, then ZIP.
    printed <- ORIGINAL$printed
    order <- c(group$setting[group$theta != 0], group$setting[group$theta == 0])
    clean <- quietly(lapply(c(simulation = "simulation", bias = "bias"), function(kind)
      simulation_table("Check", kind, g$f1, g$pi0, C,
                       list(rerun = TRUE, runs = as.character(opts$runs), cores = opts$cores),
                       PAPER, paths)))
    for (j in seq_along(order)) {
      pick <- function(table) {
        rows <- lapply(CUTOFFS, function(m) table[table$setting == order[j] & table$cutoff == m, -(1:4)])
        do.call(rbind, rows)
      }
      label <- sprintf("%s, C = %d, runs 1-%d", order[j], C, opts$runs)
      # The original prints NaN for an FDR with no rejection in any run;
      # the clean tables print 0 there (summarize_runs()).
      rates <- printed[[2 * j - 1]]
      fdr <- colnames(rates) == "FDR"
      zeroed <- sum(is.na(rates[, fdr]))
      rates[, fdr][is.na(rates[, fdr])] <- 0
      if (zeroed > 0) label <- sprintf("%s, %d NaN FDR as 0", label, zeroed)
      # One-stage R and FDR (columns 4-5): the clean code counts R as every
      # position with a local FDR below the level, as the printed tables do
      # (commit 6736d5b); FINAL R CODES.R counts R = TD + FD. Reported apart.
      clean_rates <- as.matrix(pick(clean$simulation))
      report(paste(label, "(rates)"), max_difference(clean_rates[, -(4:5)], rates[, -(4:5)]))
      known[nrow(known) + 1, ] <- list(order[j], C,
        max_difference(clean_rates[, 4:5], rates[, 4:5]))
      report(paste(label, "(bias)"), max_difference(pick(clean$bias), printed[[2 * j]]))
    }
  }
}

# ----- Protein domains: Table 3 and Web Table S16, level 0.10 -----

data_file <- require_data(PATHS$data)
rejections <- protein_rejections(data_file, PAPER$fdr_level_real)
estimates <- protein_estimates(data_file)
for (k in seq_along(unique(rejections$domain))) {
  domain <- unique(rejections$domain)[k]
  O <- quietly(ORIGINAL$RealDataFDR(data_file, k, FDRLevel = PAPER$fdr_level_real))
  for (m in 1:2) {
    r <- rejections[rejections$domain == domain & rejections$cutoff == CUTOFFS[m], MODELS]
    e <- estimates[estimates$domain == domain & estimates$cutoff == CUTOFFS[m], -(1:3)]
    report(sprintf("%s, %s (rejections)", domain, CUTOFFS[m]),
           max_difference(as.vector(t(as.matrix(r))), O[[1]][m, ]))
    report(sprintf("%s, %s (estimates)", domain, CUTOFFS[m]), max_difference(e, O[[m + 1]]))
  }
}

cat("\nOne-stage R and FDR, the known difference (not counted):\n")
for (i in seq_len(nrow(known)))
  cat(sprintf("  %s, C = %d: max abs difference %g\n", known$setting[i], known$C[i], known$difference[i]))
same <- sum(results$difference <= TOLERANCE)
cat(sprintf("\n%d of %d comparisons agree (tolerance %g).\n", same, nrow(results), TOLERANCE))
if (same < nrow(results)) quit(status = 1)

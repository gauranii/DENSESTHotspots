# -----------------------------------------------------------------------------
# File:    checks/benchmark.R
# Paper:   Gauran, Park, Lim, Park, Zylstra, Peterson, Kann, Spouge (2018).
#          Biometrics 74:458-471. Table 1.
# Purpose: Times the R and the Rcpp version on the same seeded work: the
#          first replications of one simulation setting (seed 889191 + run),
#          on one core, and checks that the two give identical() replications.
#          Prints checks/BENCHMARK.md.
# Inputs:  R/*.R, rcpp/. Arguments: setting (default ZIGP1), C (5), number of
#          replications (10), number of timed rounds (3), machine (text).
# Outputs: Markdown on standard output.
# Usage:   nix develop -c Rscript checks/benchmark.R ZIGP1 5 10 3 "<machine>" \
#            > checks/BENCHMARK.md
# -----------------------------------------------------------------------------

args <- commandArgs(TRUE)
name    <- if (length(args) >= 1) args[1] else "ZIGP1"
C       <- if (length(args) >= 2) as.integer(args[2]) else 5L
runs    <- seq_len(if (length(args) >= 3) as.integer(args[3]) else 10L)
rounds  <- if (length(args) >= 4) as.integer(args[4]) else 3L
machine <- if (length(args) >= 5) args[5] else "not given"

here <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(normalizePath(here)), "..", "R", "setup.R"))

# The R version, kept apart; from here on em_fit() is the C++ function.
R_VERSION <- new.env(parent = globalenv())
for (file in c("zigp.R", "em.R", "cutoff.R", "fdr.R", "simulation.R")) {
  sys.source(file.path(REPO_ROOT, "R", file), envir = R_VERSION)
}
source(file.path(REPO_ROOT, "rcpp", "R", "load.R"))   # compiled before timing

setting <- SIMULATION_SETTINGS[SIMULATION_SETTINGS$setting == name, ]
stopifnot(nrow(setting) == 1)

run_all <- function(replication) {
  lapply(runs, function(run) replication(setting, C, run, PAPER))
}
time_all <- function(replication) {
  out <- NULL
  seconds <- vapply(seq_len(rounds), function(i) {
    unname(system.time(out <<- run_all(replication))["elapsed"])
  }, numeric(1))
  list(seconds = seconds, out = out)
}

r   <- time_all(R_VERSION$simulation_replication)
cpp <- time_all(simulation_replication)
same <- identical(r$out, cpp$out)

fmt <- function(s) sprintf("%.2f (%.2f to %.2f)", median(s), min(s), max(s))
cat(sprintf(
"# R and Rcpp run times

Written by `checks/benchmark.R` (see Rerun). Wall-clock seconds on %s, one
core, the C++ file compiled beforehand, timed inside R. The Rcpp version
(`rcpp/`, see `checks/RCPP.md`) puts `em_fit()` in C++; everything else is
the R code.

## Same seeded work, %d rounds each

Replications 1 to %d of setting %s (Table 1, C = %d, n = %d, seed %d + run).
Median (range) over the rounds; speedup = median R / median Rcpp.

| Work | Cores | Rounds | R (s) | Rcpp (s) | Speedup | Outputs identical |
|---|---|---|---|---|---|---|
| %s, C = %d, %d replications | 1 | %d | %s | %s | %.1fx | %s |

## The full simulation, estimated

The paper's simulation is 24 settings x 1000 replications. At this
setting's time per replication, on 1 core: R %.1f h, Rcpp %.1f h.

## Rerun

```sh
nix develop -c Rscript checks/benchmark.R %s %d %d %d \"<machine>\" > checks/BENCHMARK.md
```
",
  machine, rounds, length(runs), name, C, PAPER$n, PAPER$seed,
  name, C, length(runs), rounds, fmt(r$seconds), fmt(cpp$seconds),
  median(r$seconds) / median(cpp$seconds), if (same) "yes" else "NO",
  median(r$seconds) / length(runs) * 24000 / 3600,
  median(cpp$seconds) / length(runs) * 24000 / 3600,
  name, C, length(runs), rounds))

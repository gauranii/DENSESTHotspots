# Rcpp version: check and timing (2026-12-16)

`rcpp/` puts `em_fit()` of `R/em.R` (the EM fit of one null model at one cutoff) in C++, in R's order of operations (`rcpp/src/em.cpp`, loaded by `rcpp/R/load.R`). Everything else stays in R.

**Why this function.** `Rprof` on one replication (ZIGP1, C = 5, run 1, n = 1000, max count 86): `em_estimates()` 90% of the time (2.1 of 2.3 s; inside it `em_sums()` 79%, `gp_pmf()` 22%, `lfactorial()` 12%). Simulating the data takes 0.01 s, the FDR procedures under 0.1 s.

**Check** (`Rscript rcpp/tests/testthat.R`, inside `nix develop`): all pass.
- `em_fit()` in C++ is `identical()` to R for the 4 models and every cutoff on the data of run 1 of ZIP1 and ZIGP1, and on a small hand data set.
- `simulation_replication()`, runs 1 to 3 of ZIP1 and ZIGP1 (C = 5, seed 889191 + run): `identical()` to the R version, and equal to the last digit to the rows stored in `archive/simulation/`.

**Timing** (3 replications each, one core, Apple Mac, load about 4):

| Setting | R | Rcpp | Gain |
|---|---|---|---|
| ZIP1 | 7.14 s | 0.98 s | 7.3x |
| ZIGP1 | 6.80 s | 0.89 s | 7.6x |

No full rerun with the Rcpp version yet. Timing on 10 replications, 3 rounds: `checks/BENCHMARK.md`.

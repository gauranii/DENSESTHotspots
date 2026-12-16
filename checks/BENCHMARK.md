# R and Rcpp run times

Written by `checks/benchmark.R` (see Rerun). Wall-clock seconds on an 8-core Apple Mac laptop, other jobs running (load about 5 of 8), one
core, the C++ file compiled beforehand, timed inside R. The Rcpp version
(`rcpp/`, see `checks/RCPP.md`) puts `em_fit()` in C++; everything else is
the R code.

## Same seeded work, 3 rounds each

Replications 1 to 10 of setting ZIGP1 (Table 1, C = 5, n = 1000, seed 889191 + run).
Median (range) over the rounds; speedup = median R / median Rcpp.

| Work | Cores | Rounds | R (s) | Rcpp (s) | Speedup | Outputs identical |
|---|---|---|---|---|---|---|
| ZIGP1, C = 5, 10 replications | 1 | 3 | 24.86 (24.11 to 24.92) | 2.79 (2.73 to 2.80) | 8.9x | yes |

## The full simulation, estimated

The paper's simulation is 24 settings x 1000 replications. At this
setting's time per replication, on 1 core: R 16.6 h, Rcpp 1.9 h.

## Rerun

```sh
nix develop -c Rscript checks/benchmark.R ZIGP1 5 10 3 "<machine>" > checks/BENCHMARK.md
```

# DENSESTHotspots: <ins>D</ins>iscrete <ins>E</ins>mpirical <ins>N</ins>ull for <ins>S</ins>parse <ins>E</ins>stimation and <ins>S</ins>imultaneous <ins>T</ins>esting for Hotspots

**How many mutations at one protein position is too many to be chance? A two-stage test with an empirical null for counts with many zeros: at or below a cutoff is chance, between two cutoffs is tested, at or above the second is flagged.**

[![CI](https://github.com/gauranii/DENSESTHotspots/actions/workflows/ci.yml/badge.svg)](https://github.com/gauranii/DENSESTHotspots/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Code for

> Gauran, I. I. M., Park, J., Lim, J., Park, D., Zylstra, J., Peterson, T.,
> Kann, M., and Spouge, J. L. (2018). Empirical Null Estimation Using
> Zero-Inflated Discrete Mixture Distributions and its Application to Protein
> Domain Data. *Biometrics* 74:458-471.
> [doi.org/10.1111/biom.12779](https://doi.org/10.1111/biom.12779)

One command rebuilds the tables and figures, checks them against the paper
and runs the tests (needs [Nix](https://nixos.org) with flakes):

```sh
nix flake check
```

Outputs that need the protein data file are skipped without it (see Data).

To cite, see [Citation](#citation). The code is under the MIT License.

## The idea

Which positions of a protein domain carry more somatic mutations in tumors
than chance would give? Most positions carry few or none, so the counts have
far more zeros than a Poisson null allows, and the null that is chosen
decides how many positions are found. The paper takes the counts at or below
an unknown cutoff C as the null and fits a zero-inflated generalized Poisson
(ZIGP), zero-inflated Poisson (ZIP), generalized Poisson (GP) or Poisson (P)
distribution to them by an EM algorithm that treats the counts above C as
missing. C is chosen by one of two criteria (C1, C2), and the positions are
then tested by a one-stage (local FDR), a two-stage and Storey's FDR
procedure. The paper studies this in simulations and on six protein domains
from The Cancer Genome Atlas.

With the data file in place (see [Data](#data)):

```r
source("R/setup.R")
x <- read_domains(PATHS$data)$cd00054        # mutation counts of 90 positions
fits <- select_null_fits(x, cap = max(x))    # four null models, two cutoff criteria
two_stage_count(x, fits[1, ], level = 0.10)  # positions rejected: ZIGP null, criterion C1
```

## What this repository does

It rebuilds every table and figure of the paper and its web supplement that
comes from code (Tables 1 to 3, Web Tables S2 to S16, Figures 1 and 2, Web
Figures S1 to S12; Figure 3 shows protein structures and has no code) and
checks each table against the published paper. The simulation tables read the
archived replications; everything else is recomputed.

The comparison is a written report, not a pass/fail test: the check passes
when every output can be built. In the simulation tables, 5,179 of 5,183
cells equal the printed ones. Three of the other four differ by at most 0.05,
and one is a parameter that its model does not have (NA here, a number in
print). The real-data tables are compared when the data file is in place.

The code exists twice, in R (`R/`, `scripts/`) and in Python (`python/`; the
Python package is `zinull`). The Python version is a second implementation
in another language, written to give the same numbers as R: they are equal
cell by cell for the tables and mark by mark for the figures, so the
results do not depend on one language or one set of libraries. A Nix flake
pins R, Python and every package, so the checks run the same way on any
machine.

## Running

With [Nix](https://nixos.org) (flakes enabled), from the repository root:

```sh
nix run .#table1        # one output: table1 to table3, webtableS2 to webtableS16, fig1, fig2, webfigS1 to webfigS12
nix run .#all           # every output, in R
nix run .#py-table1     # the same output from the Python code (py-all for every one)
nix flake check         # build everything, compare with the paper and R with Python, run the tests
nix run .#help          # every command
```

Tables go to `results/` (csv) and figures to `figures/` (pdf), named after
the paper. `checks/PYTHON.md` records the comparison of R with Python. Every
function in R and Python has unit tests, and GitHub runs `nix flake check` on
every push.

`rcpp/` is a faster version: the EM fit, 90% of the run time, in C++
(Rcpp), the rest the same R code. It gives replications `identical()` to
the R version, about 9 times faster (`checks/RCPP.md`,
`checks/BENCHMARK.md`). `nix flake check` runs its tests too.

## Data

- **Protein domain mutation counts** (`data/realdata.txt`): somatic mutations
  at each position of six domains, from the tumors of 5848 patients in
  [The Cancer Genome Atlas](https://www.cancer.gov/tcga). The file is not in
  the repository; requests go to Maricel Kann's laboratory (Department of
  Biological Sciences, University of Maryland, Baltimore County). Without it,
  Table 3, Web Table S16, Figure 2 and Web Figures S7 to S12 are skipped.
- **Simulation study**: every replication is archived in
  `archive/simulation/`; `--rerun` recomputes them.
- **Published figures**: not in the repository (they belong to the
  journal). Put the figure files in `archive/figures/` to compare each
  figure with them; without them, that comparison is skipped.

## More detail

[`docs/DETAILS.md`](docs/DETAILS.md) has the file layout, every output with
its script, input and check, run times, the tests, the data and the pinned
software versions.

## Citation

Please cite the paper when you use this code:

```bibtex
@article{gauran2018empirical,
  author  = {Gauran, I. I. M. and Park, J. and Lim, J. and Park, D. and Zylstra, J. and Peterson, T. and Kann, M. and Spouge, J. L.},
  title   = {Empirical Null Estimation Using Zero-Inflated Discrete Mixture Distributions and its Application to Protein Domain Data},
  journal = {Biometrics},
  volume  = {74},
  number  = {2},
  pages   = {458--471},
  year    = {2018},
  doi     = {10.1111/biom.12779}
}
```

`CITATION.cff` holds the same reference, so GitHub shows it under "Cite this
repository".

## License

The code is under the MIT License ([LICENSE](LICENSE)). The mutation data
are not part of the repository (see Data).

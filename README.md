# Asymptotic null distributions of Moran's I and assortativity in large networks

R code and simulated data for *Asymptotic Null Distributions of Moran's I and Assortativity in
Large Networks* (Ait Braham, Rivest and Duchesne), submitted to the Journal of Complex Networks
(preprint: arXiv:2610.08711).

The code tests association between a fixed network and a continuous node attribute.
It uses assortativity `r_n` and Moran's `I_n`. It computes the statistics, the exact
null means and variances of their normalized numerators, normal p-values and permutation p-values.

## Files

| File | Purpose |
|---|---|
| `network_tests_functions.R` | Functions used by the other scripts. Not run on its own. |
| `network_simulation_functions.R` | Functions of L.-P. Rivest used to simulate a network with a prescribed degree sequence (cube method, Tillé and Rivest, 2025) and the Erdős–Gallai check. |
| `generate_networks.R` | How the simulated networks of Section 5.2 are generated. Running it draws new networks. |
| `simulation_study.R` | Section 5.2, with the networks of the article: Tables S1–S3 (structural indicators), Table 1 and Tables S4–S5 (rejection probabilities), Figures S1–S3. |
| `simulation_non_gaussian.R` | Non-Gaussian attributes: Tables S8–S10. |
| `chesapeake_karate.R` | Chesapeake and Karate networks: Tables S11–S12, Figure S7. |
| `public_network_elect80.R` | US counties and the 1980 presidential election: Table 2 (US counties rows), Table S6 (US counties row), Figure S5. |
| `figure_network_elect80.R` | US counties network colored by turnout (Figure 7 of the article). |
| `qq_elect80.R` | US counties network: descriptive statistics of the turnout (Table S7, US counties row), and an optional permutation check of the normal approximation that is not reported in the revised Supplementary Material. |
| `apply_to_your_data.R` | Tests from an edge list and a node attribute. |
| `data/simulation_*_results.RData` | Simulated networks of Section 5.2 (`adj_matrices`) and the 10,000 standardized statistics used for Table 1 and Tables S4–S5 (`Zr_list`, `Zi_list`), for the Erdős–Rényi, bounded-degree and dense heterogeneous networks. |
| `data/networks/*.csv` | The same twelve networks as edge lists (columns `from`, `to`). |

The scripts run independently. Each loads `network_tests_functions.R` or
`network_simulation_functions.R` when needed.

## Requirements

R (>= 4.0), `Matrix`, `RSpectra`, `igraph`, `spData` and, for `generate_networks.R`, `sampling`.
The optional package `spdep` is used for a cross-check.

```r
install.packages(c("Matrix", "RSpectra", "igraph", "spData", "sampling", "spdep"))
```

## Usage

Put the files in one folder, keeping the `data/` subfolder, and set it as the working
directory: `setwd("path/to/folder")`. The scripts write their results to `./output`;
`apply_to_your_data.R` prints them to the console.

```r
source("simulation_study.R")          # set rerun <- TRUE to draw new attributes
source("simulation_non_gaussian.R")   # a few minutes
source("chesapeake_karate.R")
source("public_network_elect80.R")    # 10,000 permutations
source("figure_network_elect80.R")
source("qq_elect80.R")
source("generate_networks.R")         # new networks, not those of the article
source("apply_to_your_data.R")        # set demo <- TRUE to run without input files
```

For `apply_to_your_data.R`, supply `edges.csv` with columns `from` and `to`,
and `attribute.csv` with columns `id` and `y`. The adjacency matrix must be binary,
symmetric and without loops. Nodes with missing attributes and isolated nodes are removed.
The theory assumes no isolated nodes.

## Reproducibility

- Tables S1–S3, S6 (US counties row) and S11 are deterministic functions of the networks.
- Table 1 and Tables S4–S5 are recomputed from the saved standardized statistics in `data/`.
  Two entries of Table S5 are exact halves (0.0065 and 0.0465); they are printed 0.006 and 0.046
  in the Supplementary Material and 0.007 and 0.047 by the script. With `rerun <- TRUE`, new
  Gaussian attributes are drawn and the results differ only by Monte Carlo error.
- Tables S8–S10 are reproduced with the seed set in `simulation_non_gaussian.R`.
- Table S12 and the permutation p-values are recomputed with new random draws, so the last
  decimal may differ from the article.
- `generate_networks.R` uses the functions of `network_simulation_functions.R`, as in the
  article, but draws new networks; the networks used in the article are those in `data/`.

## Data availability

The 1980 election data are public in `spData`. The Karate network is available in `igraph`,
and the Chesapeake network is written in `chesapeake_karate.R`.
The insurance data are covered by a non-disclosure agreement and cannot be shared.
The tests apply to any binary, symmetric, loop-free adjacency matrix with a numeric attribute that is not constant after removal of missing values and isolated nodes.

## Citation

Ait Braham, K., Rivest, L.-P. and Duchesne, T. Asymptotic null distributions of Moran's I and
assortativity in large networks. arXiv:2610.08711. The journal reference will be added after
publication.

## License

MIT (see `LICENSE`).

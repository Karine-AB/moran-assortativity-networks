# Asymptotic null distributions of Moran's I and assortativity in large networks

R code for *Asymptotic Null Distributions of Moran's I and Assortativity in
Large Networks* (Ait Braham, Rivest and Duchesne), submitted to the Journal of Complex Networks.

The code tests association between a fixed network and a continuous node attribute.
It uses assortativity `r_n` and Moran's `I_n`. It computes the statistics, the exact
null means and variances of their normalized numerators, normal p-values and permutation p-values.

## Files

| File | Purpose |
|---|---|
| `network_tests_functions.R` | Functions used by the other scripts. Not run on its own. |
| `public_network_elect80.R` | US counties and the 1980 presidential election: Table 2 (US counties rows), Table S6 (US counties row), Figure S5. |
| `qq_elect80.R` | Simulated N(0,1) versus permuted observed attribute for the US counties network: Table S7 (US counties rows), Figure S9. |
| `figure_network_elect80.R` | Map of the US counties network colored by turnout (figure of Section 5.3.2). |
| `simulation_study.R` | Simulated networks: structural indicators and null rejection rates (Tables S1-S5, Table 1, Figures S1-S3); non-Gaussian attributes (Tables S8-S10). |
| `apply_to_your_data.R` | Tests from an edge list and a node attribute. |

The scripts run independently. Each loads `network_tests_functions.R`.

## Requirements

R (>= 4.0), `Matrix`, `RSpectra`, `igraph` and `spData`.
The optional package `spdep` is used for a cross-check.

```r
install.packages(c("Matrix", "RSpectra", "igraph", "spData", "spdep"))
```

## Usage

Put the files in one folder and set it as the working directory:
`setwd("path/to/folder")`. `public_network_elect80.R`, `qq_elect80.R`, `figure_network_elect80.R` and
`simulation_study.R` write their results to `./output`; `apply_to_your_data.R` prints them to the console.

```r
source("public_network_elect80.R")   # 100,000 permutations
source("qq_elect80.R")                # 100,000 Gaussian draws and 100,000 permutations
source("figure_network_elect80.R")
source("simulation_study.R")         # set n_rep <- 500 for a quick test
source("apply_to_your_data.R")       # set demo <- TRUE to run without input files
```

For `apply_to_your_data.R`, supply `edges.csv` with columns `from` and `to`,
and `attribute.csv` with columns `id` and `y`. The adjacency matrix must be binary,
symmetric and without loops. Nodes with missing attributes and isolated nodes are removed.
The theory assumes no isolated nodes.

## Reproducibility

Each script sets a seed. Changing the seed changes the permutation and simulation
results only in the last decimals.
In `simulation_study.R`, networks with a prescribed degree sequence use
`igraph::sample_degseq(method = "vl")`, which returns connected graphs.
These networks differ from those in the article's tables, and so do the
rejection probabilities, within Monte Carlo error.
Replace `graph_from_degrees()` to use another sampler.
Changing `attributes_to_run` changes the random numbers drawn afterwards, so the
networks of a run with all distributions are not those of a run with `"normal"` only.

## Data availability

The 1980 election data are public in `spData`.
The insurance data are covered by a non-disclosure agreement and cannot be shared.
The code accepts any adjacency matrix and attribute vector.

## Citation

[Article reference and DOI to be added after publication. Archive DOI to be added on Zenodo.]

## License

MIT (see `LICENSE`).

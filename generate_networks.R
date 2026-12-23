# How the simulated networks of Section 5.2 are generated.
# Running this script draws NEW networks. The networks used in the article are
# stored in data/ (simulation_*_results.RData, object adj_matrices, and
# data/networks/*.csv as edge lists); simulation_study.R reads them.
# Output: output/new_networks.rds

source("network_simulation_functions.R")
dir.create("output", showWarnings = FALSE)
set.seed(20261223)

sizes <- c(25, 50, 75, 100)

# Degrees drawn uniformly on lo:hi until the sequence is graphical.
draw_degrees <- function(n, lo, hi) {
  repeat {
    d <- sample(lo:hi, n, replace = TRUE)
    if (erdos.gallai(d)) return(d)
  }
}
adjacency <- function(g) as.matrix(as_adjacency_matrix(g, sparse = FALSE))

networks <- list(ER = list(), bounded = list(), dense = list())
for (n in sizes) {
  key <- paste0("n_", n)
  # (i) Erdos-Renyi network, edge probability 0.4
  networks$ER[[key]] <- adjacency(sample_gnp(n, 0.4))
  # (ii) bounded-degree network, degrees uniform on 2..20
  d <- draw_degrees(n, 2, 20)
  networks$bounded[[key]] <- adjacency(get_network_2(d))
  # (iii) dense heterogeneous network, degrees uniform on 5..(n - 5)
  d <- draw_degrees(n, 5, n - 5)
  networks$dense[[key]] <- adjacency(get_network_2(d))
  cat("n =", n, "done\n")
}

# The theory assumes no isolated node.
for (fam in names(networks)) for (key in names(networks[[fam]]))
  if (any(rowSums(networks[[fam]][[key]]) == 0))
    warning(fam, ", ", key, ": the network has isolated nodes")

saveRDS(networks, "output/new_networks.rds")

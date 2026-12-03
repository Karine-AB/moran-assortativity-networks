# Network tests from an edge list and a node attribute.
# Reads edges.csv and attribute.csv, or generates temporary demo inputs.
# Prints structural indicators, test results and permutation rejection rates.

if (!file.exists("network_tests_functions.R"))
  stop("network_tests_functions.R not found in the working directory.")
source("network_tests_functions.R")

edge_file <- "edges.csv"  # columns: from, to, with a header line
attr_file <- "attribute.csv"  # columns: id, y, with a header line
n_perm    <- 1e5
seed      <- 20261124
demo      <- FALSE  # TRUE uses simulated data instead of input files

if (demo) {  # the demo attribute is independent of the network
  set.seed(1); n0 <- 500
  e <- unique(t(apply(cbind(sample(n0, 1200, TRUE), sample(n0, 1200, TRUE)), 1, sort)))
  e <- e[e[, 1] != e[, 2], ]
  edge_file <- tempfile(fileext = ".csv"); attr_file <- tempfile(fileext = ".csv")
  write.csv(data.frame(from = e[, 1], to = e[, 2]), edge_file, row.names = FALSE)
  write.csv(data.frame(id = seq_len(n0), y = rnorm(n0)), attr_file, row.names = FALSE)
  n_perm <- 2e4
}
for (f in c(edge_file, attr_file))
  if (!file.exists(f))
    stop("File '", f, "' not found in ", getwd(), ". Check `edge_file` and ",
         "`attr_file`, or set demo <- TRUE.")

edges <- read.csv(edge_file); att <- read.csv(attr_file)
ids <- as.character(att$id)
i <- match(as.character(edges[[1]]), ids); j <- match(as.character(edges[[2]]), ids)
ok <- !is.na(i) & !is.na(j) & i != j  # unknown ids and self-loops are excluded
A <- sparseMatrix(i = i[ok], j = j[ok], x = 1, dims = c(length(ids), length(ids)))
A <- A + t(A); A@x <- rep(1, length(A@x))  # simple, undirected, binary adjacency

cl  <- remove_isolated(A, att$y)
A   <- cl$A; y <- cl$y
message(cl$n_removed, " node(s) removed (isolated or missing attribute); n = ", length(y))

ind <- structural_indicators(A)
print(round(ind, 4))
res <- permutation_test(A, y, ind, M = n_perm, seed = seed)
print(signif(res$results, 4))
print(empirical_levels(res$z_perm))

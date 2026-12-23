# Functions used to simulate the networks of Section 5.2 (author: Louis-Paul Rivest).
# A network with a prescribed degree sequence is selected approximately uniformly
# among all networks with these degrees, with the cube method of balanced sampling
# (Tille and Rivest, 2025, Biometrika 112(4), asaf058).
# Requires the packages sampling and igraph. Loaded by generate_networks.R.

suppressPackageStartupMessages({ library(sampling); library(igraph) })

# Constraint matrix: one column per pair of nodes {i, j}, with ones in rows i and j.
write_sample <- function(N, n = 2) {
  # N: number of nodes
  S <- combn(1:N, n)
  SS <- array(0, c(N, ncol(S)))
  for (i in 1:ncol(SS)) SS[S[, i], i] <- 1
  SS
}

# Maximum entropy inclusion probabilities of the N(N-1)/2 possible edges,
# such that the expected degree of each node equals b.
max_entr <- function(A, b) {
  # A: constraint matrix from write_sample(); b: vector of degrees
  ment <- function(beta) -sum(beta * b) + sum(log(1 + exp(as.vector(t(A) %*% beta))))
  xx <- nlminb(rep(0, length(b)), ment)
  logp <- exp(as.vector(t(A) %*% xx$par))
  logp / (1 + logp)
}

# Network with (approximately) the degree sequence `degre`, fast flight phase of the
# cube method. Used for the bounded-degree and dense heterogeneous networks.
# A draw is kept when it has at least sum(degre)/2 - 10 edges, so the degrees of the
# returned network can differ slightly from `degre`; the indicators of Tables S1-S3
# are computed from the returned network.
get_network_2 <- function(degre) {
  nind <- length(degre)
  SS <- write_sample(nind, 2)
  pp <- max_entr(SS, degre)
  if (any(!is.finite(pp)) || any(pp < 0 | pp > 1)) stop("invalid inclusion probabilities")
  EPS <- 0.0001
  T <- (pp > EPS) & (pp < 1 - EPS)          # undecided edges
  matcon <- (t(SS)[T, ]) * (pp[T])          # balancing constraints for the cube method
  res <- rep(0, length(pp))                  # ensures at least one draw
  narr <- sum(degre) / 2                     # number of edges
  while (sum(res) < narr - 10) {
    res <- pp
    res[T] <- fastflightcube(as.matrix(matcon), pp[T], comment = FALSE)
    res <- round(res, 0)
  }
  lien <- SS[, which(res == 1), drop = FALSE]
  lien2 <- as.vector(lien * (1:nind))
  lien3 <- lien2[lien2 > 0]
  lien4 <- matrix(lien3, ncol = 2, byrow = TRUE)
  graph_from_data_frame(lien4, directed = FALSE, vertices = 1:nind)
}

# Erdos-Gallai condition: TRUE if a simple graph with this degree sequence exists.
erdos.gallai <- function(degree_sequence) {
  d <- sort(degree_sequence, decreasing = TRUE)
  n <- length(d)
  if (sum(d) %% 2 != 0) return(FALSE)
  for (k in 1:n) {
    left <- sum(d[1:k])
    right <- if (k < n) k * (k - 1) + sum(pmin(d[(k + 1):n], k)) else k * (k - 1)
    if (left > right) return(FALSE)
  }
  TRUE
}

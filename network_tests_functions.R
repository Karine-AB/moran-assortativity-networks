# Functions for Moran's I and assortativity tests on a fixed network.
# Inputs: adjacency matrix and node attribute; returns statistics and diagnostics.
# Loaded by the application and simulation scripts.

suppressPackageStartupMessages({ library(Matrix); library(RSpectra) })

# The spdep neighbor code 0 denotes an isolated node.
adjacency_from_nb <- function(nb) {
  n <- length(nb)
  i <- rep(seq_len(n), lengths(nb)); j <- unlist(nb)
  ok <- j > 0
  A <- sparseMatrix(i = i[ok], j = j[ok], x = 1, dims = c(n, n))
  A <- A + t(A); diag(A) <- 0; A <- drop0(A)
  A@x <- rep(1, length(A@x))
  A
}

# Remove non-finite attributes and iteratively remove isolated nodes.
remove_isolated <- function(A, y = NULL) {
  keep <- rep(TRUE, nrow(A))
  if (!is.null(y)) keep <- keep & is.finite(y)
  repeat {
    d <- rowSums(A[keep, keep, drop = FALSE])
    if (all(d > 0)) break
    keep[which(keep)[d == 0]] <- FALSE
  }
  list(A = A[keep, keep], y = if (is.null(y)) NULL else y[keep],
       keep = keep, n_removed = sum(!keep))
}

# Null moments of the normalized numerators (Lemma 6.1).
# A is symmetric, binary and loop-free; d: degrees; 2m = sum(d); M = I - 11'/n.
# mu(I_n) = -1/n; mu(r_n) = -(1 + CV^2)/n = -sum(d^2)/(2m)^2.
# sigma^2(.) = 2 tr(B^2) / (2m)^2, with B = MAM for I_n and B = A - dd'/2m for r_n.
# Structural indicators (Supplementary Material, Section 2):
# lambda_star: largest |eigenvalue| of A - dd'/2m, normalized by sqrt(tr(B^2)).
# alpha_star: the same ratio for MAM.
# I_nd: Moran's I of the degrees; NA for a regular network.
structural_indicators <- function(A, dense_check = nrow(A) <= 4000) {
  n <- nrow(A); d <- as.numeric(rowSums(A)); two_m <- sum(d)
  stopifnot(isSymmetric(A), all(diag(A) == 0), all(d > 0))
  tr_I <- two_m - 2 * sum(d^2) / n + two_m^2 / n^2  # tr{(MAM)^2}
  t_n  <- sum(d^2) / two_m
  tr_r <- two_m - 2 * sum(d * as.numeric(A %*% d)) / two_m + t_n^2  # tr(B^2), B = A - dd'/2m
  op_I <- function(x, args) { y <- x - mean(x); z <- as.numeric(args %*% y); z - mean(z) }
  op_r <- function(x, args) as.numeric(args %*% x) - d * sum(d * x) / two_m
  eig_I <- abs(eigs_sym(op_I, k = 1, which = "LM", n = n, args = A)$values)
  eig_r <- abs(eigs_sym(op_r, k = 1, which = "LM", n = n, args = A)$values)
  CV <- sqrt(mean(d^2) - mean(d)^2) / mean(d)  # variance with divisor n
  Md <- d - mean(d)
  I_nd <- if (sum(Md^2) > 0) (n / two_m) * sum(Md * as.numeric(A %*% Md)) / sum(Md^2) else NA_real_
  out <- c(n = n, m = two_m / 2, d_min = min(d), d_max = max(d), d_bar = mean(d),
           CV = CV, I_nd = I_nd,
           mu_I = -1 / n, sd_I = sqrt(2 * tr_I) / two_m,
           mu_r = -sum(d^2) / two_m^2, sd_r = sqrt(2 * tr_r) / two_m,
           lambda_star = eig_r / sqrt(tr_r), alpha_star = eig_I / sqrt(tr_I))
  out <- c(out, n_sigma_I = unname(n * out["sd_I"]), n_sigma_r = unname(n * out["sd_r"]),
           mu_over_sigma_I = unname(out["mu_I"] / out["sd_I"]),
           mu_over_sigma_r = unname(out["mu_r"] / out["sd_r"]))
  if (dense_check) {
    B <- as.matrix(A); Mn <- diag(n) - 1 / n
    e_I <- eigen(Mn %*% B %*% Mn, symmetric = TRUE, only.values = TRUE)$values
    e_r <- eigen(B - tcrossprod(d) / two_m, symmetric = TRUE, only.values = TRUE)$values
    out <- c(out, alpha_star_dense = max(abs(e_I)) / sqrt(sum(e_I^2)),
             lambda_star_dense = max(abs(e_r)) / sqrt(sum(e_r^2)))
  }
  out
}

# I_n = n/(2m) * Y'MAMY / Y'MY.
# r_n = [Y'(A - dd'/2m)Y / 2m] / [Y'(D - dd'/2m)Y / 2m].
observed_statistics <- function(A, y) {
  stopifnot(sd(y) > 0)
  n <- length(y); d <- as.numeric(rowSums(A)); two_m <- sum(d)
  yc <- y - mean(y);          I_n <- n * sum(yc * as.numeric(A %*% yc)) / (two_m * sum(yc^2))
  yd <- y - sum(d * y) / two_m; r_n <- sum(yd * as.numeric(A %*% yd)) / sum(d * yd^2)
  c(I_n = I_n, r_n = r_n)
}

# Asymptotic (Theorem 4.1) and permutation p-values.
# Permutations shuffle y across nodes with A fixed.
# Two-sided p-value: min{1, 2 min(p_upper, p_lower)}.
# Each tail uses the +1 correction (Phipson and Smyth, 2010).
# The standardized permuted statistics are returned for the normal approximation check.
permutation_test <- function(A, y, ind, M = 1e5, block = 500, seed = 20261124) {
  set.seed(seed)
  n <- length(y); d <- as.numeric(rowSums(A)); two_m <- sum(d)
  obs <- observed_statistics(A, y)
  z_I <- unname((obs["I_n"] - ind["mu_I"]) / ind["sd_I"])
  z_r <- unname((obs["r_n"] - ind["mu_r"]) / ind["sd_r"])
  z_perm <- matrix(NA_real_, M, 2, dimnames = list(NULL, c("I_n", "r_n")))
  hi_I <- lo_I <- hi_r <- lo_r <- 0; done <- 0
  while (done < M) {
    b  <- min(block, M - done)
    Yp <- vapply(seq_len(b), function(k) sample(y), numeric(n))
    Yc <- sweep(Yp, 2, colMeans(Yp))
    Ip <- n * colSums(Yc * as.matrix(A %*% Yc)) / (two_m * colSums(Yc^2))
    Yd <- sweep(Yp, 2, colSums(d * Yp) / two_m)
    rp <- colSums(Yd * as.matrix(A %*% Yd)) / colSums(d * Yd^2)
    hi_I <- hi_I + sum(Ip >= obs["I_n"] - 1e-12); lo_I <- lo_I + sum(Ip <= obs["I_n"] + 1e-12)
    hi_r <- hi_r + sum(rp >= obs["r_n"] - 1e-12); lo_r <- lo_r + sum(rp <= obs["r_n"] + 1e-12)
    z_perm[done + seq_len(b), "I_n"] <- (Ip - ind["mu_I"]) / ind["sd_I"]
    z_perm[done + seq_len(b), "r_n"] <- (rp - ind["mu_r"]) / ind["sd_r"]
    done <- done + b
  }
  p2 <- function(h, l) min(1, 2 * min((1 + h) / (M + 1), (1 + l) / (M + 1)))
  list(results = c(I_n = unname(obs["I_n"]), z_I = z_I, p_asymptotic_I = 2 * pnorm(-abs(z_I)),
                   p_permutation_I = p2(hi_I, lo_I),
                   r_n = unname(obs["r_n"]), z_r = z_r, p_asymptotic_r = 2 * pnorm(-abs(z_r)),
                   p_permutation_r = p2(hi_r, lo_r)),
       z_perm = z_perm, M = M)
}

# One-sided rejection rates and Monte Carlo 95% half-widths.
empirical_levels <- function(z_perm, alphas = c(0.01, 0.05)) {
  grid <- expand.grid(statistic = colnames(z_perm), alpha = alphas,
                      tail = c("lower", "upper"), stringsAsFactors = FALSE)
  grid$rate <- unname(mapply(function(s, a, t)
    if (t == "lower") mean(z_perm[, s] <= qnorm(a)) else mean(z_perm[, s] >= qnorm(1 - a)),
    grid$statistic, grid$alpha, grid$tail))
  grid$mc_halfwidth <- 1.96 * sqrt(grid$rate * (1 - grid$rate) / nrow(z_perm))
  grid
}

# Checks of the observed statistics: edge sum for I_n, igraph for r_n (Newman, 2003)
# and, if installed, spdep for I_n with binary weights.
cross_checks <- function(A, y) {
  n <- length(y); two_m <- sum(A); yc <- y - mean(y); tri <- summary(as(A, "generalMatrix"))
  out <- c(I_double_sum = n / two_m * sum(yc[tri$i] * yc[tri$j]) / sum(yc^2))
  if (requireNamespace("igraph", quietly = TRUE)) {
    g <- igraph::graph_from_adjacency_matrix(A, mode = "undirected")
    out <- c(out, r_igraph = igraph::assortativity(g, values = y, directed = FALSE))
  }
  if (requireNamespace("spdep", quietly = TRUE)) {
    lw <- spdep::mat2listw(as.matrix(A), style = "B")
    out <- c(out, I_spdep = spdep::moran(y, lw, n, spdep::Szero(lw))$I)
  }
  out
}

# Attribute summaries; the permutation test does not require normality.
attribute_summary <- function(y) {
  z <- (y - mean(y)) / sd(y) * sqrt(length(y) / (length(y) - 1))
  c(n = length(y), mean = mean(y), median = median(y), sd = sd(y), min = min(y), max = max(y),
    skewness = mean(z^3), kurtosis = mean(z^4))
}

# Null rejection rates for three network families and several attribute laws.
# Loads network_tests_functions.R and igraph; no input data files.
# Writes CSV tables and normal Q-Q plots to output/.

if (!file.exists("network_tests_functions.R"))
  stop("network_tests_functions.R not found in the working directory.")
source("network_tests_functions.R")
suppressPackageStartupMessages(library(igraph))
dir.create("output", showWarnings = FALSE)

sizes      <- c(25, 50, 75, 100)
n_rep      <- 10000
alphas     <- c(0.01, 0.05)
families   <- c("ER", "bounded", "dense")
# The statistics are invariant to location and scale.
attr_gen <- list(
  normal      = function(n) rnorm(n),
  uniform     = function(n) runif(n),
  student_t5  = function(n) rt(n, df = 5),
  gamma       = function(n) rgamma(n, shape = 4),  # skewness 1, as in Tables S8-S10
  exponential = function(n) rexp(n)
)
attributes_to_run <- "normal"  # names(attr_gen) runs all distributions (Tables S8-S10).
seed <- 20261124

as01 <- function(A) { A <- drop0(as(A, "generalMatrix")); A@x <- rep(1, length(A@x)); A }

erdos_gallai <- function(d) {
  d <- sort(d, decreasing = TRUE); n <- length(d)
  if (sum(d) %% 2 == 1) return(FALSE)
  for (k in seq_len(n)) {
    if (sum(d[1:k]) > k * (k - 1) + sum(pmin(d[-(1:k)], k))) return(FALSE)
  }
  TRUE
}

# Degrees are drawn uniformly over the specified range.
# graph_from_degrees() is the sampler for the bounded and dense networks;
# method "vl" returns connected graphs.
graph_from_degrees <- function(d) sample_degseq(d, method = "vl")

generate_network <- function(family, n) {
  if (family == "ER") {
    repeat {
      A <- as01(as_adjacency_matrix(sample_gnp(n, 0.4), sparse = TRUE))
      if (all(rowSums(A) > 0)) return(A)
    }
  }
  range <- switch(family, bounded = c(2, 20), dense = c(5, n - 5))
  repeat {
    d <- sample(range[1]:range[2], n, replace = TRUE)
    if (erdos_gallai(d)) break
  }
  as01(as_adjacency_matrix(graph_from_degrees(d), sparse = TRUE))
}

simulate_null <- function(A, ind, gen, n_rep, block = 500) {
  n <- nrow(A); d <- as.numeric(rowSums(A)); two_m <- sum(d)
  z <- matrix(NA_real_, n_rep, 2, dimnames = list(NULL, c("I_n", "r_n"))); done <- 0
  while (done < n_rep) {
    b  <- min(block, n_rep - done)
    Y  <- vapply(seq_len(b), function(k) gen(n), numeric(n))
    Yc <- sweep(Y, 2, colMeans(Y))
    Ip <- n * colSums(Yc * as.matrix(A %*% Yc)) / (two_m * colSums(Yc^2))
    Yd <- sweep(Y, 2, colSums(d * Y) / two_m)
    rp <- colSums(Yd * as.matrix(A %*% Yd)) / colSums(d * Yd^2)
    z[done + seq_len(b), "I_n"] <- (Ip - ind["mu_I"]) / ind["sd_I"]
    z[done + seq_len(b), "r_n"] <- (rp - ind["mu_r"]) / ind["sd_r"]
    done <- done + b
  }
  z
}

set.seed(seed)
levels_all <- list(); indicators_all <- list()
for (fam in families) for (n in sizes) {
  A   <- generate_network(fam, n)
  ind <- structural_indicators(A)
  indicators_all[[paste(fam, n)]] <- data.frame(family = fam, t(ind))
  for (att in attributes_to_run) {
    z  <- simulate_null(A, ind, attr_gen[[att]], n_rep)
    lv <- empirical_levels(z, alphas)
    levels_all[[paste(fam, n, att)]] <- data.frame(family = fam, n = n, attribute = att, lv)
    if (n == max(sizes) && att == "normal") {
      png(sprintf("output/qq_%s_n%d.png", fam, n), 900, 450, res = 110); par(mfrow = c(1, 2))
      for (s in colnames(z)) { qqnorm(z[, s], main = sprintf("%s, %s (n = %d)", fam, s, n)); abline(0, 1, col = 2) }
      dev.off()
    }
  }
  message(fam, " n = ", n, " done")
}
levels_df     <- do.call(rbind, levels_all)
indicators_df <- do.call(rbind, indicators_all)
write.csv(levels_df, "output/rejection_probabilities.csv", row.names = FALSE)
write.csv(indicators_df, "output/structural_indicators.csv", row.names = FALSE)

# Wide table: one row per family, attribute and n; columns by statistic, alpha and tail.
wide <- reshape(transform(levels_df, key = paste(statistic, alpha, tail, sep = "_"),
                          rate = round(rate, 4))[, c("family", "attribute", "n", "key", "rate")],
                idvar = c("family", "attribute", "n"), timevar = "key", direction = "wide")
write.csv(wide, "output/rejection_probabilities_wide.csv", row.names = FALSE)
print(wide, row.names = FALSE)

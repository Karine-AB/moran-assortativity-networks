# US counties network (1980 election, public data in spData): null distribution of the
# standardized statistics r_n* and I_n* for (i) simulated N(0,1) attributes (reference, setting of
# Theorem 4.1) and (ii) permutations of the observed turnout, the network being held fixed.
# Output: output/elect80_qq_gaussian_vs_permuted.png (Figure S9) and the US counties rows of Table S7.
# Requires network_tests_functions.R in the working directory.

if (!file.exists("network_tests_functions.R"))
  stop("network_tests_functions.R not found in the working directory.")
source("network_tests_functions.R")
dir.create("output", showWarnings = FALSE)
M <- 1e5

# Standardized statistics (Theorem 4.1) for M attribute vectors; gen(b) returns an n x b matrix.
standardized_null <- function(A, ind, gen, M, block = 500) {
  n <- nrow(A); d <- as.numeric(rowSums(A)); two_m <- sum(d)
  z <- matrix(NA_real_, M, 2, dimnames = list(NULL, c("I_n", "r_n"))); done <- 0
  while (done < M) {
    b  <- min(block, M - done); Y <- gen(b)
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

# One normal Q-Q panel; all points of both tails are kept, the centre is thinned.
qq_panel <- function(z, main) {
  z <- sort(z); m <- length(z)
  idx <- unique(c(1:500, round(seq(501, m - 500, length.out = 2000)), (m - 499):m))
  plot(qnorm(ppoints(m))[idx], z[idx], pch = 20, cex = 0.3, main = main, cex.main = 0.95,
       xlab = "Quantiles of N(0,1)", ylab = "Quantiles of the statistic")
  abline(0, 1, col = "red")
}

levels_rows <- function(z, label) {
  f <- function(x) sprintf("%.4f", c(mean(x <= qnorm(0.01)), mean(x >= qnorm(0.99)),
                                      mean(x <= qnorm(0.05)), mean(x >= qnorm(0.95))))
  c(sprintf("%s & Simulated $N(0,1)$ & %s \\\\", label, paste(f(z$gaussian), collapse = " & ")),
    sprintf(" & Permuted observed & %s \\\\", paste(f(z$permuted), collapse = " & ")))
}

data(elect80, package = "spData")
dat <- remove_isolated(adjacency_from_nb(e80_queen), elect80$pc_turnout)
A <- dat$A; y <- dat$y; n <- length(y)
ind <- structural_indicators(A)
set.seed(20261203)
res <- list(gaussian = standardized_null(A, ind, function(b) matrix(rnorm(n * b), n, b), M),
            permuted = standardized_null(A, ind, function(b) vapply(seq_len(b), function(k) sample(y), numeric(n)), M))

png("output/elect80_qq_gaussian_vs_permuted.png", width = 1600, height = 1500, res = 200)
par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
for (s in c("r_n", "I_n")) {
  qq_panel(res$gaussian[, s], paste0(s, "*, simulated N(0,1) attribute"))
  qq_panel(res$permuted[, s], paste0(s, "*, permuted observed attribute"))
}
dev.off()

cat("Mean and sd of the permuted standardized statistics:\n")
print(rbind(mean = colMeans(res$permuted), sd = apply(res$permuted, 2, sd)), digits = 4)
cat("\nUS counties rows of Table S7 (I_n, then r_n):\n")
for (s in c("I_n", "r_n")) {
  cat(s, ":\n"); writeLines(levels_rows(list(gaussian = res$gaussian[, s], permuted = res$permuted[, s]), "US counties"))
}

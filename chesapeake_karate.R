# Supplementary Material, Section 5: Chesapeake and Karate networks.
# Structural indicators (Table S11), empirical rejection probabilities of the
# one-sided tests (Table S12) and normal Q-Q plots (Figure S7).
# Chesapeake: undirected and unweighted version of the Chesapeake Bay food web
# (Baird and Ulanowicz, 1989), 33 nodes, as used by Blitzstein and Diaconis (2011).
# Karate: Zachary's karate club (Zachary, 1977), 34 nodes, from igraph.
# Table S11 is reproduced exactly; Table S12 within Monte Carlo error, since
# the attributes are drawn again.
# Outputs: output/table_S11_indicators.csv, output/table_S12_rejection.csv,
#          output/qqplot_chesapeake_karate.png

if (!file.exists("network_tests_functions.R"))
  stop("network_tests_functions.R not found in the working directory.")
source("network_tests_functions.R")
suppressPackageStartupMessages(library(igraph))
dir.create("output", showWarnings = FALSE)
set.seed(20261223)
n_rep <- 10000

## Chesapeake network: each node with the list of its higher-numbered neighbors
ches_edges <- list(
  `1` = c(7, 8, 11, 12, 13, 22, 23), `2` = c(7, 8, 9, 11, 12, 13, 22, 23),
  `3` = c(14, 15, 16, 17, 18), `4` = 17, `5` = 6, `6` = 7, `7` = c(8, 9, 11, 12, 13),
  `8` = c(9, 10, 20, 21, 22, 23, 24), `9` = 10, `11` = 19, `12` = c(19, 26),
  `14` = c(25, 26, 27, 28, 29), `15` = c(19, 25, 26, 27, 28, 29), `16` = c(19, 27),
  `18` = c(19, 25, 26, 27, 29, 32), `19` = 33, `21` = 33,
  `22` = c(27, 28, 30, 31, 32, 33), `23` = c(30, 32, 33), `27` = 30, `31` = 32)
A_ches <- matrix(0, 33, 33)
for (i in names(ches_edges)) A_ches[as.integer(i), ches_edges[[i]]] <- 1
A_ches <- A_ches + t(A_ches)
stopifnot(sum(A_ches) / 2 == 71)

A_karate <- as.matrix(as_adjacency_matrix(make_graph("Zachary"), sparse = FALSE))
stopifnot(nrow(A_karate) == 34, sum(A_karate) / 2 == 78)

## r_n* and I_n* for each row of Y (n_rep x n), standardized with Theorem 4.1
standardized_stats <- function(A, ind, Y) {
  n <- nrow(A); d <- rowSums(A); two_m <- sum(d)
  Z  <- Y - rowMeans(Y)
  I  <- (n / two_m) * rowSums((Z %*% A) * Z) / rowSums(Z^2)
  Zd <- Y - as.vector(Y %*% d) / two_m
  r  <- rowSums((Zd %*% A) * Zd) / as.vector(Zd^2 %*% d)
  list(r = (r - ind[["mu_r"]]) / ind[["sd_r"]], I = (I - ind[["mu_I"]]) / ind[["sd_I"]])
}
z01 <- qnorm(0.99); z05 <- qnorm(0.95)
fmt3 <- function(p) setNames(sprintf("%.3f", floor(1000 * p + 0.5 + 1e-9) / 1000), names(p))

nets <- list(Chesapeake = A_ches, Karate = A_karate)
ind_tab <- NULL; rej_tab <- NULL; z_all <- list()
for (nm in names(nets)) {
  A <- nets[[nm]]
  ind <- structural_indicators(A)
  ind_tab <- rbind(ind_tab, data.frame(
    network = nm, n = nrow(A), d_bar = sprintf("%.3f", ind[["d_bar"]]),
    CV = sprintf("%.3f", ind[["CV"]]), I_nd = sprintf("%.2f", ind[["I_nd"]]),
    lambda_star = sprintf("%.2f", ind[["lambda_star_dense"]]),
    alpha_star = sprintf("%.2f", ind[["alpha_star_dense"]]),
    mu_over_sigma_r = sprintf("%.2f", ind[["mu_over_sigma_r"]]),
    mu_over_sigma_I = sprintf("%.2f", ind[["mu_over_sigma_I"]]),
    n_sigma_r = sprintf("%.2f", ind[["n_sigma_r"]]),
    n_sigma_I = sprintf("%.2f", ind[["n_sigma_I"]])))
  z <- standardized_stats(A, ind, matrix(rnorm(n_rep * nrow(A)), n_rep, nrow(A)))
  z_all[[nm]] <- z
  p <- c(r_L01 = mean(z$r < -z01), r_U01 = mean(z$r > z01),
         r_L05 = mean(z$r < -z05), r_U05 = mean(z$r > z05),
         I_L01 = mean(z$I < -z01), I_U01 = mean(z$I > z01),
         I_L05 = mean(z$I < -z05), I_U05 = mean(z$I > z05))
  rej_tab <- rbind(rej_tab, data.frame(network = nm, t(fmt3(p))))
}
write.csv(ind_tab, "output/table_S11_indicators.csv", row.names = FALSE)
write.csv(rej_tab, "output/table_S12_rejection.csv", row.names = FALSE)
print(ind_tab); print(rej_tab)

## Figure S7: normal Q-Q plots
png("output/qqplot_chesapeake_karate.png", width = 1400, height = 1200, res = 150)
par(mfrow = c(2, 2), mar = c(4, 4, 2.5, 1))
for (stat in c("r", "I")) for (nm in names(z_all)) {
  qqnorm(z_all[[nm]][[stat]], main = sprintf("%s: %s_n*", nm, stat), pch = 20, cex = 0.4,
         xlab = "Quantiles of N(0,1)", ylab = paste0(stat, "_n*"))
  abline(0, 1, col = "red")
}
dev.off()

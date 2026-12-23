# Section 5.2: structural indicators (Tables S1-S3), empirical rejection probabilities
# (Table 1 and Tables S4-S5) and normal Q-Q plots (Figures S1-S3).
# The networks and the 10,000 standardized statistics used in the article are read
# from data/simulation_*_results.RData (objects adj_matrices, Zr_list and Zi_list).
# With rerun <- TRUE, new Gaussian attributes are drawn instead; the rejection
# probabilities then differ from the article only by Monte Carlo error.
# Outputs: output/tables_S1_S3_indicators.csv, output/table1_S4_S5_rejection.csv,
#          output/qqplot_*.png

if (!file.exists("network_tests_functions.R"))
  stop("network_tests_functions.R not found in the working directory.")
source("network_tests_functions.R")
dir.create("output", showWarnings = FALSE)

rerun <- FALSE
n_rep <- 10000
set.seed(20261223)

files <- c(ER      = "simulation_ER_results.RData",
           bounded = "simulation_bounded_results.RData",
           dense   = "simulation_dense_results.RData")
load_family <- function(file) { env <- new.env(); load(file.path("data", file), envir = env); env }

# Rounding to three decimals, halves rounded up (as in the tables).
fmt3 <- function(p) setNames(sprintf("%.3f", floor(1000 * p + 0.5 + 1e-9) / 1000), names(p))

# r_n* and I_n* for each row of Y (n_rep x n), standardized with Theorem 4.1.
standardized_stats <- function(A, ind, Y) {
  n <- nrow(A); d <- rowSums(A); two_m <- sum(d)
  Z  <- Y - rowMeans(Y)
  I  <- (n / two_m) * rowSums((Z %*% A) * Z) / rowSums(Z^2)
  Zd <- Y - as.vector(Y %*% d) / two_m
  r  <- rowSums((Zd %*% A) * Zd) / as.vector(Zd^2 %*% d)
  list(r = (r - ind[["mu_r"]]) / ind[["sd_r"]], I = (I - ind[["mu_I"]]) / ind[["sd_I"]])
}

z01 <- qnorm(0.99); z05 <- qnorm(0.95)
rates <- function(r, I) c(r_L01 = mean(r < -z01), r_U01 = mean(r > z01),
                          r_L05 = mean(r < -z05), r_U05 = mean(r > z05),
                          I_L01 = mean(I < -z01), I_U01 = mean(I > z01),
                          I_L05 = mean(I < -z05), I_U05 = mean(I > z05))

ind_tab <- NULL; rej_tab <- NULL; z_all <- list()
for (fam in names(files)) {
  env <- load_family(files[[fam]])
  z_all[[fam]] <- list()
  for (key in names(env$adj_matrices)) {
    A <- env$adj_matrices[[key]]
    ind <- structural_indicators(A)
    ind_tab <- rbind(ind_tab, data.frame(
      network = fam, n = nrow(A),
      d_bar = sprintf("%.3f", ind[["d_bar"]]), CV = sprintf("%.3f", ind[["CV"]]),
      I_nd = sprintf("%.3f", ind[["I_nd"]]),
      lambda_star = sprintf("%.3f", ind[["lambda_star_dense"]]),
      alpha_star = sprintf("%.3f", ind[["alpha_star_dense"]]),
      mu_over_sigma_r = sprintf("%.3f", ind[["mu_over_sigma_r"]]),
      mu_over_sigma_I = sprintf("%.3f", ind[["mu_over_sigma_I"]]),
      n_sigma_r = sprintf("%.2f", ind[["n_sigma_r"]]),
      n_sigma_I = sprintf("%.2f", ind[["n_sigma_I"]])))
    if (rerun) {
      z <- standardized_stats(A, ind, matrix(rnorm(n_rep * nrow(A)), n_rep, nrow(A)))
    } else {
      z <- list(r = env$Zr_list[[key]], I = env$Zi_list[[key]])
    }
    z_all[[fam]][[key]] <- z
    p <- rates(z$r, z$I)
    rej_tab <- rbind(rej_tab, data.frame(network = fam, n = nrow(A), t(fmt3(p))))
  }
}
write.csv(ind_tab, "output/tables_S1_S3_indicators.csv", row.names = FALSE)
write.csv(rej_tab, "output/table1_S4_S5_rejection.csv", row.names = FALSE)
print(ind_tab); print(rej_tab)

# Figures S1-S3: normal Q-Q plots of r_n* and I_n*, one panel per n.
for (fam in names(z_all)) for (stat in c("r", "I")) {
  png(sprintf("output/qqplot_%sn_%s.png", stat, fam), width = 1600, height = 450, res = 150)
  par(mfrow = c(1, 4), mar = c(4, 4, 2.5, 1))
  for (key in names(z_all[[fam]])) {
    z <- z_all[[fam]][[key]][[stat]]
    qqnorm(z, main = sprintf("%s, n = %s", fam, sub("n_", "", key)), pch = 20, cex = 0.4,
           xlab = "Quantiles of N(0,1)", ylab = paste0(stat, "_n*"))
    abline(0, 1, col = "red")
  }
  dev.off()
}

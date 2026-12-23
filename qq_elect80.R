# US counties network (1980 election, public data in spData): null distribution of the
# standardized statistics r_n* and I_n* under 10,000 permutations of the observed turnout,
# the network being held fixed. Prints the US counties row of Table S7 (descriptive
# statistics). The permutation Q-Q plot (output/elect80_qq_permuted.png) and rejection
# frequencies are an optional check, not included in the revised Supplementary Material.
# Requires network_tests_functions.R in the working directory.

if (!file.exists("network_tests_functions.R"))
  stop("network_tests_functions.R not found in the working directory.")
source("network_tests_functions.R")
dir.create("output", showWarnings = FALSE)
B <- 1e4

qq_panel <- function(z, main) {
  z <- sort(z); m <- length(z)
  plot(qnorm(ppoints(m)), z, pch = 20, cex = 0.3, main = main, cex.main = 0.95,
       xlab = "Quantiles of N(0,1)", ylab = "Quantiles of the statistic")
  abline(0, 1, col = "red")
}
freq <- function(z) sprintf("%.4f", c(mean(z <= qnorm(0.01)), mean(z >= qnorm(0.99)),
                                      mean(z <= qnorm(0.05)), mean(z >= qnorm(0.95))))

data(elect80, package = "spData")
dat <- remove_isolated(adjacency_from_nb(e80_queen), elect80$pc_turnout)
A <- dat$A; y <- dat$y
ind <- structural_indicators(A)

# Table S7: descriptive statistics of the standardized turnout, and mean and sd of the turnout itself
zy <- (y - mean(y)) / sd(y); q <- quantile(zy, c(0, 0.25, 0.5, 0.75, 1)); sm <- attribute_summary(y)
cat(sprintf("S7 : US counties & %.2f & %.2f & %.2f & %.2f & %.2f & %.2f & %.2f \\\\\n",
            q[1], q[2], q[3], q[4], q[5], sm["skewness"], sm["kurtosis"]))
cat(sprintf("Turnout: mean %.3f, standard deviation %.3f\n", mean(y), sd(y)))

pt <- permutation_test(A, y, ind, M = B, seed = 20261210)
print(rbind(mean = colMeans(pt$z_perm), sd = apply(pt$z_perm, 2, sd)), digits = 4)
cat(sprintf("Optional permutation rejection rates: US counties & %s & %s \\\\\n", paste(freq(pt$z_perm[, "I_n"]), collapse = " & "),
            paste(freq(pt$z_perm[, "r_n"]), collapse = " & ")))
cat("Permutation p-values (I_n, r_n):", pt$results["p_permutation_I"], pt$results["p_permutation_r"], "\n")

png("output/elect80_qq_permuted.png", width = 1600, height = 800, res = 200)
par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
qq_panel(pt$z_perm[, "r_n"], "US counties: r_n*")
qq_panel(pt$z_perm[, "I_n"], "US counties: I_n*")
dev.off()

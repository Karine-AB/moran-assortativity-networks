# Network tests for the 1980 US presidential election data.
# Reads the spData data of Pace and Barry (1997) and the queen contiguity neighbors.
# Writes CSV tables and the attribute plot (Figure S5) to output/; prints the US counties rows of
# Table 2 (article) and Table S6. The US counties row of Table S7 is printed by qq_elect80.R.

if (!file.exists("network_tests_functions.R"))
  stop("network_tests_functions.R not found in the working directory.")
source("network_tests_functions.R")
dir.create("output", showWarnings = FALSE)

n_perm  <- 1e4
seed    <- 20261210   # same seed as qq_elect80.R, so that both scripts give the same permutations

data(elect80, package = "spData")
# elect80 contains the county points; e80_queen supplies the neighbor list.
# The county polygons are not included.
stopifnot(exists("e80_queen"))
A_all <- adjacency_from_nb(e80_queen)
cat("Number of counties:", nrow(A_all), "\n")

net <- remove_isolated(A_all)
cat("Counties without neighbour removed:", net$n_removed, "\n")
if ("FIPS" %in% names(elect80)) print(as.character(elect80$FIPS[!net$keep]))
ind <- structural_indicators(net$A)
print(round(ind, 4))
stopifnot(abs(ind["lambda_star"] - ind["lambda_star_dense"]) < 1e-3,
          abs(ind["alpha_star"]  - ind["alpha_star_dense"])  < 1e-3)

# Spectral diagnostic computed without the attribute.
cat("lambda* =", round(ind["lambda_star"], 3), " alpha* =", round(ind["alpha_star"], 3), "\n")
# For comparison: smallest value for the simulated networks (Tables S1-S3) is 0.198;
# Chesapeake lambda* = alpha* = 0.44; Karate 0.50 and 0.48 (Table S11).

# pc_turnout: votes cast / population over age 19.
y <- elect80$pc_turnout
dat <- remove_isolated(A_all, y)
stopifnot(identical(dat$keep, net$keep))
print(round(attribute_summary(dat$y), 4))
print(c(n_above_1 = sum(dat$y > 1), n_below_0.2 = sum(dat$y < 0.2)))

pt <- permutation_test(dat$A, dat$y, ind, M = n_perm, seed = seed)
checks <- cross_checks(dat$A, dat$y)
print(signif(pt$results, 5)); print(signif(checks, 8))

lev <- empirical_levels(pt$z_perm)
print(lev, digits = 4)
cat("Mean and sd of the standardized permuted statistics:\n")
print(rbind(mean = colMeans(pt$z_perm), sd = apply(pt$z_perm, 2, sd)), digits = 4)

# Figure S5: histogram and normal Q-Q plot of the turnout.
png("output/elect80_attribute_qq.png", width = 1800, height = 900, res = 200)
par(mfrow = c(1, 2))
hist(dat$y, breaks = 40, main = "Voter turnout, 1980 US presidential election",
     xlab = "Turnout (votes cast / population over 19)")
qqnorm(dat$y, main = "Normal Q-Q plot of voter turnout"); qqline(dat$y); dev.off()

write.csv(data.frame(quantity = names(ind), value = ind), "output/elect80_structural_indicators.csv", row.names = FALSE)
write.csv(data.frame(quantity = names(pt$results), value = pt$results), "output/elect80_results.csv", row.names = FALSE)
write.csv(lev, "output/elect80_empirical_levels.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "output/sessionInfo.txt")
cat(sprintf("Row for Table S6: US counties (1980) & %d & %.3f & %.3f & %.3f & %.3f & %.3f & %.3f & %.3f & %.3f & %.1f & %.1f \\\\\n",
            as.integer(ind["n"]), ind["d_bar"], ind["CV"], ind["d_max"] / sqrt(ind["n"] * ind["d_bar"]),
            ind["I_nd"], ind["lambda_star"], ind["alpha_star"],
            ind["mu_over_sigma_r"], ind["mu_over_sigma_I"], ind["n_sigma_r"], ind["n_sigma_I"]))

# Table 2 of the article: standardization of Corollary 4.1, z = sqrt(n * dbar / 2) * statistic = sqrt(m_n) * statistic.
z_cor <- sqrt(sum(dat$A) / 2) * observed_statistics(dat$A, dat$y)
p_cor <- 2 * pnorm(-abs(z_cor))
res <- pt$results
cat(sprintf("Rows for Table 2: US counties (1980) & $I_n$ & %.3f & %.1f & %.2g & %.2g \\\\\n",
            res["I_n"], z_cor["I_n"], p_cor["I_n"], res["p_permutation_I"]))
cat(sprintf("                                     & $r_n$ & %.3f & %.1f & %.2g & %.2g \\\\\n",
            res["r_n"], z_cor["r_n"], p_cor["r_n"], res["p_permutation_r"]))
print(citation("spData"))

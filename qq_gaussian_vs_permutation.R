# Null distribution of the standardized statistics r_n* and I_n* on a real network:
#   (i)  Gaussian attribute: Y replaced by independent N(0,1) vectors (the setting of Theorem 4.1);
#   (ii) permuted attribute: the observed Y permuted across the nodes (A held fixed).
# Both are standardized with the means and standard deviations of Theorem 4.1.
# Produces the normal Q-Q plots and the rows of the tables of one-sided rejection rates.
# Requires network_tests_functions.R in the working directory.
# The block at the end applies the functions to the US counties network (public data).

if (!file.exists("network_tests_functions.R"))
  stop("network_tests_functions.R not found in the working directory.")
source("network_tests_functions.R")

# gen(b) returns an n x b matrix of b attribute vectors.
standardized_null <- function(A, ind, gen, M = 1e5, block = 500) {
  n <- nrow(A); d <- as.numeric(rowSums(A)); two_m <- sum(d)
  z <- matrix(NA_real_, M, 2, dimnames = list(NULL, c("I_n", "r_n")))
  done <- 0
  while (done < M) {
    b  <- min(block, M - done)
    Y  <- gen(b)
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

compare_null <- function(A, y, ind, M = 1e5, seed = 20261203) {
  set.seed(seed); n <- length(y)
  list(gaussian = standardized_null(A, ind, function(b) matrix(rnorm(n * b), n, b), M),
       permuted = standardized_null(A, ind,
                    function(b) vapply(seq_len(b), function(k) sample(y), numeric(n)), M))
}

# One 2 x 2 figure per network: columns = Gaussian | permuted attribute, rows = r_n* then I_n*.
# With several networks, one file per network is written: <file>_1.png, <file>_2.png, ...
qq_gaussian_vs_permuted <- function(res_list, file) {
  k <- length(res_list)
  lab <- function(w) if (w == "gaussian") "Gaussian" else "permuted"
  files <- if (k == 1) file else paste0(sub("\\.png$", "", file), "_", seq_len(k), ".png")
  for (i in seq_len(k)) {
    png(files[i], width = 1600, height = 1500, res = 200)
    par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
    for (s in c("r_n", "I_n")) for (w in c("gaussian", "permuted")) {
      qqnorm(res_list[[i]][[w]][, s], pch = ".", cex.main = 0.95,
             main = paste0(s, "*, ", lab(w), " attribute"),
             xlab = "Quantiles of N(0,1)", ylab = "Quantiles of the statistic")
      abline(0, 1, col = "red")
    }
    dev.off()
  }
  invisible(files)
}

# Body of Table S7 (one-sided rejection rates), in two panels: Moran's I_n then assortativity r_n.
# For each network, a Gaussian row then a permuted row; columns: alpha = 0.01 (L, U), alpha = 0.05 (L, U).
# res_list: named list, one compare_null() result per network.
levels_table <- function(res_list) {
  f <- function(z) sprintf("%.4f", c(mean(z <= qnorm(0.01)), mean(z >= qnorm(0.99)),
                                      mean(z <= qnorm(0.05)), mean(z >= qnorm(0.95))))
  for (s in c("I_n", "r_n")) {
    cat(sprintf("\\multicolumn{6}{l}{\\textit{%s}} \\\\\n",
                if (s == "I_n") "Moran's coefficient $I_n$" else "Assortativity coefficient $r_n$"))
    for (nm in names(res_list)) for (w in c("gaussian", "permuted"))
      cat(sprintf("%s & %s & %s \\\\\n", if (w == "gaussian") nm else "",
                  if (w == "gaussian") "Gaussian" else "Permuted",
                  paste(f(res_list[[nm]][[w]][, s]), collapse = " & ")))
    if (s == "I_n") cat("\\hline\n")
  }
}

if (!isTRUE(getOption("qq.skip_us"))) {   # set options(qq.skip_us = TRUE) before source() to load the functions only
# ---------------------------------------------------------------
# US counties network (public data)
# ---------------------------------------------------------------
dir.create("output", showWarnings = FALSE)
data(elect80, package = "spData")
A_all <- adjacency_from_nb(e80_queen)
dat   <- remove_isolated(A_all, elect80$pc_turnout)
ind   <- structural_indicators(dat$A)
us    <- list("US counties" = compare_null(dat$A, dat$y, ind, M = 1e5))
qq_gaussian_vs_permuted(us, "output/elect80_qq_gaussian_vs_permuted.png")
saveRDS(us, "output/elect80_null.rds")   # can be combined with other networks in levels_table()
levels_table(us)                         # US counties rows of Table S7
}

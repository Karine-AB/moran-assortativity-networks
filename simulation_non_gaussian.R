# Supplementary Material, Section 4: level of the tests of Section 5.2 when the
# attribute Y is not Gaussian (Tables S8-S10).
# Same networks, sizes and standardization as Section 5.2, M = 10,000 replications,
# Y_i i.i.d. from five distributions. The networks are read from
# data/simulation_*_results.RData (object adj_matrices).
# With the seed below (R >= 3.6.0, default generators), the script reproduces
# Tables S8-S10 exactly; the tables are printed with sprintf("%.3f").
# Outputs: output/simulation_non_gaussian.csv, output/tables_S8_S10.tex

suppressPackageStartupMessages(library(igraph))
dir.create("output", showWarnings = FALSE)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")   # R defaults since R 3.6.0
set.seed(20261118)

## 1. Networks of the article (each .RData is loaded in its own environment)
load_networks <- function(file) {
  env <- new.env()
  load(file.path("data", file), envir = env)
  env$adj_matrices
}
networks <- list(
  ER    = load_networks("simulation_ER_results.RData"),
  borne = load_networks("simulation_bounded_results.RData"),
  dense = load_networks("simulation_dense_results.RData"))

for (ty in names(networks)) for (nm in names(networks[[ty]])) {
  A <- networks[[ty]][[nm]]
  stopifnot(isSymmetric(A), all(A %in% c(0, 1)), all(diag(A) == 0))
}
print(sapply(networks, function(L) sapply(L, function(A) mean(rowSums(A)))))  # ER, n = 25: 10.88

## 2. Exact means and standard deviations of Theorem 4.1
##    (s_nd^2 with divisor n; CV^2 I_nd computed as d'MAMd/(n d_bar^3), 0 if regular)
network_moments <- function(A) {
  n  <- nrow(A); d <- rowSums(A); m2 <- sum(d); db <- m2 / n
  cv2 <- mean((d - db)^2) / db^2
  dc  <- d - db
  cv2Ind <- as.numeric(t(dc) %*% A %*% dc) / (n * db^3)
  list(A = A, n = n, d = d, m2 = m2,
       muI = -1 / n,
       sI  = sqrt(2 / n^2 * (n / db - 1 - 2 * cv2)),
       mur = -(cv2 + 1) / n,
       sr  = sqrt(2 / n^2 * (n / db + cv2^2 - 1 - 2 * cv2Ind - 2 * cv2)))
}

## 3. r_n* and I_n* for R replications at once (Y: R x n matrix)
stats_rep <- function(P, Y) {
  Z  <- Y - rowMeans(Y)                                   # centering at the mean
  I  <- (P$n / P$m2) * rowSums((Z %*% P$A) * Z) / rowSums(Z^2)
  Zd <- Y - as.vector(Y %*% P$d) / P$m2                   # degree-weighted centering
  r  <- rowSums((Zd %*% P$A) * Zd) / as.vector(Zd^2 %*% P$d)
  cbind(r = (r - P$mur) / P$sr, I = (I - P$muI) / P$sI)
}

## 4. Distributions of Y (r_n and I_n are invariant under Y -> a + bY, b > 0)
laws <- list(
  "Normal"        = function(k) rnorm(k),
  "Uniform"       = function(k) runif(k),
  "Student $t_5$" = function(k) rt(k, df = 5),
  "Gamma(4)"      = function(k) rgamma(k, shape = 4),   # skewness 1
  "Exponential"   = function(k) rexp(k))                 # skewness 2

## 5. Simulation
R <- 10000
sizes <- c(25, 50, 75, 100)
types <- c(ER = "Erd\\H{o}s--R\\'enyi network ($p=0.4$)",
           borne = "bounded-degree network",
           dense = "dense heterogeneous network")
z01 <- qnorm(0.99); z05 <- qnorm(0.95)
res <- NULL
for (ty in names(types)) for (n in sizes) {
  P <- network_moments(networks[[ty]][[paste0("n_", n)]])   # same network for all laws
  for (law in names(laws)) {
    S <- stats_rep(P, matrix(laws[[law]](R * n), R, n))
    res <- rbind(res, data.frame(
      network = ty, n = n, law = law,
      r_L01 = mean(S[, "r"] < -z01), r_U01 = mean(S[, "r"] > z01),
      r_L05 = mean(S[, "r"] < -z05), r_U05 = mean(S[, "r"] > z05),
      I_L01 = mean(S[, "I"] < -z01), I_U01 = mean(S[, "I"] > z01),
      I_L05 = mean(S[, "I"] < -z05), I_U05 = mean(S[, "I"] > z05)))
  }
  cat("done:", ty, n, "\n")
}
write.csv(res, "output/simulation_non_gaussian.csv", row.names = FALSE)

## 6. LaTeX tables S8-S10
sink("output/tables_S8_S10.tex")
num <- 8
for (ty in names(types)) {
  cat("\\begin{table}[!h]\n\\centering\\small\n")
  cat(sprintf("\\caption{Empirical rejection probabilities of the one-sided tests based on $r_n^*$ and $I_n^*$ for the %s, for non-Gaussian attributes $Y$. The nominal probabilities are $\\alpha=0.01$ and $\\alpha=0.05$ for the lower ($L$) and upper ($U$) tails.}\n", types[ty]))
  cat(sprintf("\\label{tab:S%d-nonnormal}\n", num)); num <- num + 1
  cat("\\begin{tabular}{llcccccccc}\n\\hline\n")
  cat(" & & \\multicolumn{4}{c}{$r_n$} & \\multicolumn{4}{c}{$I_n$} \\\\\n")
  cat(" & & \\multicolumn{2}{c}{$\\alpha=0.01$} & \\multicolumn{2}{c}{$\\alpha=0.05$} & \\multicolumn{2}{c}{$\\alpha=0.01$} & \\multicolumn{2}{c}{$\\alpha=0.05$} \\\\\n")
  cat("$n$ & Distribution & $L$ & $U$ & $L$ & $U$ & $L$ & $U$ & $L$ & $U$ \\\\\n\\hline\n")
  sub <- res[res$network == ty, ]
  for (i in seq_len(nrow(sub))) {
    s <- sub[i, ]
    cat(sprintf("%s & %s & %.3f & %.3f & %.3f & %.3f & %.3f & %.3f & %.3f & %.3f \\\\\n",
                ifelse(s$law == "Normal", s$n, ""), s$law,
                s$r_L01, s$r_U01, s$r_L05, s$r_U05, s$I_L01, s$I_U01, s$I_L05, s$I_U05))
    if (s$law == "Exponential" && s$n != max(sizes)) cat("\\hline\n")
  }
  cat("\\hline\n\\end{tabular}\n\\end{table}\n\n")
}
sink()

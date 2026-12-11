# Figure of the US counties network (1980 presidential election, spData).
# (a) whole network: each county is drawn at its coordinates, neighbors are linked,
#     and the color gives the quintile of the voter turnout;
# (b) zoom on a square containing about 120 counties, where the links are visible.
# Requires network_tests_functions.R in the working directory. Writes output/elect80_network_map.png.

if (!file.exists("network_tests_functions.R"))
  stop("network_tests_functions.R not found in the working directory.")
source("network_tests_functions.R")
dir.create("output", showWarnings = FALSE)

data(elect80, package = "spData")
xy_all <- if (inherits(elect80, "sf")) sf::st_coordinates(elect80)[, 1:2] else sp::coordinates(elect80)
A_all  <- adjacency_from_nb(e80_queen)
dat    <- remove_isolated(A_all, elect80$pc_turnout)      # the 4 counties without neighbor are removed
A  <- dat$A; y <- dat$y; xy <- xy_all[dat$keep, , drop = FALSE]
stopifnot(nrow(A) == 3103, nrow(xy) == 3103)

s_up <- Matrix::summary(as(Matrix::triu(A, k = 1), "TsparseMatrix"))
ij  <- cbind(s_up$i, s_up$j)                               # one row per edge
br  <- quantile(y, probs = seq(0, 1, 0.2))
q   <- cut(y, br, include.lowest = TRUE)
pal <- hcl.colors(5, "viridis")                           # readable in black and white and for color-blind readers
lab <- sprintf("%.2f-%.2f", head(br, -1), tail(br, -1))

# Zoom: the square centred at the median county that contains about 120 counties
centre <- xy[which.min(rowSums(sweep(xy, 2, apply(xy, 2, median))^2)), ]
d_inf  <- pmax(abs(xy[, 1] - centre[1]), abs(xy[, 2] - centre[2]))   # distance in the maximum norm
h      <- sort(d_inf)[120]                                            # half-side of the square
xlim_z <- centre[1] + c(-h, h); ylim_z <- centre[2] + c(-h, h)
zoom   <- which(d_inf <= h)
in_z   <- ij[, 1] %in% zoom | ij[, 2] %in% zoom                       # edges with at least one end in the square

draw <- function(keep_v, keep_e, cex_v, lwd_e, main, xlim = NULL, ylim = NULL) {
  if (is.null(xlim)) plot(xy[keep_v, ], type = "n", asp = 1, axes = FALSE, xlab = "", ylab = "", main = main)
  else plot(NA, xlim = xlim, ylim = ylim, asp = 1, axes = FALSE, xlab = "", ylab = "", main = main)
  if (!is.null(xlim)) clip(xlim[1], xlim[2], ylim[1], ylim[2])     # nothing drawn outside the square
  segments(xy[ij[keep_e, 1], 1], xy[ij[keep_e, 1], 2], xy[ij[keep_e, 2], 1], xy[ij[keep_e, 2], 2],
           col = "grey70", lwd = lwd_e)
  points(xy[keep_v, ], pch = 16, cex = cex_v, col = pal[q[keep_v]])
}

png("output/elect80_network_map.png", width = 2600, height = 1150, res = 220)
layout(matrix(1:2, 1), widths = c(1.7, 1))
par(mar = c(0.5, 0.5, 2, 0.5))
draw(seq_len(nrow(xy)), rep(TRUE, nrow(ij)), 0.30, 0.25, "(a) US counties network")
rect(xlim_z[1], ylim_z[1], xlim_z[2], ylim_z[2], border = "red", lwd = 1.2)
legend("bottomleft", legend = lab, col = pal, pch = 16, pt.cex = 1.3, bty = "n", cex = 0.75,
       title = "Turnout (quintiles)")
draw(zoom, in_z, 1.1, 1.0, "(b) Zoom on the red square", xlim = xlim_z, ylim = ylim_z)
do.call(clip, as.list(par("usr")))
rect(xlim_z[1], ylim_z[1], xlim_z[2], ylim_z[2], border = "red", lwd = 1.2)
dev.off()
cat("Edges drawn:", nrow(ij), "(expected 9063); zoom:", length(zoom), "counties,", sum(in_z), "edges\n")

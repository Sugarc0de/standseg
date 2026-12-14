# Fig. 5. Homogeneity (R2) and distinctness (Moran's I) of five polygon sets in
# July 2018, against attributes never used to build the segments.
#
#   Rscript fig5_validation.R        (from this folder)
#
# data/homogeneity.csv         R2 and Moran's I of segment means at 2018 for
#                              lidar attributes and species, five polygon sets
# data/baseline_stability.csv and data/baseline_agb_r2.csv held the former
# panels a and b (boundary stability, same-date fit); they are not drawn.
#
# Writes fig5_validation.pdf and .png next to this script. Base R only.

args <- commandArgs(trailingOnly = FALSE)
f <- sub("^--file=", "", args[grep("^--file=", args)])
if (length(f)) setwd(dirname(normalizePath(f)))

INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"
GRIDLINE <- "#e1e0d9"; AXIS <- "#c3c2b7"
BLUE <- "#2a78d6"; ORANGE <- "#eb6834"; AQUA <- "#1baf7a"
PT <- 1 / 0.75

save_both <- function(name, w, h, draw) {
  cairo <- capabilities("cairo")
  if (cairo) cairo_pdf(paste0(name, ".pdf"), w, h, family = "Arial") else pdf(paste0(name, ".pdf"), w, h)
  draw(); dev.off()
  png(paste0(name, ".png"), w, h, units = "in", res = 300, family = "Arial",
      type = if (cairo) "cairo" else "windows")
  draw(); dev.off()
}
panel_title <- function(letter, text, cex = 9 / 8) {
  mtext(letter, side = 3, adj = 0, line = 0.6, font = 2, cex = cex, col = INK)
  mtext(text, side = 3, adj = 0, line = 0.6, cex = cex, col = INK,
        at = par("usr")[1] + strwidth(paste0(letter, "   "), cex = cex, font = 2))
}
ax <- function(side, ...) axis(side, col = AXIS, lwd = 0, lwd.ticks = 0.6 * PT, ...)
frame_axes <- function() box(bty = "l", col = AXIS, lwd = 0.6 * PT)

hom <- read.csv("data/homogeneity.csv", check.names = FALSE)

sets <- c("Temporal segments", "Independent segmentation", "Inventory polygons",
          "Random, same count as temporal", "Random, same count as inventory")
set_col <- c(BLUE, ORANGE, AQUA, MUTED, MUTED)
set_pch <- c(21, 22, 23, 21, 24)
set_fill <- c(BLUE, ORANGE, AQUA, "white", "white")
# Top height (2018 lidar) is in the data but not drawn.
atts <- c("Lorey's height", "Basal area", "Species composition")

draw <- function() {
  par(ps = 8, mgp = c(1.7, 0.35, 0), tcl = -0.25, col.axis = MUTED, col.lab = INK2,
      cex.axis = 7 / 8, las = 1, omi = c(0.62, 0, 0, 0))
  layout(matrix(1:2, 1))

  for (p in list(list("r2", "a", "Homogeneity, 2018", c(0.58, 0.86),
                      "R² (higher = more homogeneous)"),
                 list("morans_i", "b", "Distinctness from neighbours, 2018", c(0.55, 0.83),
                      "Moran's I (lower = more distinct)"))) {
    par(mar = c(3, 7.2, 2.4, 0.6))
    yy <- rev(seq_along(atts))
    plot(NA, xlim = p[[4]], ylim = c(0.5, length(atts) + 0.5), xaxt = "n", yaxt = "n",
         xlab = "", ylab = "", bty = "n", xaxs = "i")
    xt <- pretty(p[[4]])
    xt <- xt[xt >= p[[4]][1] & xt <= p[[4]][2]]
    abline(v = xt, col = GRIDLINE, lwd = 0.5 * PT)
    for (k in seq_along(sets)) {
      v <- sapply(atts, function(a) hom[hom$polygons == sets[k] & hom$attribute == a, p[[1]]])
      points(v, yy, pch = set_pch[k], bg = set_fill[k], col = set_col[k], lwd = 1.1 * PT, cex = 0.95)
    }
    ax(1, at = xt, labels = sprintf("%.2f", xt))
    axis(2, at = yy, labels = atts, tick = FALSE, cex.axis = 6.8 / 8, col.axis = MUTED)
    title(xlab = p[[5]])
    frame_axes()
    panel_title(p[[2]], p[[3]], cex = 8.5 / 8)
  }

  n <- sapply(sets, function(s) hom$n[hom$polygons == s][1])
  par(fig = c(0, 1, 0, 1), omi = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot.new()
  legend("bottom", legend = sprintf("%s (%s)", sets, format(n, big.mark = ",", trim = TRUE)),
         pch = set_pch, pt.bg = set_fill, col = set_col, pt.lwd = 1.1 * PT, ncol = 2, bty = "n",
         cex = 6.5 / 8, inset = 0.005)
}

save_both("fig5_validation", 7.2, 3, draw)

# Homogeneity and distinctness of the temporal segments against the forest
# inventory polygons and two random polygon sets, (a) R2 and (b) Moran's I of
# segment means for Lorey's height, basal area and species composition.
#
#   Rscript fig_homogeneity_comparison.R        (from this folder)
#
# data/homogeneity_comparison.csv  one row per polygon set: polygon count, R2
#                                  ("r2_<attribute>") and Moran's I
#                                  ("mi_<attribute>") of polygon means
#
# Writes fig_homogeneity_comparison.pdf and .png next to this script. Base R only.

args <- commandArgs(trailingOnly = FALSE)
f <- sub("^--file=", "", args[grep("^--file=", args)])
if (length(f)) setwd(dirname(normalizePath(f)))

INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"
GRIDLINE <- "#e1e0d9"; AXIS <- "#c3c2b7"
BLUE <- "#2a78d6"; AQUA <- "#1baf7a"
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
  mtext(letter, side = 3, adj = 0, line = 0.5, font = 2, cex = cex, col = INK)
  mtext(text, side = 3, adj = 0, line = 0.5, cex = cex, col = INK,
        at = par("usr")[1] + strwidth(paste0(letter, "   "), cex = cex, font = 2))
}
ax <- function(side, ...) axis(side, col = AXIS, lwd = 0, lwd.ticks = 0.6 * PT, ...)
frame_axes <- function() box(bty = "l", col = AXIS, lwd = 0.6 * PT)

d <- read.csv("data/homogeneity_comparison.csv", check.names = FALSE)
# Polygon sets, in data order: the two real sets in colour, the random sets in
# grey with open markers.
SETS <- data.frame(label = sprintf("%s (%s)", c("Temporal segments", "Inventory polygons",
                                                "Random, temporal count", "Random, inventory count"),
                                   format(d$count, big.mark = ",")),
                   col = c(BLUE, AQUA, MUTED, MUTED), bg = c(BLUE, AQUA, "white", "white"),
                   pch = c(21, 23, 22, 24), cex = c(1.1, 1.2, 1, 1))

# One row per attribute (top row first), one marker per polygon set, with a
# light line spanning the row's range.
dot_panel <- function(cols, labels, xlab, letter, title, xlim) {
  n <- length(cols)
  plot(NA, xlim = xlim, ylim = c(n + 0.5, 0.5), xaxt = "n", yaxt = "n", xlab = "", ylab = "",
       bty = "n", xaxs = "i", yaxs = "i")
  abline(v = axTicks(1), col = GRIDLINE, lwd = 0.5 * PT)
  for (i in seq_len(n)) {
    v <- d[[cols[i]]]
    segments(min(v), i, max(v), i, col = GRIDLINE, lwd = 2.5 * PT, lend = "butt")
    points(v, rep(i, length(v)), pch = SETS$pch, col = SETS$col, bg = SETS$bg, cex = SETS$cex, lwd = 1 * PT)
  }
  ax(1, at = axTicks(1), labels = sprintf("%.2f", axTicks(1)))
  axis(2, at = seq_len(n), labels = labels, lwd = 0, col.axis = INK2, cex.axis = 7 / 8)
  title(xlab = xlab)
  frame_axes()
  panel_title(letter, title)
}

draw <- function() {
  par(ps = 8, mgp = c(1.3, 0.25, 0), tcl = -0.25, col.axis = MUTED, col.lab = INK2,
      cex.axis = 7 / 8, las = 1, omi = c(0.42, 0, 0, 0))
  layout(matrix(1:2, 2), heights = c(3 * 0.32 + 0.8, 3 * 0.32 + 0.8))
  par(cex = 1, mai = c(0.52, 1.05, 0.28, 0.15))
  dot_panel(c("r2_loreys_height", "r2_basal_area", "r2_species"),
            c("Lorey's height", "Basal area", "Species"),
            "R² of polygon means (higher = more homogeneous)", "a", "Homogeneity", c(0.58, 0.86))
  par(mai = c(0.52, 1.05, 0.28, 0.15))
  dot_panel(c("mi_loreys_height", "mi_basal_area", "mi_species"), c("Lorey's height", "Basal area", "Species"),
            "Moran's I of polygon means (lower = more distinct)", "b", "Distinctness from neighbours",
            c(0.56, 0.82))

  par(fig = c(0, 1, 0, 1), omi = c(0, 0, 0, 0), mai = c(0, 0, 0, 0), new = TRUE)
  plot.new()
  legend("bottom", legend = SETS$label, pch = SETS$pch, col = SETS$col, pt.bg = SETS$bg, pt.cex = SETS$cex,
         pt.lwd = PT, ncol = 2, bty = "n", cex = 6.5 / 8, inset = 0.005, x.intersp = 0.8)
}

save_both("fig_homogeneity_comparison", 4.5, 6 * 0.32 + 1.6 + 0.42, draw)


# Fig. 6. Raising the phase-2 floor: homogeneity (R2) against distinctness
# (Moran's I) of segment means for three attributes, with the inventory polygons
# for reference.
#
#   Rscript fig6_oversplitting_tradeoff.R        (from this folder)
#
# data/sweep.csv      one row per setting; the rows with method "floor" are
#                     used (param = phase-2 floor in ha). R2 ("r2 <attribute>")
#                     and Moran's I ("mi <attribute>") of segment means, segment
#                     count. The "ward" rows (similarity merge) are not drawn.
# data/inventory.csv  the same metrics for the inventory polygons
#
# Writes fig6_oversplitting_tradeoff.pdf and .png next to this script. Base R only.

args <- commandArgs(trailingOnly = FALSE)
f <- sub("^--file=", "", args[grep("^--file=", args)])
if (length(f)) setwd(dirname(normalizePath(f)))

INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"
GRIDLINE <- "#e1e0d9"; AXIS <- "#c3c2b7"
PT <- 1 / 0.75
# Top height (2018 lidar) is in the data but not drawn.
ATTRS <- data.frame(id = c("Lorey's height", "Basal area", "Species composition"),
                    label = c("Lorey's height", "Basal area", "Species composition"),
                    col = c("#2a78d6", "#eb6834", "#1baf7a"))

save_both <- function(name, w, h, draw) {
  cairo <- capabilities("cairo")
  if (cairo) cairo_pdf(paste0(name, ".pdf"), w, h, family = "Arial") else pdf(paste0(name, ".pdf"), w, h)
  draw(); dev.off()
  png(paste0(name, ".png"), w, h, units = "in", res = 300, family = "Arial",
      type = if (cairo) "cairo" else "windows")
  draw(); dev.off()
}
ax <- function(side, ...) axis(side, col = AXIS, lwd = 0, lwd.ticks = 0.6 * PT, ...)
frame_axes <- function() box(bty = "l", col = AXIS, lwd = 0.6 * PT)
grid_xy <- function() {
  abline(v = axTicks(1), h = axTicks(2), col = GRIDLINE, lwd = 0.5 * PT)
}

sweep <- read.csv("data/sweep.csv", check.names = FALSE)
sweep <- sweep[, !duplicated(names(sweep))]
inv <- read.csv("data/inventory.csv", check.names = FALSE)
flr <- sweep[sweep$method == "floor", ]
flr <- flr[order(flr$param), ]

draw <- function() {
  par(ps = 8, mgp = c(1.7, 0.35, 0), tcl = -0.25, col.axis = MUTED, col.lab = INK2,
      cex.axis = 7 / 8, las = 1, mai = c(0.58, 0.58, 0.08, 1.6))
  mi <- paste("mi", ATTRS$id); r2 <- paste("r2", ATTRS$id)
  xs <- c(unlist(flr[mi]), unlist(inv[mi])); ys <- c(unlist(flr[r2]), unlist(inv[r2]))
  plot(NA, xlim = range(xs) + c(-0.03, 0.03) * diff(range(xs)), ylim = range(ys) + c(-0.04, 0.04) * diff(range(ys)),
       xaxt = "n", yaxt = "n", xlab = "", ylab = "", bty = "n")
  grid_xy()
  for (a in seq_len(nrow(ATTRS))) {
    x <- flr[[mi[a]]]; y <- flr[[r2[a]]]
    lines(x, y, col = ATTRS$col[a], lwd = 1.4 * PT)
    points(x, y, pch = 21, bg = ATTRS$col[a], col = "white", lwd = 0.8 * PT, cex = 1)
    points(inv[[mi[a]]], inv[[r2[a]]], pch = 23, bg = ATTRS$col[a], col = INK, lwd = 0.6 * PT, cex = 1.15)
  }
  # floor values, labelled once on the species line (same order on every line)
  sp <- nrow(ATTRS)
  text(flr[[mi[sp]]], flr[[r2[sp]]], sprintf("%g ha", flr$param), pos = 2, offset = 0.5,
       cex = 6.5 / 8, col = INK2)
  ax(1, at = axTicks(1), labels = sprintf("%.2f", axTicks(1)))
  ax(2, at = axTicks(2), labels = sprintf("%.2f", axTicks(2)))
  title(xlab = "Moran's I of segment means (lower = more distinct)",
        ylab = "R² (higher = more homogeneous)")
  frame_axes()
  u <- par("usr")
  legend(u[2] + 0.02 * diff(u[1:2]), u[4], xpd = NA, legend = c(ATTRS$label, "Phase-2 floor (2–10 ha)", "Inventory polygons"),
         col = c(ATTRS$col, MUTED, INK), pt.bg = c(rep(NA, nrow(ATTRS)), MUTED, MUTED),
         lty = c(rep(1, nrow(ATTRS)), NA, NA), lwd = c(rep(1.4, nrow(ATTRS)), NA, NA) * PT,
         pch = c(rep(NA, nrow(ATTRS)), 21, 23), pt.cex = c(rep(1, nrow(ATTRS)), 1, 1.15),
         pt.lwd = c(rep(1, nrow(ATTRS)), 0.8, 0.6) * PT, seg.len = 1.6,
         bty = "n", cex = 6.5 / 8, y.intersp = 1.15)
}

save_both("fig6_oversplitting_tradeoff", 5.6, 3.4, draw)

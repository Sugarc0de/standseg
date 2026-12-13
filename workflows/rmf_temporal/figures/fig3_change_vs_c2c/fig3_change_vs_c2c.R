# Fig. 3. Detected loss against NTEMS C2C harvesting.
#
#   Rscript fig3_change_vs_c2c.R        (from this folder)
#
# data/change_vs_c2c.csv      pixel and patch precision / recall, per run
# data/timing.csv             our detection year minus the C2C year (matched pixels)
# data/recall_by_year.csv     pixel recall by C2C harvest year
# data/blocks_vs_segments.csv share of harvest-block area in segments >= 80% inside a block
#
# Writes fig3_change_vs_c2c.pdf and .png next to this script. Base R only.

args <- commandArgs(trailingOnly = FALSE)
f <- sub("^--file=", "", args[grep("^--file=", args)])
if (length(f)) setwd(dirname(normalizePath(f)))

INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"
GRIDLINE <- "#e1e0d9"; AXIS <- "#c3c2b7"; NEUTRAL <- "#c3c2b7"
BLUE <- "#2a78d6"; ORANGE <- "#eb6834"
PT <- 1 / 0.75
RUN_COL <- c("AGB only" = ORANGE, "Four attributes" = BLUE)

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
frame_axes <- function() {
  box(bty = "l", col = AXIS, lwd = 0.6 * PT)
}
y_grid <- function(at) abline(h = at, col = GRIDLINE, lwd = 0.5 * PT)
pct <- function(v) paste0(round(100 * v), "%")

m <- read.csv("data/change_vs_c2c.csv", check.names = FALSE)
timing <- read.csv("data/timing.csv", check.names = FALSE)
byyear <- read.csv("data/recall_by_year.csv", check.names = FALSE)
blocks <- read.csv("data/blocks_vs_segments.csv", check.names = FALSE)
runs <- m$run

draw <- function() {
  par(ps = 8, mgp = c(1.6, 0.35, 0), tcl = -0.25, col.axis = MUTED, col.lab = INK2,
      cex.axis = 7 / 8, las = 1)
  layout(matrix(1:4, 1), widths = c(1.2, 1, 1, 1))

  # a. precision and recall
  par(mar = c(4.4, 2.6, 2.2, 0.6))
  v <- t(as.matrix(m[, c("pixel_precision", "pixel_recall", "patch_precision", "patch_recall")]))
  x <- 1:4
  plot(NA, xlim = c(0.5, 4.5), ylim = c(0, 1), xaxt = "n", yaxt = "n", xlab = "", ylab = "", bty = "n",
       xaxs = "i", yaxs = "i")
  y_grid(seq(0, 1, 0.2))
  for (k in seq_along(runs))
    rect(x + (k - 1.5) * 0.38 - 0.18, 0, x + (k - 1.5) * 0.38 + 0.18, v[, k], col = RUN_COL[runs[k]], border = NA)
  axis(1, at = x, labels = c("Pixel\nP", "Pixel\nR", "Patch\nP", "Patch\nR"), cex.axis = 6 / 8,
       padj = 0.5, col = AXIS, lwd = 0, lwd.ticks = 0.6 * PT)
  axis(2, at = seq(0, 1, 0.2), col = AXIS, lwd = 0, lwd.ticks = 0.6 * PT)
  frame_axes()
  panel_title("a", "Against C2C harvesting")
  legend(x = mean(par("usr")[1:2]), y = -0.24, legend = runs, fill = RUN_COL[runs], border = NA,
         bty = "n", horiz = TRUE, xjust = 0.5, cex = 6 / 8, xpd = NA, x.intersp = 0.5)

  # b. timing
  par(mar = c(4.4, 2.6, 2.2, 0.6))
  xs <- -3:3
  plot(NA, xlim = c(-3.6, 3.6), ylim = c(0, max(timing$share) * 1.05), xaxt = "n", yaxt = "n",
       xlab = "", ylab = "", bty = "n", xaxs = "i", yaxs = "i")
  yt <- pretty(c(0, max(timing$share)))
  y_grid(yt)
  for (k in seq_along(runs)) {
    s <- timing[timing$run == runs[k], ]
    s <- s[order(s$offset_years), ]
    rect(xs + (k - 1.5) * 0.4 - 0.19, 0, xs + (k - 1.5) * 0.4 + 0.19, s$share, col = RUN_COL[runs[k]], border = NA)
  }
  axis(1, at = xs, labels = c("≤-3", "", "-1", "0", "+1", "", "≥+3"), cex.axis = 6 / 8,
       col = AXIS, lwd = 0, lwd.ticks = 0.6 * PT)
  axis(2, at = yt, labels = pct(yt), col = AXIS, lwd = 0, lwd.ticks = 0.6 * PT)
  title(xlab = "Our year − C2C year")
  frame_axes()
  panel_title("b", "Timing")

  # c. recall by C2C year
  par(mar = c(4.4, 2.6, 2.2, 0.6))
  plot(NA, xlim = range(byyear$c2c_year) + c(-0.4, 0.4), ylim = c(0, 1), xaxt = "n", yaxt = "n",
       xlab = "", ylab = "", bty = "n", xaxs = "i", yaxs = "i")
  y_grid(seq(0, 1, 0.2))
  for (r in runs) {
    s <- byyear[byyear$run == r, ]
    lines(s$c2c_year, s$recall, col = RUN_COL[r], lwd = 1.3 * PT)
    points(s$c2c_year, s$recall, pch = 16, col = RUN_COL[r], cex = 0.55)
  }
  axis(1, at = c(2017, 2019, 2021, 2023), col = AXIS, lwd = 0, lwd.ticks = 0.6 * PT)
  axis(2, at = seq(0, 1, 0.2), labels = pct(seq(0, 1, 0.2)), col = AXIS, lwd = 0, lwd.ticks = 0.6 * PT)
  frame_axes()
  panel_title("c", "Recall by C2C year")

  # d. harvest blocks filled
  par(mar = c(4.4, 2.6, 2.2, 0.6))
  fill <- blocks$area_in_inside_segments
  plot(NA, xlim = c(0.4, 3.6), ylim = c(0, 1), xaxt = "n", yaxt = "n", xlab = "", ylab = "", bty = "n",
       xaxs = "i", yaxs = "i")
  y_grid(seq(0, 1, 0.2))
  rect(1:3 - 0.3, 0, 1:3 + 0.3, fill, col = c(BLUE, MUTED, NEUTRAL), border = NA)
  text(1:3, fill + 0.02, pct(fill), pos = 3, offset = 0, cex = 6.5 / 8, col = INK2)
  axis(1, at = 1:3, labels = c("Final\n2023", "Indep.\n2023", "Start\n2016"), cex.axis = 6 / 8,
       padj = 0.5, col = AXIS, lwd = 0, lwd.ticks = 0.6 * PT)
  axis(2, at = seq(0, 1, 0.2), labels = pct(seq(0, 1, 0.2)), col = AXIS, lwd = 0, lwd.ticks = 0.6 * PT)
  frame_axes()
  panel_title("d", "Harvest blocks filled")
}

save_both("fig3_change_vs_c2c", 7.2, 2.5, draw)

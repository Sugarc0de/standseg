# AGB of harvested pixels by years since C2C harvesting, pooled over the
# July dates 2016-2023, with the treed (20 Mg/ha) and regrowth (35 Mg/ha)
# thresholds. Patch interiors only (2 px in from the edge), product values as
# delivered.
#
#   Rscript fig_regrowth_agb.R        (from this folder)
#
# data/agb_by_years_since_harvest.csv  per pixel set ("all", "interior"), AGB
#     source ("raw", "filtered" = after the 3 x 3 spatial median) and years
#     since harvest: pixel count, 10/25/50/75/90th percentiles, share below
#     20 and 35 Mg/ha
#
# Writes fig_regrowth_agb.pdf and .png next to this script. Base R only.

args <- commandArgs(trailingOnly = FALSE)
f <- sub("^--file=", "", args[grep("^--file=", args)])
if (length(f)) setwd(dirname(normalizePath(f)))

INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"
GRIDLINE <- "#e1e0d9"; AXIS <- "#c3c2b7"; BLUE <- "#2a78d6"; ORANGE <- "#eb6834"
PT <- 1 / 0.75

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

d <- read.csv("data/agb_by_years_since_harvest.csv")
d <- d[d$pixels == "interior" & d$agb_source == "raw", ]
d <- d[order(d$years_since_harvest), ]
y <- d$years_since_harvest

draw <- function() {
  par(ps = 8, mgp = c(1.9, 0.35, 0), tcl = -0.25, col.axis = MUTED, col.lab = INK2,
      cex.axis = 7 / 8, las = 1, mar = c(3, 3.4, 0.6, 0.8))
  plot(NA, xlim = c(0, 35), ylim = c(0, 150), xaxt = "n", yaxt = "n", xlab = "", ylab = "",
       bty = "n", xaxs = "i", yaxs = "i")
  abline(h = seq(0, 150, 25), col = GRIDLINE, lwd = 0.5 * PT)
  polygon(c(y, rev(y)), c(d$p10, rev(d$p90)), col = adjustcolor(BLUE, 0.12), border = NA)
  polygon(c(y, rev(y)), c(d$p25, rev(d$p75)), col = adjustcolor(BLUE, 0.28), border = NA)
  lines(y, d$median, col = BLUE, lwd = 1.6 * PT)
  for (h in list(c(20, "Treed (20 Mg/ha)"), c(35, "Regrowth trigger (35 Mg/ha)"))) {
    abline(h = as.numeric(h[1]), col = ORANGE, lwd = 0.9 * PT, lty = 2)
    text(34.6, as.numeric(h[1]) + 2, h[2], adj = c(1, 0), cex = 6.5 / 8, col = INK2)
  }
  ax(1, at = seq(0, 35, 5)); ax(2, at = seq(0, 150, 25))
  title(xlab = "Years since harvesting (C2C)", ylab = "AGB (Mg/ha)")
  frame_axes()
  legend("topleft", legend = c("Median", "25th–75th percentile", "10th–90th percentile"),
         col = c(BLUE, adjustcolor(BLUE, 0.28), adjustcolor(BLUE, 0.12)), lwd = c(1.6 * PT, NA, NA), pch = c(NA, 15, 15), pt.cex = 1.8,
         bty = "n", cex = 6.5 / 8, inset = c(0.02, 0.02))
}

save_both("fig_regrowth_agb", 3.5, 2.8, draw)

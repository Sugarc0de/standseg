# Persistent stands: (a) AGB and (b) stem density through time, indexed to
# July 2016, by the stands' initial AGB. Persistent = treed in July 2016 and
# with identical boundaries in October 2023 (33,075 stands, 360,008 ha).
#
#   Rscript fig_persistent_trends.R        (from this folder)
#
# data/persistent_trends.csv  one row per variable, stratification, stratum and
#                             quarter: stands, area-weighted mean and median of
#                             the segment means, quartiles. Rows stratified by
#                             2018 lidar basal area ("ba2018") are a robustness
#                             check and are not drawn.
#
# Writes fig_persistent_trends.pdf and .png next to this script. Base R only.

args <- commandArgs(trailingOnly = FALSE)
f <- sub("^--file=", "", args[grep("^--file=", args)])
if (length(f)) setwd(dirname(normalizePath(f)))

INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"
GRIDLINE <- "#e1e0d9"; AXIS <- "#c3c2b7"
PT <- 1 / 0.75
# Initial AGB is a magnitude: one hue, light to dark.
STRATA <- c("< 50", "50-100", "100-150", "> 150")
LABELS <- c("< 50", "50–100", "100–150", "> 150")
COLS <- c("#9ec5f4", "#5a9be8", "#256abf", "#0d2f5c")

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

d <- read.csv("data/persistent_trends.csv", check.names = FALSE)
d <- d[d$stratified_by == "agb2016" & d$date >= "2016-07-01", ]
d$t <- as.numeric(as.Date(d$date) - as.Date("2016-01-01")) / 365.25 + 2016

panel <- function(var, letter, title, ylim) {
  plot(NA, xlim = c(2016.5, 2023.8), ylim = ylim, xaxt = "n", yaxt = "n", xlab = "", ylab = "",
       bty = "n", xaxs = "i")
  yt <- pretty(ylim); yt <- yt[yt >= ylim[1] & yt <= ylim[2]]
  abline(h = yt, col = GRIDLINE, lwd = 0.5 * PT)
  abline(h = 100, col = AXIS, lwd = 0.8 * PT)
  abline(v = 2021.5, col = MUTED, lwd = 0.8 * PT, lty = 2)
  text(2021.55, ylim[2], "mid-2021", adj = c(0, 1), cex = 6.5 / 8, col = INK2)
  for (k in seq_along(STRATA)) {
    s <- d[d$variable == var & d$stratum == STRATA[k], ]
    s <- s[order(s$t), ]
    lines(s$t, 100 * s$median / s$median[1], col = COLS[k], lwd = 0.9 * PT, lty = 3)
    lines(s$t, 100 * s$area_weighted_mean / s$area_weighted_mean[1], col = COLS[k], lwd = 1.5 * PT)
  }
  ax(1, at = 2017:2023, labels = 2017:2023)
  ax(2, at = yt, labels = yt)
  title(ylab = "% of July 2016 value")
  frame_axes()
  panel_title(letter, title)
}

draw <- function() {
  par(ps = 8, mgp = c(1.9, 0.35, 0), tcl = -0.25, col.axis = MUTED, col.lab = INK2,
      cex.axis = 7 / 8, las = 1, omi = c(0.62, 0, 0, 0))
  layout(matrix(1:2, 1))
  par(mar = c(2, 3.4, 2.4, 0.8))
  panel("agb", "a", "Aboveground biomass", c(84, 108))
  panel("dens", "b", "Stem density", c(84, 108))
  par(fig = c(0, 1, 0, 1), omi = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot.new()
  n <- sapply(STRATA, function(s) d$stands[d$variable == "agb" & d$stratum == s][1])
  legend("bottom", legend = c(sprintf("%s Mg/ha (%s stands)", LABELS, format(n, big.mark = ",", trim = TRUE)),
                              "Area-weighted mean", "Median"),
         col = c(COLS, INK2, INK2), lty = c(1, 1, 1, 1, 1, 3), lwd = c(1.5, 1.5, 1.5, 1.5, 1.5, 0.9) * PT,
         ncol = 3, bty = "n", cex = 6.5 / 8, seg.len = 1.8, inset = 0.005,
         title = "Initial AGB (July 2016)", title.adj = 0, title.col = INK2)
}

save_both("fig_persistent_trends", 7.2, 3.3, draw)

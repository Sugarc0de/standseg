# Fig. 8. Segment statistics per quarter, by segment group.
#
#   Rscript fig8_segment_stats.R        (from this folder)
#
# data/stats.csv  one row per date and group (undisturbed, post-disturbance,
#                 non-treed): segment count, mean area (ha), mean shape index,
#                 total area (ha)
#
# Writes fig8_segment_stats.pdf and .png next to this script. Base R only.

args <- commandArgs(trailingOnly = FALSE)
f <- sub("^--file=", "", args[grep("^--file=", args)])
if (length(f)) setwd(dirname(normalizePath(f)))
Sys.setenv(TZ = "UTC")

INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"
GRIDLINE <- "#e1e0d9"; AXIS <- "#c3c2b7"; NEUTRAL <- "#c3c2b7"
BLUE <- "#2a78d6"; ORANGE <- "#eb6834"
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

st <- read.csv("data/stats.csv", check.names = FALSE)
st$date <- as.Date(st$date)
groups <- data.frame(id = c("undisturbed", "post-disturbance", "non-treed"),
                     col = c(BLUE, ORANGE, NEUTRAL),
                     label = c("Undisturbed", "Post-disturbance", "Non-treed"))
dates <- sort(unique(st$date))

draw <- function() {
  par(ps = 8, mgp = c(1.7, 0.35, 0), tcl = -0.25, col.axis = MUTED, col.lab = INK2,
      cex.axis = 7 / 8, las = 1, oma = c(1.6, 0, 0, 0), mfrow = c(1, 3), mar = c(2, 3.4, 2.4, 1))
  panels <- list(list("segments", "Segments", "a"), list("mean_area_ha", "Mean area (ha)", "b"),
                 list("mean_shape_index", "Mean shape index", "c"))
  for (p in panels) {
    v <- st[[p[[1]]]]
    logy <- p[[1]] == "segments"
    r <- range(v, na.rm = TRUE)
    plot(NA, xlim = range(dates) + c(-60, 60), ylim = if (logy) r * c(0.8, 1.25) else r + c(-0.05, 0.05) * diff(r),
         log = if (logy) "y" else "", xaxt = "n", yaxt = "n", xlab = "", ylab = "", bty = "n", xaxs = "i")
    yt <- if (logy) axTicks(2, log = TRUE) else axTicks(2)
    abline(h = yt, col = GRIDLINE, lwd = 0.5 * PT)
    for (g in seq_len(nrow(groups))) {
      s <- st[st$group == groups$id[g], ]
      y <- s[[p[[1]]]][match(dates, s$date)]
      lines(dates, y, col = groups$col[g], lwd = 1.4 * PT)
    }
    yrs <- seq(2016, 2024, 2)
    ax(1, at = as.Date(paste0(yrs, "-01-01")), labels = yrs)
    ax(2, at = yt, labels = format(yt, big.mark = ",", scientific = FALSE, trim = TRUE))
    frame_axes()
    panel_title(p[[3]], p[[2]])
  }
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot.new()
  legend("bottom", legend = groups$label, col = groups$col, lwd = 1.4 * PT, horiz = TRUE, bty = "n",
         cex = 7 / 8, inset = 0.005)
}

save_both("fig8_segment_stats", 7.2, 7.2 * 0.3 + 0.25, draw)

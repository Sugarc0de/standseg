# Fig. 7. Segment evolution in a 6 x 6 km window with heavy detected loss, at
# four dates, over the one-year median AGB.
#
#   Rscript fig7_segment_evolution.R        (from this folder)
#
# A 200 x 200 pixel window of the 30 m grid, EPSG:26917.
# data/agb_mg_ha.tif         AGB (Mg/ha, one-year median) at the four panel
#                            dates, one band each
# data/first_loss_index.tif  index (data/dates.csv) of the quarter in which loss
#                            was first detected (0 none); a panel shows loss
#                            where 0 < index <= its own date index
# data/panels.csv            panel, date, date index, number of segments
# data/segment_lines.csv     segment boundaries, smoothed (three rounds of
#                            corner cutting), as vertices: panel, line, x, y
#
# Writes fig7_segment_evolution.pdf and .png next to this script. Needs terra.

args <- commandArgs(trailingOnly = FALSE)
f <- sub("^--file=", "", args[grep("^--file=", args)])
if (length(f)) setwd(dirname(normalizePath(f)))
suppressPackageStartupMessages(library(terra))

INK <- "#0b0b0b"; INK2 <- "#52514e"; ORANGE <- "#eb6834"
AGB_COL <- colorRampPalette(c("#f4f3ee", "#9fc9a8", "#3f8f5a", "#16452b"))(256)
AGB_MAX <- 220
PT <- 1 / 0.75

save_both <- function(name, w, h, draw) {
  cairo <- capabilities("cairo")
  if (cairo) cairo_pdf(paste0(name, ".pdf"), w, h, family = "Arial") else pdf(paste0(name, ".pdf"), w, h)
  draw(); dev.off()
  png(paste0(name, ".png"), w, h, units = "in", res = 300, family = "Arial",
      type = if (cairo) "cairo" else "windows")
  draw(); dev.off()
}
panel_title <- function(letter, text, cex = 1) {
  mtext(letter, side = 3, adj = 0, line = 0.4, font = 2, cex = cex, col = INK)
  mtext(text, side = 3, adj = 0, line = 0.4, cex = cex, col = INK,
        at = par("usr")[1] + strwidth(paste0(letter, "   "), cex = cex, font = 2))
}
scalebar <- function(km) {
  u <- par("usr"); dx <- u[2] - u[1]; dy <- u[4] - u[3]
  x0 <- u[1] + 0.04 * dx; y0 <- u[3] + 0.05 * dy; L <- km * 1000
  rect(x0 - 0.02 * dx, y0 - 0.025 * dy, x0 + L + 0.02 * dx, y0 + 0.065 * dy,
       col = adjustcolor("white", 0.85), border = NA)
  rect(x0, y0, x0 + L, y0 + 0.012 * dy, col = INK, border = NA)
  text(x0 + L / 2, y0 + 0.03 * dy, paste(km, "km"), pos = 3, offset = 0, cex = 6.5 / 8, col = INK)
}
agb_colours <- function(v) {
  out <- matrix("transparent", nrow(v), ncol(v))
  ok <- is.finite(v)
  out[ok] <- AGB_COL[pmin(pmax(round(v[ok] / AGB_MAX * 255) + 1, 1), 256)]
  out
}
# Vertices of many lines as one x / y pair with NA between lines.
with_breaks <- function(s) {
  n <- nrow(s)
  new <- c(s$line[-1] != s$line[-n], TRUE)
  pos <- seq_len(n) + cumsum(c(0, new[-n]))
  x <- y <- rep(NA_real_, n + sum(new))
  x[pos] <- s$x; y[pos] <- s$y
  list(x = x, y = y)
}

agb <- rast("data/agb_mg_ha.tif")
first <- as.matrix(rast("data/first_loss_index.tif"), wide = TRUE)
panels <- read.csv("data/panels.csv")
seg_lines <- read.csv("data/segment_lines.csv")
e <- as.vector(ext(agb))

PW <- 1.75; TOP <- 0.22; BOTTOM <- 0.6
draw <- function() {
  par(ps = 8)
  layout(matrix(1:4, 1))
  for (p in seq_len(nrow(panels))) {
    par(mai = c(BOTTOM, 0.025, TOP, 0.025))
    plot.new()
    plot.window(e[1:2], e[3:4], xaxs = "i", yaxs = "i")
    rasterImage(as.raster(agb_colours(as.matrix(agb[[p]], wide = TRUE))), e[1], e[3], e[2], e[4],
                interpolate = FALSE)
    lost <- first > 0 & first <= panels$date_index[p]
    over <- matrix("transparent", nrow(lost), ncol(lost))
    over[lost] <- adjustcolor(ORANGE, 0.55)
    rasterImage(as.raster(over), e[1], e[3], e[2], e[4], interpolate = FALSE)
    l <- with_breaks(seg_lines[seg_lines$panel == p, ])
    lines(l$x, l$y, col = INK, lwd = 0.35 * PT, lend = "round", ljoin = "round")
    scalebar(1)
    lab <- paste(panels$segments[p], "segments")
    u <- par("usr"); x1 <- u[2] - 0.03 * (u[2] - u[1]); y0 <- u[3] + 0.03 * (u[4] - u[3])
    w <- strwidth(lab, cex = 6.5 / 8); h <- strheight(lab, cex = 6.5 / 8)
    rect(x1 - w - 0.3 * h, y0 - 0.3 * h, x1 + 0.3 * h, y0 + 1.3 * h, col = adjustcolor("white", 0.85), border = NA)
    text(x1, y0, lab, adj = c(1, 0), cex = 6.5 / 8, col = INK)
    panel_title(letters[p], substr(panels$date[p], 1, 7))
  }

  # colour bar and note across the bottom
  par(fig = c(0, 1, 0, 1), mai = c(0, 0, 0, 0), new = TRUE)
  plot.new(); plot.window(c(0, 1), c(0, 1), xaxs = "i", yaxs = "i")
  H <- PW + TOP + BOTTOM
  y1 <- (BOTTOM - 0.12) / H; y0 <- y1 - 0.06 / H
  x <- seq(0.1, 0.9, length.out = 257)
  rect(x[-257], y0, x[-1], y1, col = AGB_COL, border = NA)
  at <- seq(0, 200, 25)
  xt <- 0.1 + 0.8 * at / AGB_MAX
  segments(xt, y0, xt, y0 - 0.02 / H, col = INK2, lwd = 0.5 * PT)
  text(xt, y0 - 0.04 / H, at, adj = c(0.5, 1), cex = 6.5 / 8, col = INK2)
  text(0.5, y0 - 0.17 / H, "AGB (Mg/ha), one-year median", adj = c(0.5, 1), cex = 7 / 8, col = INK2)
  text(0.5, 0.03 / H, "Black: segments.  Orange: area with detected AGB loss up to that date.",
       adj = c(0.5, 0), cex = 6.5 / 8, col = INK2)
}

save_both("fig7_segment_evolution", 7.2, PW + TOP + BOTTOM, draw)

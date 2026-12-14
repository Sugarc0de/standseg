# Fig. 1, structure version. Study area: (a) 2016 Landsat composite, (b) the
# 2016 segments coloured by mean Lorey's height x volume (terciles), with the
# windows of Figs. 4 and 7.
#
#   Rscript fig1_study_area_structure.R        (from this folder)
#
# All rasters are on a 90 m grid (3 x 3 blocks of the 30 m analysis grid),
# EPSG:26917 (NAD83 / UTM 17N).
# data/landsat2016_swir1_nir_red_90m.tif  Landsat 2016 proxy, bands 5, 4, 3
#                                         averaged to 90 m, reflectance x 10000
# data/segment_structure_90m.tif  mean Lorey's height (m) and volume (m3/ha) of
#                                 each 2016 segment, 1 July 2016 layers; each
#                                 block takes the segment at its centre
# data/management_unit_90m.tif   1 inside the inventory polygons (unit outline)
# data/windows.csv               extents of the Fig. 4 and Fig. 7 windows
# data/places.csv                Timmins, lon/lat
#
# Writes fig1_study_area_structure.pdf and .png next to this script. Needs terra.

args <- commandArgs(trailingOnly = FALSE)
f <- sub("^--file=", "", args[grep("^--file=", args)])
if (length(f)) setwd(dirname(normalizePath(f)))
suppressPackageStartupMessages(library(terra))

INK <- "#0b0b0b"; INK2 <- "#52514e"; AXIS <- "#c3c2b7"
# [volume class, height class]: height runs to blue, volume to orange, both
# high to deep indigo (as in the earlier Python version of this figure).
BIV <- matrix(c("#ececea", "#a9c6ec", "#3987e5",
                "#f3bd9f", "#b3a6b4", "#4a6fb8",
                "#eb6834", "#b4614d", "#33417f"), 3, byrow = TRUE)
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
# A matrix of colours drawn over a raster's extent (row 1 at the top).
draw_colours <- function(cols, r) {
  e <- as.vector(ext(r))
  rasterImage(as.raster(cols), e[1], e[3], e[2], e[4], interpolate = FALSE)
}
halo_text <- function(x, y, label, ...) {
  u <- par("cxy") * 0.06
  for (a in seq(0, 2 * pi, length.out = 13)[-13])
    text(x + u[1] * cos(a), y + u[2] * sin(a), label, col = "white", ...)
  text(x, y, label, col = INK, ...)
}
scalebar <- function(km) {
  u <- par("usr"); dx <- u[2] - u[1]; dy <- u[4] - u[3]
  x0 <- u[1] + 0.04 * dx; y0 <- u[3] + 0.05 * dy; L <- km * 1000
  rect(x0 - 0.02 * dx, y0 - 0.025 * dy, x0 + L + 0.02 * dx, y0 + 0.065 * dy,
       col = adjustcolor("white", 0.85), border = NA)
  rect(x0, y0, x0 + L, y0 + 0.012 * dy, col = INK, border = NA)
  text(x0 + L / 2, y0 + 0.03 * dy, paste(km, "km"), pos = 3, offset = 0, cex = 6.5 / 8, col = INK)
}

landsat <- rast("data/landsat2016_swir1_nir_red_90m.tif")
structure <- rast("data/segment_structure_90m.tif")
unit <- rast("data/management_unit_90m.tif")
windows <- read.csv("data/windows.csv")
places <- read.csv("data/places.csv")
e <- as.vector(ext(landsat))
crs_map <- crs(landsat)

# (a) SWIR1 / NIR / red, each stretched between its 1st and 99th percentile, gamma 0.85
b <- lapply(1:3, function(i) as.matrix(landsat[[i]], wide = TRUE))
ok <- Reduce(`&`, lapply(b, is.finite))
s <- lapply(b, function(a) {
  q <- quantile(a[ok], c(0.01, 0.99))
  pmin(pmax((a[ok] - q[1]) / (q[2] - q[1]), 0), 1)^0.85
})
rgb_cols <- matrix("transparent", nrow(ok), ncol(ok))
rgb_cols[ok] <- rgb(s[[1]], s[[2]], s[[3]])

# (b) height x volume, each cut at its terciles over the forest (by area)
hgt <- as.matrix(structure[[1]], wide = TRUE)
vol <- as.matrix(structure[[2]], wide = TRUE)
has <- is.finite(hgt) & is.finite(vol)
brk_h <- quantile(hgt[has], c(1, 2) / 3)
brk_v <- quantile(vol[has], c(1, 2) / 3)
biv_cols <- matrix("transparent", nrow(hgt), ncol(hgt))
biv_cols[has] <- BIV[cbind(findInterval(vol[has], brk_v) + 1, findInterval(hgt[has], brk_h) + 1)]

outline <- as.contour(unit, levels = 0.5)
town <- project(as.matrix(places[, c("lon", "lat")]), "EPSG:4326", crs_map)

# Graticule every half degree, labelled where it meets the bottom and left edges.
graticule <- function(left_labels) {
  xt <- c(); xl <- c(); yt <- c(); yl <- c()
  for (lon in seq(-84, -79.5, 0.5)) {
    p <- project(cbind(lon, seq(46, 51, length.out = 400)), "EPSG:4326", crs_map)
    lines(p, col = adjustcolor("white", 0.5), lwd = 0.35 * PT)
    x <- approx(p[, 2], p[, 1], xout = e[3])$y
    if (!is.na(x) && x > e[1] && x < e[2]) { xt <- c(xt, x); xl <- c(xl, sprintf("%.1f°W", abs(lon))) }
  }
  for (lat in seq(46, 50.5, 0.5)) {
    p <- project(cbind(seq(-85, -78, length.out = 400), lat), "EPSG:4326", crs_map)
    lines(p, col = adjustcolor("white", 0.5), lwd = 0.35 * PT)
    y <- approx(p[, 1], p[, 2], xout = e[1])$y
    if (!is.na(y) && y > e[3] && y < e[4]) { yt <- c(yt, y); yl <- c(yl, sprintf("%.1f°N", lat)) }
  }
  axis(1, at = xt, labels = xl, col = AXIS, lwd = 0, lwd.ticks = 0.6 * PT, tcl = -0.15,
       cex.axis = 6 / 8, mgp = c(0, 0.15, 0))
  axis(2, at = yt, labels = if (left_labels) yl else FALSE, col = AXIS, lwd = 0, lwd.ticks = 0.6 * PT,
       tcl = -0.15, cex.axis = 6 / 8, mgp = c(0, 0.25, 0), las = 1)
}

# 3 x 3 key in data coordinates, top left of panel b, with tercile breaks.
biv_key <- function() {
  u <- par("usr"); per_in <- (u[4] - u[3]) / PH
  cell <- 0.15 * per_in
  op <- par(xpd = NA); on.exit(par(op))
  x0 <- u[1] + 0.42 * per_in; y0 <- u[4] - 0.08 * per_in - 3 * cell
  for (i in 1:3) for (j in 1:3)
    rect(x0 + (j - 1) * cell, y0 + (i - 1) * cell, x0 + j * cell, y0 + i * cell, col = BIV[i, j], border = NA)
  text(x0 + (1:2) * cell, y0 - 0.03 * per_in, sprintf("%.0f", brk_h), adj = c(0.5, 1), cex = 6 / 8, col = INK2)
  text(x0 - 0.03 * per_in, y0 + (1:2) * cell, sprintf("%.0f", brk_v), adj = c(1, 0.5), cex = 6 / 8, col = INK2)
  text(x0, y0 - 0.13 * per_in, "Height (m)", adj = c(0, 1), cex = 6.5 / 8, col = INK2)
  text(x0 - 0.22 * per_in, y0 + 1.5 * cell, "Volume (m³/ha)", srt = 90, adj = c(0.5, 0),
       cex = 6.5 / 8, col = INK2)
}

PW <- 3.1                                 # map width, inches
PH <- PW * (e[4] - e[3]) / (e[2] - e[1])  # map height at the raster's aspect
MAI_BOTTOM <- 0.3; MAI_TOP <- 0.32

draw <- function() {
  par(ps = 8, col.axis = INK2, xpd = FALSE)
  layout(matrix(1:2, 1))
  for (i in 1:2) {
    par(mai = if (i == 1) c(MAI_BOTTOM, 0.45, MAI_TOP, 0.05) else c(MAI_BOTTOM, 0.25, MAI_TOP, 0.25))
    plot.new()
    plot.window(e[1:2], e[3:4], xaxs = "i", yaxs = "i")
    if (i == 1) draw_colours(rgb_cols, landsat) else draw_colours(biv_cols, landsat)
    graticule(left_labels = i == 1)
    lines(outline, col = INK, lwd = 0.6 * PT)
    scalebar(20)
    points(town, pch = 21, bg = "white", col = INK, lwd = 0.7 * PT, cex = 0.65)
    halo_text(town[1] + 55 * 30, town[2], places$name, adj = 0, cex = 6.5 / 8)
    if (i == 1) {
      panel_title("a", "2016 Landsat composite (SWIR1, NIR, red)")
    } else {
      rect(windows$xmin, windows$ymin, windows$xmax, windows$ymax, border = "white", lwd = 2.2 * PT)
      rect(windows$xmin, windows$ymin, windows$xmax, windows$ymax, border = INK, lwd = 1 * PT)
      halo_text((windows$xmin + windows$xmax) / 2, windows$ymax + 28 * 30, windows$label,
                adj = c(0.5, 0), cex = 6.5 / 8)
      panel_title("b", "2016 segments: height × volume")
      biv_key()
    }
  }
}

save_both("fig1_study_area_structure", 7.2, PH + MAI_BOTTOM + MAI_TOP, draw)

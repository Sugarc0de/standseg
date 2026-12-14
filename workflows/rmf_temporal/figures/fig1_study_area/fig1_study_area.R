# Fig. 1. Study area: (a) 2016 Landsat composite, (b) detected forest loss by
# year of first detection, 2017-2023, with the windows of Figs. 4 and 7.
#
#   Rscript fig1_study_area.R        (from this folder)
#
# All rasters are on a 90 m grid (3 x 3 blocks of the 30 m analysis grid),
# EPSG:26917 (NAD83 / UTM 17N).
# data/landsat2016_swir1_nir_red_90m.tif  Landsat 2016 proxy, bands 5, 4, 3
#                                         averaged to 90 m, reflectance x 10000
# data/first_loss_year_90m.tif   earliest year of detected loss in each block (0 none)
# data/forest_90m.tif            1 where at least half the block is forest
# data/management_unit_90m.tif   1 inside the inventory polygons (unit outline)
# data/windows.csv               extents of the Fig. 4 and Fig. 7 windows
# data/places.csv                Timmins, lon/lat
#
# Writes fig1_study_area.pdf and .png next to this script. Needs terra.

args <- commandArgs(trailingOnly = FALSE)
f <- sub("^--file=", "", args[grep("^--file=", args)])
if (length(f)) setwd(dirname(normalizePath(f)))
suppressPackageStartupMessages(library(terra))

INK <- "#0b0b0b"; INK2 <- "#52514e"; AXIS <- "#c3c2b7"; BLUE <- "#2a78d6"
ORANGE_RAMP <- c("#fde3d6", "#f9bfa3", "#f39770", "#eb6834", "#c94f1e", "#9c3a12", "#6e270a")
FOREST <- "#e4e3dd"
YEARS <- 2017:2023
YEAR_COL <- colorRampPalette(ORANGE_RAMP[-1])(length(YEARS))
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
yrs <- as.matrix(rast("data/first_loss_year_90m.tif"), wide = TRUE)
forest <- as.matrix(rast("data/forest_90m.tif"), wide = TRUE)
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

# (b) forest, then loss by first year
loss_cols <- matrix("transparent", nrow(forest), ncol(forest))
loss_cols[!is.na(forest) & forest == 1] <- FOREST
has <- !is.na(yrs) & yrs %in% YEARS
loss_cols[has] <- YEAR_COL[yrs[has] - min(YEARS) + 1]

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

PW <- 3.1                                 # map width, inches
PH <- PW * (e[4] - e[3]) / (e[2] - e[1])  # map height at the raster's aspect
MAI_BOTTOM <- 0.8; MAI_TOP <- 0.32

draw <- function() {
  par(ps = 8, col.axis = INK2, xpd = FALSE)
  layout(matrix(1:2, 1))
  for (i in 1:2) {
    par(mai = if (i == 1) c(MAI_BOTTOM, 0.45, MAI_TOP, 0.05) else c(MAI_BOTTOM, 0.25, MAI_TOP, 0.25))
    plot.new()
    plot.window(e[1:2], e[3:4], xaxs = "i", yaxs = "i")
    if (i == 1) draw_colours(rgb_cols, landsat) else draw_colours(loss_cols, landsat)
    graticule(left_labels = i == 1)
    lines(outline, col = INK, lwd = 0.6 * PT)
    scalebar(20)
    points(town, pch = 21, bg = "white", col = INK, lwd = 0.7 * PT, cex = 0.65)
    halo_text(town[1] + 55 * 30, town[2], places$name, adj = 0, cex = 6.5 / 8)
    if (i == 1) {
      panel_title("a", "2016 Landsat composite (SWIR1, NIR, red)")
    } else {
      rect(windows$xmin, windows$ymin, windows$xmax, windows$ymax, border = BLUE, lwd = 1 * PT)
      halo_text((windows$xmin + windows$xmax) / 2, windows$ymax + 28 * 30, windows$label,
                adj = c(0.5, 0), cex = 6.5 / 8)
      panel_title("b", "Detected forest loss by year, 2017–2023")

      # colour bar below the map
      u <- par("usr"); per_in <- (u[4] - u[3]) / PH
      x <- seq(u[1] + 0.1 * (u[2] - u[1]), u[2] - 0.1 * (u[2] - u[1]), length.out = length(YEARS) + 1)
      y1 <- u[3] - 0.3 * per_in; y0 <- y1 - 0.09 * per_in
      par(xpd = NA)
      rect(x[-length(x)], y0, x[-1], y1, col = YEAR_COL, border = NA)
      text((x[-1] + x[-length(x)]) / 2, y0 - 0.03 * per_in, YEARS, adj = c(0.5, 1), cex = 6.5 / 8, col = INK2)
      text(mean(u[1:2]), y0 - 0.2 * per_in, "Year of first detected loss", adj = c(0.5, 1), cex = 7 / 8, col = INK2)
      par(xpd = FALSE)
    }
  }
}

save_both("fig1_study_area", 7.2, PH + MAI_BOTTOM + MAI_TOP, draw)

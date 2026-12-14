# Fig. 4. Boundary change between July 2016 and July 2023 away from detected
# change, (a) temporal method, (b) independent segmentation of each date.
#
#   Rscript fig4_boundary_stability_map.R        (from this folder)
#
# A 200 x 200 pixel (6 x 6 km) window of the 30 m grid, EPSG:26917.
# data/segments_<method>_<year>.tif  segment ids (0 outside the forest)
# data/change_buffer.tif   1 where change was detected 2016-2023, buffered by
#                          2 pixels; boundaries there are excluded
# data/forest.tif          1 in the forest
# data/baseline_stability.csv  map-wide share of boundaries unchanged (titles)
#
# Boundaries are recomputed here from the segment ids: an edge between two
# pixels with different non-zero ids. Writes fig4_boundary_stability_map.pdf
# and .png next to this script. Needs terra.

args <- commandArgs(trailingOnly = FALSE)
f <- sub("^--file=", "", args[grep("^--file=", args)])
if (length(f)) setwd(dirname(normalizePath(f)))
suppressPackageStartupMessages(library(terra))

INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"
BLUE <- "#2a78d6"; ORANGE <- "#eb6834"
FOREST <- "#EDEDE8"; EXCLUDED <- "#FADBCC"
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
  mtext(letter, side = 3, adj = 0, line = 0.5, font = 2, cex = cex, col = INK)
  mtext(text, side = 3, adj = 0, line = 0.5, cex = cex, col = INK,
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

mat <- function(file) as.matrix(rast(file), wide = TRUE)
template <- rast("data/forest.tif")
e <- as.vector(ext(template)); res_m <- res(template)[1]
forest <- mat("data/forest.tif") == 1
excluded <- mat("data/change_buffer.tif") == 1
calm <- !excluded
stab <- read.csv("data/baseline_stability.csv")
stab <- stab[stab$from == "2016-07-01" & stab$to == "2023-07-09", ]

# Edges between horizontally (right) and vertically (down) adjacent pixels.
edges <- function(s) {
  s[is.na(s)] <- 0
  n <- ncol(s); m <- nrow(s)
  list(right = s[, -n] != s[, -1] & s[, -n] > 0 & s[, -1] > 0,
       down = s[-m, ] != s[-1, ] & s[-m, ] > 0 & s[-1, ] > 0)
}
calm_pairs <- list(right = calm[, -ncol(calm)] & calm[, -1], down = calm[-nrow(calm), ] & calm[-1, ])
draw_edges <- function(right, down, col, lwd) {
  i <- which(right, arr.ind = TRUE)   # vertical line on the right side of pixel (row, col)
  segments(e[1] + i[, 2] * res_m, e[4] - (i[, 1] - 1) * res_m, e[1] + i[, 2] * res_m, e[4] - i[, 1] * res_m,
           col = col, lwd = lwd, lend = "butt")
  i <- which(down, arr.ind = TRUE)    # horizontal line below pixel (row, col)
  segments(e[1] + (i[, 2] - 1) * res_m, e[4] - i[, 1] * res_m, e[1] + i[, 2] * res_m, e[4] - i[, 1] * res_m,
           col = col, lwd = lwd, lend = "butt")
}

bg <- matrix("white", nrow(forest), ncol(forest))
bg[forest] <- FOREST
bg[forest & excluded] <- EXCLUDED

methods <- list(list("temporal", "Temporal (this method)", stab$temporal_unchanged, "a"),
                list("independent", "Independent per date", stab$independent_unchanged, "b"))

PW <- 3.45
draw <- function() {
  par(ps = 8)
  layout(matrix(1:2, 1))
  for (m in methods) {
    par(mai = c(0.3, 0.075, 0.25, 0.075))
    plot.new()
    plot.window(e[1:2], e[3:4], xaxs = "i", yaxs = "i")
    rasterImage(as.raster(bg), e[1], e[3], e[2], e[4], interpolate = FALSE)
    a <- edges(mat(sprintf("data/segments_%s_2016.tif", m[[1]])))
    b <- edges(mat(sprintf("data/segments_%s_2023.tif", m[[1]])))
    for (k in c("right", "down")) {
      a[[k]] <- a[[k]] & calm_pairs[[k]]; b[[k]] <- b[[k]] & calm_pairs[[k]]
    }
    draw_edges(a$right & b$right, a$down & b$down, MUTED, 0.4 * PT)     # in both years
    draw_edges(a$right & !b$right, a$down & !b$down, ORANGE, 0.7 * PT)  # 2016 only
    draw_edges(!a$right & b$right, !a$down & b$down, BLUE, 0.7 * PT)    # 2023 only
    scalebar(1)
    panel_title(m[[4]], sprintf("%s: %.1f%% unchanged", m[[2]], 100 * m[[3]]))
  }
  par(fig = c(0, 1, 0, 1), mai = c(0, 0, 0, 0), new = TRUE, lend = "butt")
  plot.new()
  legend("bottom", legend = c("boundary in both 2016 and 2023", "2016 only (removed)", "2023 only (new)",
                              "detected change (excluded)"),
         col = c(MUTED, ORANGE, BLUE, EXCLUDED), lwd = c(1, 1.5, 1.5, 7) * PT, seg.len = 1.5,
         horiz = TRUE, bty = "n", cex = 6.5 / 8, inset = 0.005, x.intersp = 0.6,
         text.width = strwidth(c("boundary in both 2016 and 2023", "2016 only (removed)", "2023 only (new)",
                                 "detected change (excluded)"), cex = 6.5 / 8) * 1.1)
}

save_both("fig4_boundary_stability_map", 7.2, PW + 0.55, draw)

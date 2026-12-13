# Fig. 2. Workflow diagram. No data: the boxes and arrows are drawn here.
#
#   Rscript fig2_workflow.R        (from this folder)
#
# Writes fig2_workflow.pdf and fig2_workflow.png next to this script.
# Base R graphics only.

args <- commandArgs(trailingOnly = FALSE)
f <- sub("^--file=", "", args[grep("^--file=", args)])
if (length(f)) setwd(dirname(normalizePath(f)))

INK <- "#0b0b0b"; INK2 <- "#52514e"; MUTED <- "#898781"
AXIS <- "#c3c2b7"; BLUE <- "#2a78d6"
PT <- 1 / 0.75        # lwd units per point

save_both <- function(name, w, h, draw) {
  cairo <- capabilities("cairo")
  if (cairo) cairo_pdf(paste0(name, ".pdf"), w, h, family = "Arial") else pdf(paste0(name, ".pdf"), w, h)
  draw(); dev.off()
  png(paste0(name, ".png"), w, h, units = "in", res = 300, family = "Arial",
      type = if (cairo) "cairo" else "windows")
  draw(); dev.off()
}

draw <- function() {
  par(mar = c(0, 0, 0, 0), ps = 8)
  plot.new()
  # Canvas units as in the original layout; y runs down.
  plot.window(xlim = c(14, 746), ylim = c(372, 44), xaxs = "i", yaxs = "i")
  W <- 128; H <- 72
  cx <- c(88, 233, 378, 523, 668)
  ya <- 70; yb <- 198; yc <- 310
  cex_name <- 7.5 / 8; cex_body <- 6.5 / 8

  arrow <- function(x, y) {
    n <- length(x)
    if (n > 2) lines(x[-n], y[-n], col = MUTED, lwd = 0.8 * PT, lend = "butt")
    arrows(x[n - 1], y[n - 1], x[n], y[n], length = 0.04, angle = 25, col = MUTED, lwd = 0.8 * PT)
  }
  box <- function(x, y0, name, body = character(), main = FALSE, w = W, h = H) {
    rect(x - w / 2 + 6, y0 + 6, x + w / 2 - 6, y0 + h - 6,
         col = if (main) adjustcolor(BLUE, 0.12) else "white",
         border = if (main) BLUE else AXIS, lwd = (if (main) 1.2 else 0.8) * PT)
    if (length(body)) {
      text(x, y0 + 24, name, font = 2, cex = cex_name, col = INK)
      text(x, y0 + 42 + 15 * (seq_along(body) - 1), body, cex = cex_body,
           col = if (main) INK else INK2)
    } else {
      text(x, y0 + h / 2, name, font = 2, cex = cex_name, col = INK)
    }
  }

  text(24, 60, "First date (July 2016)", adj = 0, font = 2, cex = cex_body, col = INK2)
  text(24, 188, "Each later quarter (Tn)", adj = 0, font = 2, cex = cex_body, col = INK2)
  gap <- 6
  for (i in 1:4) {
    arrow(c(cx[i] + W / 2 - gap, cx[i + 1] - W / 2 + gap), rep(ya + H / 2, 2))
    arrow(c(cx[i] + W / 2 - gap, cx[i + 1] - W / 2 + gap), rep(yb + H / 2, 2))
  }
  arrow(c(cx[5], cx[5], cx[4], cx[4]), c(ya + H - gap, 170, 170, yb + gap))
  arrow(c(cx[5], cx[5]), c(yb + H - gap, yc + gap))
  arrow(c(610, cx[4], cx[4]), c(yc + 30, yc + 30, yb + H - gap))
  text(595, 163, "start map", pos = 3, offset = 0, cex = cex_body, col = INK2)
  text(cx[4] - 8, yc + 30, "next quarter", adj = 1, cex = cex_body, col = INK2)

  box(cx[1], ya, "Landsat 2016", "6 bands, 30 m")
  box(cx[2], ya, "Phase 1", c("micro-segments", "Landsat, t = 50"))
  box(cx[3], ya, "Phase 2", c("on 4 attributes", "floor 2 ha"))
  box(cx[4], ya, "Ward merge", c("whole map", "global-score cut"))
  box(cx[5], ya, "Map, Jul 2016", "44,763 segments", main = TRUE)
  box(cx[1], yb, "Attributes, Tn", c("AGB, height,", "cover, density"))
  box(cx[2], yb, "Change mask", c("1-yr medians,", "confirmed, ≥1 ha"))
  box(cx[3], yb, "Phase 1", c("inside the mask", "4 attributes"))
  box(cx[4], yb, "Overlay", c("replace, keep,", "split remainders"))
  box(cx[5], yb, "Develop, merge", c("phase 2, then", "merge new only"))
  box(cx[5], yc, "Map at Tn", main = TRUE, h = 60)
}

save_both("fig2_workflow", 7.2, 7.2 * 330 / 760, draw)

## Builds man/figures/logo.png and logo.svg: the year rune jera (ᛃ) as two
## interlocking chevrons, day (amber) and night (blue), in a hexagon. Run
## from the package root.
logo <- function() {
  op <- graphics::par(mar = c(0, 0, 0, 0), bg = NA)
  on.exit(graphics::par(op))
  graphics::plot.new()
  graphics::plot.window(c(-1, 1), c(-1.155, 1.155), asp = 1)
  a <- pi / 6 + seq(0, 5) * pi / 3
  graphics::polygon(1.12 * cos(a), 1.12 * sin(a), col = "#F6F1E7", border = "#1F2A24", lwd = 14)
  ## the rune: an upper "<" and a lower ">", arms of length l from their
  ## vertices; their inner arms run parallel, a gap apart, as in the glyph
  chevron <- function(vx, vy, dir, col, l = 0.46, k = 0.82, up = 0.1) {
    graphics::lines(0.066 + k * (vx + dir * c(l, 0, l)), up + k * (vy + c(l, 0, -l)),
      col = col, lwd = 26, lend = "round", ljoin = "mitre"
    )
  }
  chevron(-0.36, 0.52, 1, "#D9932B")
  chevron(0.20, -0.35, -1, "#2F4F8F")
  graphics::text(0, -0.86, "jera", col = "#1F2A24", cex = 2.4, family = "serif", font = 2)
}
dir.create("man/figures", showWarnings = FALSE)
grDevices::png("man/figures/logo.png", width = 518, height = 600, bg = "transparent", res = 120)
logo()
grDevices::dev.off()
grDevices::svg("man/figures/logo.svg", width = 518 / 120, height = 600 / 120, bg = "transparent")
logo()
grDevices::dev.off()

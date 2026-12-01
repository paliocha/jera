## Builds man/figures/logo.png and logo.svg: the year rune jēra (ᛃ, U+16C3)
## in a hexagon, with the name below. The glyph comes from a font with the
## Runic block (Apple Symbols on macOS; Noto Sans Runic elsewhere): the
## PNG is drawn by ragg and the SVG by cairo, which stores the glyphs as
## outlines, so neither file needs the font to be viewed. Run from the
## package root.
rune <- intToUtf8(0x16C3)
name <- paste0("j", intToUtf8(0x113), "ra")
font <- intersect(c("Apple Symbols", "Noto Sans Runic"), systemfonts::system_fonts()$family)[1]
if (is.na(font)) stop("no font with the Runic block (Apple Symbols or Noto Sans Runic)")
logo <- function() {
    op <- graphics::par(mar = c(0, 0, 0, 0), bg = NA)
    on.exit(graphics::par(op))
    graphics::plot.new()
    graphics::plot.window(c(-1, 1), c(-1.155, 1.155), asp = 1)
    a <- pi / 6 + seq(0, 5) * pi / 3
    graphics::polygon(1.12 * cos(a), 1.12 * sin(a), col = "#F6F1E7", border = "#1F2A24", lwd = 14)
    graphics::text(0, 0.12, rune, col = "#2F4F8F", cex = 19, family = font)
    graphics::text(0, -0.78, name, col = "#1F2A24", cex = 2.4, family = "serif", font = 2)
}
dir.create("man/figures", showWarnings = FALSE)
ragg::agg_png("man/figures/logo.png", width = 518, height = 600, background = "transparent", res = 120)
logo()
grDevices::dev.off()
grDevices::svg("man/figures/logo.svg", width = 518 / 120, height = 600 / 120, bg = "transparent")
logo()
grDevices::dev.off()

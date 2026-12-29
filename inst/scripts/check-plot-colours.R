## The default colours of plotCurves() under simulated colour blindness
## and in grey (#207).
##   Rscript inst/scripts/check-plot-colours.R [colour1 colour2]
## Needs the colorspace package (Zeileis et al. 2020,
## doi:10.18637/jss.v096.i01), which is not a dependency of jera: it is
## used here only. Without arguments the colours are the default of
## `col` in plotCurves().
##
## For normal vision, for the three kinds of dichromacy (simulated at
## full severity; Machado et al. 2009, doi:10.1109/TVCG.2009.113) and
## for the colours without chroma (print in grey), the script gives the
## two colours as they are seen, their lightness L* and their distance
## in CIELAB (Delta E 1976, the Euclidean distance; a difference that is
## just noticeable is about 2.3). The rule: the two colours are at least
## 20 apart under each kind of dichromacy. In grey they need not be: the
## groups differ in line type and point shape there.
if (!requireNamespace("colorspace", quietly = TRUE)) {
    stop("this script needs the colorspace package")
}
col <- commandArgs(TRUE)
if (length(col) != 2L) {
    col <- eval(formals(jera::plotCurves)$col)
}
seen <- list(
    normal = identity,
    deutan = colorspace::deutan,
    protan = colorspace::protan,
    tritan = colorspace::tritan,
    grey = colorspace::desaturate
)
lab <- \(x) methods::as(colorspace::hex2RGB(x), "LAB")@coords
out <- do.call(
    rbind,
    lapply(names(seen), \(v) {
        s <- seen[[v]](col)
        L <- lab(s)
        data.frame(
            vision = v,
            first = s[1],
            second = s[2],
            L1 = round(L[1, "L"], 1),
            L2 = round(L[2, "L"], 1),
            deltaE = round(sqrt(sum((L[1, ] - L[2, ])^2)), 1)
        )
    })
)
print(out, row.names = FALSE)
cvd <- out$deltaE[out$vision %in% c("deutan", "protan", "tritan")]
cat(
    "smallest distance under dichromacy:",
    min(cvd),
    if (min(cvd) >= 20) "(at least 20: passes)" else "(below 20: fails)",
    "\ndistance in grey:",
    out$deltaE[out$vision == "grey"],
    "(the line types solid and dashed and the shapes circle and",
    "triangle separate the groups there)\n"
)

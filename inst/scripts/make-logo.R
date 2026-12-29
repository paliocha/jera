## Build the jera package badge from the package root with
## Rscript inst/scripts/make-logo.R
## Only the PNG renderer needs install.packages("rsvg"). No fonts or
## external artwork are needed. All coordinates use the SVG viewBox.
local({
    if (!requireNamespace("rsvg", quietly = TRUE)) {
        stop('To build the logo, run install.packages("rsvg") first.')
    }

    pine <- "#193D34"
    moss <- "#BBD077"
    olive <- "#59752C"
    paper <- "#F7F2E1"
    frame <- "M433 13 L855 256.35 V743.65 L433 987 L11 743.65 V256.35 Z"

    path <- function(id, d, fill, extra = "") {
        sprintf('<path id="%s" d="%s" fill="%s"%s/>', id, d, fill, extra)
    }

    ## Cubic Hermite interpolation, 24 segments per fundamental period.
    ## Convert endpoint values and slopes to SVG Bezier control points.
    curve <- function(x, y, slope) {
        step <- diff(x) / 3
        i <- seq_along(step)
        j <- i + 1L
        xy <- function(x, y) chartr(",", ".", sprintf("%.3f %.3f", x, y))
        segments <- paste0(
            "C",
            xy(x[i] + step, y[i] + step * slope[i]),
            " ",
            xy(x[j] - step, y[j] - step * slope[j]),
            " ",
            xy(x[j], y[j])
        )
        paste(c(paste0("M", xy(x[1], y[1])), segments), collapse = " ")
    }

    ## Each band shows a fitted function and its two Fourier components.
    ## The second profile is delayed by a quarter cycle and scaled by 0.8.
    band <- function(id, origin, amplitude, levels, base, fill, edge, tint) {
        period <- 416
        x <- c(seq(11, 855, by = period / 24), 855)
        k <- 2 * pi / period
        t <- k * (x - origin)
        f <- amplitude * 36 * cos(t)
        g <- amplitude * 14 * sin(2 * t)
        df <- -amplitude * 36 * k * sin(t)
        dg <- amplitude * 28 * k * cos(2 * t)

        ## SVG y increases downwards. Only the sum extends to the hex tip.
        total <- curve(x, levels[1] - f - g, -df - dg)
        first <- curve(x, levels[2] - f, -df)
        second <- curve(x, levels[3] - g, -dg)
        close <- sprintf(" L855 %d L11 %d Z", base, base)
        c(
            sprintf('<g id="Function-%s">', id),
            path(
                paste0(id, "-sum"),
                paste0(total, " L855 743.65 L433 987 L11 743.65 Z"),
                fill
            ),
            path(
                paste0(id, "-contour"),
                total,
                "none",
                sprintf(' stroke="%s" stroke-width="12"', edge)
            ),
            path(
                paste0(id, "-fundamental"),
                paste0(first, close),
                tint,
                ' fill-opacity="0.36"'
            ),
            path(
                paste0(id, "-second-harmonic"),
                paste0(second, close),
                tint,
                ' fill-opacity="0.54"'
            ),
            "</g>"
        )
    }

    ## Hand-drawn Fraktur lettering. Keep the macron and swashes in the
    ## artwork so their shape and spacing are independent of font fallback.
    letters <- c(
        j = paste(
            "M-48 38 C-35 -8 3 12 30 -3 C44 6 44 13 44 27 L43 92",
            "C43 131 10 154 -20 154 C-44 154 -61 141 -61 123",
            "C-61 107 -47 96 -32 96 Q-20 96 -13 105 Q-22 108 -29 119",
            "Q-42 106 -54 114 C-60 135 -43 147 -22 147",
            "C6 147 19 121 19 97 L20 32 Q20 15 6 15",
            "C-11 16 -33 4 -45 39 Z M13 -22 Q24 -28 30 -41",
            "Q35 -34 43 -32 Q36 -18 20 -13 Z"
        ),
        e = paste(
            "M102 -3 Q119 8 131 27 L81 61 Q88 78 107 85 Q119 81 129 73",
            "L132 78 Q113 96 94 103 C69 94 55 76 56 53",
            "C57 29 74 12 102 -3 Z M92 12 Q73 26 79 53",
            "L107 33 Q102 21 92 12 Z"
        ),
        macron = paste(
            "M62 -19 L80 -38 C92 -30 112 -28 128 -39 L131 -36",
            "L115 -17 C96 -22 83 -24 65 -15 Z"
        ),
        r = paste(
            "M134 16 L154 -3 Q165 4 167 19 Q181 7 195 -3",
            "C207 6 211 21 208 35 L187 49 Q190 29 179 20 L167 29",
            "L167 67 Q167 83 182 86 L160 103 Q143 96 143 74",
            "L144 34 Q144 20 136 20 Z"
        ),
        a = paste(
            "M217 15 Q238 8 256 -3 Q270 9 289 20 L288 68",
            "C288 80 294 87 305 87 C322 87 329 65 344 65",
            "C356 65 366 73 364 90 L361 90 C350 60 327 101 290 103",
            "Q275 99 267 85 Q247 92 230 103 Q215 92 215 76",
            "Q215 53 260 32 L239 14 L220 21 Z M265 39",
            "Q225 60 244 86 L264 75 Z"
        )
    )

    ## The two contours of U+16C3 from Noto Sans Runic. The rune is
    ## phi times the nominal x-height. Divide the open space in that ratio.
    phi <- (1 + sqrt(5)) / 2
    h <- 105 * 1.33 * phi
    cy <- 696 + (974.3 - 696 - h) / (1 + phi) + h / 2
    position <- sprintf(
        "translate(433 %.9f) scale(%.12f) translate(-254 484)",
        cy,
        h / 482
    )
    rune <- c(
        sprintf(
            '<g id="Noto-Sans-Runic-U16C3" transform="%s">',
            chartr(",", ".", position)
        ),
        path(
            "U16C3-upper",
            paste(
                "M172 -393 L97 -498 L97 -590 L236 -725",
                "L236 -625 L166 -555 L166 -549 L241 -445 Z"
            ),
            paper
        ),
        path(
            "U16C3-lower",
            paste(
                "M272 -243 L272 -343 L342 -413 L342 -419",
                "L267 -523 L336 -575 L411 -470 L411 -378 Z"
            ),
            moss
        ),
        "</g>"
    )

    svg <- c(
        '<svg xmlns="http://www.w3.org/2000/svg" width="518" height="600"',
        '     viewBox="0 0 866 1000" role="img" aria-labelledby="title">',
        '<title id="title">j&#x113;ra &#xB7; Fourier</title>',
        path("paper", frame, paper),
        band("A", 407, 1, c(459, 501, 521), 553, moss, olive, "#FFFFFF"),
        band("B", 407 + 104, 0.8, c(612, 650, 665), 696, pine, pine, moss),
        '<g id="jera" fill-rule="evenodd"',
        '   transform="translate(435 216) scale(1.33) translate(-150 0)">',
        path(names(letters), letters, pine),
        "</g>",
        rune,
        path(
            "border",
            frame,
            "none",
            sprintf(
                ' stroke="%s" stroke-width="22" stroke-linejoin="round"',
                pine
            )
        ),
        "</svg>"
    )

    ## Render the same SVG that ships with the package. The background
    ## outside the badge remains transparent in both files.
    out <- file.path("man", "figures")
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    source <- file.path(out, "logo.svg")
    writeLines(svg, source)
    rsvg::rsvg_png(
        source,
        file.path(out, "logo.png"),
        width = 518,
        height = 600
    )
})

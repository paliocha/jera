# jēra <img src="man/figures/logo.png" align="right" height="139" alt="jēra logo: the name above two curves with their Fourier components, and the year rune" />

[![Test R-universe](https://github.com/paliocha/jera/actions/workflows/r-universe.yaml/badge.svg)](https://github.com/paliocha/jera/actions/workflows/r-universe.yaml)

**J**oint **E**mpirical-Bayes **R**hythm **A**nalysis, named after the year
rune ᛃ: compares time courses of expression between conditions, such as
long and short days. Each gene becomes a curve in a basis of time, Fourier
harmonics for daily rhythms or B-splines for seasons, within an edgeR,
DESeq2 or limma model. The curves are shrunk jointly across all genes, and
each gene is classed as arrhythmic, same, change, gain or loss (after
Pelikan et al. 2022); with more than two conditions it also gets the most
probable pattern of shared curves. Amplitudes, peak times and phase shifts
come with standard errors, repeatedly sampled plants get their own curves,
and unwanted variation can be removed (opt-in). See the vignette for a
worked example on *Melica ciliata* under long and short days.

```r
BiocManager::install("jera")           # the Bioconductor release, after acceptance
BiocManager::install("paliocha/jera")  # the development version
```

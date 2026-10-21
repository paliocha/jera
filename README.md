# jera <img src="man/figures/logo.png" align="right" height="139" alt="jera logo: the year rune" />

**J**oint **E**mpirical-Bayes **R**hythm **A**nalysis, named after the year
rune ᛃ: compares diel or seasonal time courses between two conditions as
functional data. Features are classed as arrhythmic, same, change, gain or
loss (after Pelikan et al. 2022), with both curves shrunk jointly by
multivariate adaptive shrinkage, replicate variance propagated to curve
summaries, random curves for repeated individuals and removal of unwanted
variation from replicate sets. See the vignette for a worked example on
*Melica ciliata* under long and short days.

```r
BiocManager::install("jera")   # after acceptance; until then from source
```

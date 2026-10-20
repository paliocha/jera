#' Diel RNA-seq of Melica ciliata under long and short days
#'
#' Leaf transcriptomes of the grass *Melica ciliata* sampled every 4 h
#' under long days (LD, 16 h light : 8 h dark) and short days (SD, 8 h
#' light : 16 h dark) at a constant 17 °C. Seedlings germinated on 26-27
#' August 2018 and were acclimated for 7-8 days in four growth chambers
#' (two per photoperiod) before destructive sampling on 1-2 October 2018,
#' one plant per library. Two LD outlier libraries were removed, leaving
#' 3-4 biological replicates per photoperiod and time point.
#'
#' @format A `SummarizedExperiment` with 20,714 genes (expressed by
#'     `edgeR::filterByExpr()` over photoperiod x time) and 46 libraries.
#'     Assay `counts`: Salmon gene-level estimated counts, rounded.
#'     `colData`: `photoperiod` (factor, LD reference), `ZT` (zeitgeber
#'     time in hours, lights on at ZT0 in both photoperiods; lights off at
#'     ZT16 in LD and ZT8 in SD, also in `metadata()$lightsOff`),
#'     `chamber`, `block` (chamber pair, crossed with photoperiod),
#'     `samplingDate` and `RIN`. `rowData`: `symbol`, `riceSymbol`,
#'     best Arabidopsis hit `arabidopsis` and `description`.
#' @details Gene symbols come from automated sources (curated where
#'     available, else rice orthologs or eggNOG names) and can mislead: the
#'     gene labelled `PPD1` (Mecil.2G148600, best Arabidopsis hit AT4G15510)
#'     is a PsbP-domain protein, not Photoperiod-1. The grass PPD1 (PRR37)
#'     is Mecil.8G180000, labelled `PRR9` with rice symbol `Hd2`; FT1
#'     (VRN3, rice Hd3a) is Mecil.4G307800. Use `riceSymbol` and
#'     `arabidopsis` to check candidate genes.
#' @source Created by `inst/scripts/make-melica.R` from nf-core/rnaseq
#'     (STAR-Salmon) output.
#' @examples
#' data(melica)
#' table(melica$photoperiod, melica$ZT)
#' \donttest{
#' res <- compareCurves(melica[1:500, ],
#'     time = "ZT", group = "photoperiod",
#'     basis = timeBasis("fourier", K = 2, period = 24)
#' )
#' table(res$category)
#' }
"melica"

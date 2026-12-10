#' Diel RNA-seq of Melica ciliata under long and short days
#'
#' Leaf transcriptomes of the grass *Melica ciliata* sampled every 4 h
#' under long days (LD, 16 h light : 8 h dark) and short days (SD, 8 h
#' light : 16 h dark) at a constant 17 °C. Seedlings germinated on 26-27
#' August 2018 and were acclimated for 7-8 days in four growth chambers
#' (two per photoperiod) before destructive sampling on 1-2 October 2018,
#' one plant per library. Both photoperiods are centred on noon (lights on
#' 04:00-20:00 in LD and 08:00-16:00 in SD, in `metadata()$lightsOn` and
#' `$lightsOff` as clock times), as in the Stipeae experiment of the same
#' study, and plants were sampled at the same clock times (03:00 to 23:00
#' every 4 h; the sample sheet labels these times in hours since LD lights
#' on, 4 h less). `ZT` aligns lights on (ZT0) in both photoperiods; lights
#' go off at ZT16 in LD and ZT8 in SD. The time axis decides what counts
#' as the same rhythm: on `ZT` a gene that tracks dawn has the same curve
#' in both photoperiods, one that tracks noon peaks 4 h and one that
#' tracks dusk 8 h earlier under SD (on `clock`: dawn 4 h later, noon the
#' same, dusk 4 h earlier). Two LD outlier libraries were removed, leaving
#' 3-4 biological replicates per photoperiod and time point.
#'
#' @format A `SummarizedExperiment` with 21,561 genes (expressed by
#'     `edgeR::filterByExpr()` over photoperiod x time) and 46 libraries.
#'     Assay `counts`: Salmon gene-level estimated counts, rounded.
#'     `colData`: `photoperiod` (factor, LD reference), `clock` (sampling
#'     time of day in hours: 3, 7, ..., 23), `ZT` (zeitgeber time, hours
#'     since lights on; also 3, 7, ..., 23, but at other clock times),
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
#' @source Raw reads: European Nucleotide Archive, study PRJEB74024.
#'     Reads were aligned with STAR and quantified with Salmon by
#'     nf-core/rnaseq 3.28 against the *Melica ciliata* genome of the
#'     Joint Genome Institute (JGI), gene annotation v1.1. The counts
#'     take every sequencing lane of a library: ENA registers part of the
#'     *Melica* runs as *Oloptum miliaceum*, so runs were assigned to
#'     libraries by the library ID in their file names.
#'     `inst/scripts/make-melica.R` builds the object from the gene-level
#'     counts. The data are the maintainer's own and come with the package
#'     under its licence.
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

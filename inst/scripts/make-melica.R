## Builds data/melica.rda from the nf-core/rnaseq (STAR-Salmon) output of
## the Melica ciliata long-day/short-day diel experiment. Run from the
## package root with the raw files in Melica/ (not distributed). The counts
## take every sequencing lane of a library: ENA (PRJEB74024) registers part
## of the Melica runs as Oloptum miliaceum, so the runs were assigned to
## libraries by the library ID in the submitted file names.
library(SummarizedExperiment)
d <- "Melica"
cnt <- read.delim(
    file.path(d, "counts/all_lanes/salmon.merged.gene_counts.tsv"),
    row.names = 1,
    check.names = FALSE
)[, -1]
colnames(cnt) <- sub("_.*", "", colnames(cnt))
rownames(cnt) <- sub("[.]v[0-9.]+$", "", rownames(cnt))

m <- read.delim(file.path(d, "counts/sample_metadata_full.tsv"))
m <- m[!is.na(m$ZT) & !m$sample_id %in% c("M06", "M24"), ] # QC outliers
## both photoperiods are centred on noon (Paliocha et al., Stipeae
## photoperiod experiment): lights on 04:00-20:00 (LD), 08:00-16:00 (SD);
## the sampling labels in the metadata (3, 7, ..., 23) are hours since LD
## lights on (04:00), not clock times: clock = label + 4, as in the Stipeae
## data of the same experiment (LHY then peaks at dawn in LD, as in Nassella
## and Oloptum from the same chambers)
lightsOn <- c(LD = 4, SD = 8)
lightsOff <- c(LD = 20, SD = 16)
cd <- DataFrame(
    photoperiod = factor(m$condition, c("LD", "SD")),
    clock = (m$ZT + 4) %% 24,
    ZT = (m$ZT + 4 - lightsOn[m$condition]) %% 24,
    chamber = factor(m$chamber),
    block = factor(m$block),
    samplingDate = as.Date(m$sampling_date),
    RIN = m$RIN,
    row.names = m$sample_id
)
cd <- cd[order(cd$photoperiod, cd$clock, rownames(cd)), ]
y <- round(as.matrix(cnt[, rownames(cd)]))
storage.mode(y) <- "integer"
keep <- edgeR::filterByExpr(y, group = interaction(cd$photoperiod, cd$clock))

a <- read.delim(file.path(d, "annotation/melica_gene_symbols.tsv"))
a <- a[match(rownames(y)[keep], a$melica_gene), ]
rd <- DataFrame(
    symbol = a$label,
    riceSymbol = a$rice_symbol,
    arabidopsis = a$best_arabi_gene,
    description = a$defline_short
)
rd[] <- lapply(rd, function(x) replace(x, x %in% c("", "\"\""), NA))

melica <- SummarizedExperiment(
    list(counts = y[keep, ]),
    rowData = rd,
    colData = cd,
    metadata = list(
        lightsOn = lightsOn,
        lightsOff = lightsOff,
        temperature = 17,
        source = "nf-core/rnaseq STAR-Salmon gene counts, rounded"
    )
)
save(melica, file = "data/melica.rda", compress = "xz")

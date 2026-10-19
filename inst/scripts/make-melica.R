## Builds data/melica.rda from the nf-core/rnaseq (STAR-Salmon) output of
## the Melica ciliata long-day/short-day diel experiment. Run from the
## package root with the raw files in Melica/ (not distributed).
library(SummarizedExperiment)
d <- "Melica"
cnt <- read.delim(file.path(d, "counts/star_salmon/salmon.merged.gene_counts.tsv"),
  row.names = 1, check.names = FALSE
)[, -1]
colnames(cnt) <- sub("^MCIL_(M[0-9]+)_.*", "\\1", colnames(cnt))
rownames(cnt) <- sub("[.]v[0-9.]+$", "", rownames(cnt))

m <- read.delim(file.path(d, "counts/sample_metadata_full.tsv"))
m <- m[!is.na(m$ZT) & !m$sample_id %in% c("M06", "M24"), ] # QC outliers
cd <- DataFrame(
  photoperiod = factor(m$condition, c("LD", "SD")),
  ZT = m$ZT, # sampling labels are zeitgeber time: lights on at ZT0
  chamber = factor(m$chamber), block = factor(m$block),
  samplingDate = as.Date(m$sampling_date), RIN = m$RIN,
  row.names = m$sample_id
)
cd <- cd[order(cd$photoperiod, cd$ZT, rownames(cd)), ]
y <- round(as.matrix(cnt[, rownames(cd)]))
storage.mode(y) <- "integer"
keep <- edgeR::filterByExpr(y, group = interaction(cd$photoperiod, cd$ZT))

a <- read.delim(file.path(d, "annotation/melica_gene_symbols.tsv"))
a <- a[match(rownames(y)[keep], a$melica_gene), ]
rd <- DataFrame(
  symbol = a$label, riceSymbol = a$rice_symbol,
  arabidopsis = a$best_arabi_gene, description = a$defline_short
)
rd[] <- lapply(rd, function(x) replace(x, x %in% c("", "\"\""), NA))

melica <- SummarizedExperiment(list(counts = y[keep, ]),
  rowData = rd, colData = cd,
  metadata = list(
    lightsOff = c(LD = 16, SD = 8), temperature = 17,
    source = "nf-core/rnaseq STAR-Salmon gene counts, rounded"
  )
)
save(melica, file = "data/melica.rda", compress = "xz")

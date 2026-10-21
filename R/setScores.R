#' Gene-set scores for set-level curve comparisons
#'
#' Turns predefined gene sets into one feature per set: per sample, the
#' mean over the set's members of their standardised log expression
#' (log2 CPM, each gene centred and scaled across samples). Pass the result
#' to [compareCurves()] with `engine = "limma"`, which then tests whether a
#' set's average curve differs between the groups. Correlation among the
#' members does not matter, since each set is one variable; with
#' `individual =` the comparison has the individuals, not the samples, as
#' units. This makes many weak but concordant genes visible that gene-level
#' tests miss with few individuals. Members that go in opposite directions
#' cancel, and the sets must be chosen independently of the comparison
#' (e.g. gene ontology terms, not genes selected from the same data).
#'
#' @param se A `SummarizedExperiment` of counts.
#' @param sets A named list of character vectors of row names.
#' @param assay Assay name or index.
#' @param group Optional `colData` column of the groups to compare: genes
#'     are kept by `edgeR::filterByExpr()` over them (as `compareCurves`
#'     filters), so that low counts do not add noise to the scores.
#' @param minSize,maxSize Sets with fewer or more expressed members are
#'     dropped.
#'
#' @return A `SummarizedExperiment` with one row per set (assay `score`)
#'     and the `colData` of `se`; `rowData` holds the number of members
#'     used (`size`).
#'
#' @examples
#' set.seed(1)
#' se <- simulateCurves(300)
#' sets <- split(rownames(se), rep(seq_len(30), length.out = nrow(se)))
#' names(sets) <- paste0("set", names(sets))
#' res <- compareCurves(setScores(se, sets, group = "group", minSize = 5),
#'   engine = "limma",
#'   method = "test"
#' )
#' table(res$category)
#'
#' @export
setScores <- function(se, sets, assay = 1L, group = NULL, minSize = 10L,
                      maxSize = 500L) {
  y <- SummarizedExperiment::assay(se, assay)
  y <- y[edgeR::filterByExpr(y, group = if (!is.null(group)) se[[group]]), , drop = FALSE]
  L <- edgeR::cpm(edgeR::normLibSizes(edgeR::DGEList(y)), log = TRUE, prior.count = 2)
  Z <- (L - rowMeans(L)) / pmax(apply(L, 1, stats::sd), 1e-8)
  sets <- lapply(sets, intersect, rownames(Z))
  sets <- sets[lengths(sets) >= minSize & lengths(sets) <= maxSize]
  if (!length(sets)) stop("no set has between minSize and maxSize expressed members")
  S <- t(vapply(sets, function(g) colMeans(Z[g, , drop = FALSE]), numeric(ncol(Z))))
  SummarizedExperiment::SummarizedExperiment(list(score = S),
    rowData = S4Vectors::DataFrame(size = lengths(sets)),
    colData = SummarizedExperiment::colData(se)
  )
}

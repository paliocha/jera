#' Cluster fitted curves by shape, accounting for their uncertainty
#'
#' Groups the fitted time courses of features into clusters of similar
#' curves by extreme deconvolution (Bovy, Hogg and Roweis 2011): a mixture
#' of Gaussians for the true curves, observed with the known error
#' covariance of each feature. A noisy feature is therefore assigned
#' softly, not forced into the nearest centre, and the clusters are not
#' inflated by the average estimation noise, as with [stats::kmeans()] on
#' curve coordinates or on [functionalPCA()] scores. Mfuzz (Kumar and
#' Futschik 2007) and vsclust (Schwämmle and Jensen 2018; fuzzy c-means,
#' in vsclust with a fuzzifier for every feature from its standard
#' deviation) and coseq (Rau and Maugis-Rabusseau 2018; mixtures or
#' K-means on counts, with or without a transformation) cluster the
#' profiles as they were measured, where `clusterCurves()` clusters the
#' fitted curves with their covariances.
#'
#' Each curve \eqn{f_j = \phi^\top c_j} is expressed in L2-orthonormal
#' coordinates \eqn{z_j} (as in [compareCurves()] with `method = "mash"`),
#' so that Euclidean distance is the L2 distance of the centred curves,
#' with error covariance \eqn{V_j} from the fit, inflated to the F-test
#' where `metadata(res)$df` is available. The model is \eqn{z_j \sim
#' \sum_k \pi_k N(\mu_k, T_k + V_j)}, fitted by EM from a k-means start
#' (the best of `nstart` k-means runs). The covariance \eqn{T_k} has
#' an inverse-Wishart prior centred at the typical error variance (a
#' penalised fit, which Yang et al. 2024 found more accurate), and a
#' cluster with fewer than \eqn{r + 2} effective members (\eqn{r} the
#' dimension of the coordinates) is dropped. Cluster covariances are full,
#' so the amplitude of a curve varies within a cluster: a cluster is a
#' family of shapes, not a single curve. With `flat = TRUE` an extra
#' component, a flat curve with no spread (cluster `0`), absorbs
#' non-varying features.
#'
#' The mean curve of a cluster (`meanCurve`, `centers` and `coef`) is the
#' weighted mean \eqn{F^{-1} \sum_j W_j z_j} of the curves, with \eqn{W_j =
#' r_{jk} (T_k + V_j)^{-1}} and \eqn{F = \sum_j W_j}. The assignments
#' \eqn{r_{jk}} and the covariance \eqn{T_k} are those of the fitted
#' mixture; \eqn{V_j} is the covariance as the fit of the curves gives it,
#' without the inflation to the F-test. The factor of the inflation grows
#' with the size of the estimated curve, so as weights the inflated
#' covariances favour the small curves of a cluster: with them the mean
#' curve of a cluster was about 2% too small in simulations with three
#' individuals per group and about 1% with six. The inflation stays in the
#' mixture itself, where it keeps curves of noise in the flat component,
#' and in the second condition of the gate of `shape = TRUE` (`gate`); the
#' first condition is the F-test itself, on the covariance as the fit
#' gives it.
#'
#' The number of clusters is chosen from `K` by the integrated completed
#' likelihood (Biernacki et al. 2000), which adds the entropy of the
#' assignments to the BIC and so prefers well separated clusters; the BIC
#' is reported too. The choice is made on a random subsample of 5000
#' features (use [set.seed()] for reproducibility), followed by one refit
#' on all features. Clusters are numbered by the time of the peak of their
#' mean curve. A periodic basis of one period has no first time, so there
#' the clusters are numbered around the cycle, from the one that follows
#' the largest gap between the peaks of consecutive clusters: the numbers
#' then stay as they are when the origin of the time axis is moved, as
#' long as one gap is the largest and every mean curve has one highest
#' point. Of gaps that are equally large, the
#' one with the earliest peak after it is taken, and that depends on the
#' origin (two clusters with peaks half a period apart), as does the
#' peak of a mean curve with two maxima of the same height; the peaks are
#' read on a grid of 96 times, so gaps within a step of the grid of each
#' other can change places too. The numbers belong to one result. They
#' are not comparable
#' between two results (other features, groups, `K` or seeds):
#' [matchClusters()] pairs the clusters of two results. Results do not
#' depend on the number of threads.
#'
#' On real data without a true difference (null splits of five public data
#' sets, three engines; issue #96) `flat = TRUE` on all features gave a
#' cluster to less than 1% of the features in 13 of 15 pairs of data set
#' and engine and chose one cluster in 44 of 48 fits. Where whole libraries
#' were shifted against each other (expression values normalised by the
#' column sums only, for limma), up to all features were given one cluster
#' of small curves; the band of its mean curve held 0. With `shape = TRUE`
#' no curve passed the gate in 41 of 45 such fits (15 splits, three
#' engines), which then have no clusters; in the other four 0.25 to 0.6%
#' of the features were given a cluster (edgeR and limma). With the
#' second condition of the gate alone, as until December 2026, 29 of the
#' 45 fits had a cluster, of up to 5% of the features.
#'
#' `misfit` is the squared Mahalanobis distance of each curve from its
#' most probable cluster,
#' \eqn{(z_j - \mu_k)^\top (T_k + V_j)^{-1} (z_j - \mu_k)}
#' (for the flat component \eqn{z_j^\top V_j^{-1} z_j}; \eqn{\mu_k} is the
#' centre of the mixture, with the inflated \eqn{V_j}, from which `centers`
#' differs slightly, and with `shape = TRUE` by its scaling to unit
#' norm), and `pMisfit`
#' its upper tail on a chi-square with \eqn{r} degrees of freedom, its
#' distribution if the curve came from that cluster and the covariances
#' were known (\eqn{V_j} is inflated to the F-test: for the flat
#' component the chi-square then has the p-value of the F-test, about a
#' centre it is an approximation; with `shape = TRUE` also because the
#' directions lie on a sphere). Small
#' values mark curves that no cluster explains, such as a response shape
#' shared by too few features to form a cluster of their own. When the
#' clusters fit, at most about a fraction \eqn{\alpha} of curves fall
#' below \eqn{\alpha}: in simulations with three clusters 1-2.4% fell
#' below 0.05, as each curve is measured from the cluster it fits best.
#'
#' The bands of the mean curves are pointwise. The features of a cluster
#' share the samples, and with `individual` the individuals, so their
#' errors are not independent. With `band = "samples"` (the default) the
#' band therefore comes from the residuals of the fit. Each unit \eqn{i}
#' (an individual where the fit has `individual`, otherwise a sample) adds
#' \eqn{d_i = F^{-1} \sum_j W_j M^\top (X^\top X)^{-1} X_i^\top A_i
#' e_{ji}} to the mean curve of cluster \eqn{k}, with \eqn{W_j = r_{jk}
#' (T_k + V_j)^{-1}} (\eqn{V_j} without the inflation, as for the mean
#' curve) and \eqn{F = \sum_j W_j} the information given the
#' assignments \eqn{r_{jk}}, \eqn{X} the design, \eqn{e_{ji}} the
#' least-squares residuals of `metadata(res)$logNorm` of feature \eqn{j}
#' in the samples of the unit, \eqn{M} the map from the coefficients to
#' the coordinates of the curve, and \eqn{A_i = (I - H_{ii})^{-1/2}} the
#' adjustment of Bell and McCaffrey (2002) for the part of the unit that
#' the fit has absorbed. The covariance of the mean curve is \eqn{F^{-1}
#' [\sum_j W_j T_k (T_k + V_j)^{-1}] F^{-1}}, the part of the spread of the
#' true curves, plus \eqn{\sum_i d_i d_i^\top}. The band has t quantiles
#' on the degrees of freedom of Bell and McCaffrey for the curve at each
#' time, with the first part taken as known (`metadata()$bandDf`). With
#' `shape = TRUE` the residuals of a feature are divided by the norm of its
#' curve, as the curve and its covariance are, and the band is scaled with
#' the mean curve to unit norm. The same
#' form serves individuals that are sampled over the whole course and
#' designs with one sample per individual (destructive sampling), where
#' every sample is a unit.
#'
#' This band says where the mean curve would be for new individuals of the
#' same source under the same conditions. Study organisms are usually
#' standardised to keep unwanted variation small (the seeds of one
#' accession, the animals of one strain), and the band speaks of further
#' individuals of that source: it is not a statement about the species at
#' large. `band = "features"` is the band from \eqn{F^{-1}} alone, with
#' normal quantiles. It takes the errors as independent between features
#' and so is conditional on the samples: it says how well the curve is
#' known for the samples at hand, and is much narrower where the features
#' of a cluster share what a sample or an individual adds. A cluster whose
#' band holds 0 at all times has a mean curve that is not told apart from
#' no difference, whatever the number of its members (for the curve of a
#' group: from a flat curve).
#'
#' The curves of a fit are relative to the reference of the normalisation
#' between the libraries, the bulk of the features. The mean curve of a
#' cluster inherits that reference, and no band covers it. In simulations
#' made so that the reference stays in place (a cluster of 500 features
#' whose members were given, with `K = 1` and `flat = FALSE`; as many
#' features with the opposite difference, and 1,000 without a difference
#' between the groups; three engines, three and six individuals per
#' group) the default band held the mean difference curve of the
#' population of such features at 0.92 to 0.96 of the times (0.92 to 0.94
#' with three individuals) and the mean curve of a group at 0.94 to 0.99.
#' It holds less where the differences of the other features do not
#' balance.
#'
#' The variation between units is not pooled over the groups, as a
#' treatment can change how much individuals differ: the curve of a group
#' rests on the units of that group and a difference curve on those of
#' both, except for what columns of the design that the groups share (a
#' batch, the hidden factors of `ruv`) carry from one group to the other.
#' In a balanced design
#' without such columns and with three individuals per group that are
#' sampled at every time, the variation between the units has 4 degrees of
#' freedom for a difference curve and 2 for the curve of a group (t
#' quantiles of 2.8 and 4.3 at `level = 0.95`). The band has these where
#' the units dominate its variance, and more where the spread of the true
#' curves does: expect wide bands from few units. The band is pointwise:
#' it does not hold the whole curve with the stated level, and the time of
#' a peak is not read from it. Three approximations are made: the
#' residuals are those of least squares on `logNorm`, not of the count
#' model; the weights \eqn{W_j} are taken as fixed, so the band ignores
#' the uncertainty of the assignments; and the degrees of freedom are
#' those for units that vary equally and add the same to every feature of
#' the cluster (the working model of Bell and McCaffrey, with errors
#' shared by the features), so where the individuals of one group differ
#' much more than those of the other, a difference curve has fewer than
#' are used, down to those of that group alone. A cluster for which this
#' band cannot be computed gets the band of `"features"`, with a message,
#' and `metadata()$band` names the band of every cluster. This is the
#' case for a fit without `logNorm` and its design in `metadata()`, with
#' missing values in `logNorm` of its features, without residual
#' degrees of freedom, and where a unit determines a part of the curve
#' alone, as the one individual of a group does: the variation between
#' units cannot be estimated then.
#'
#' Shape is not separated from size and curves are not aligned in time; see
#' [compareCurves()] for phase shifts. The mixture takes the errors as
#' independent between features. Like mash, the method uses the curves'
#' estimates and covariances only, not their posterior (shrunk) versions.
#'
#' @param res Output of [compareCurves()].
#' @param K Numbers of clusters to try (excluding the flat component), or
#'     a single number.
#' @param curves Which curve per feature: `"difference"` (group B minus
#'     group A), `"A"` or `"B"`.
#' @param features Row names, or a logical or integer index, of rows of
#'     `res` to cluster;
#'     defaults to DiffR features. With the default (the DiffR calls) and
#'     `K = 2:8`, false calls are given clusters as well: in the null
#'     splits 84 to 100% of them. A cluster is not evidence that its
#'     members differ, and neither is a band of its mean curve that is
#'     away from 0: of the 32 clusters of false calls in these null
#'     splits, the band held 0 at all times in only 10. Features that
#'     were chosen for the size of their curves and grouped by their
#'     shape can have a mean curve away from 0 though none of them
#'     differs. The band speaks in one direction only: where it holds 0
#'     at all times, the mean curve is not told apart from no difference.
#' @param flat Add the flat component (not with `shape = TRUE`).
#' @param shape Cluster the shape of the curves, not their size: each
#'     curve is divided by its L2 norm and its covariance by the squared
#'     norm (the noise relative to the size, radial part included: the
#'     projected form is singular and over-splits the curved set of
#'     directions). A curve that is not told apart from no curve, or
#'     that is small beside its noise, has no usable direction: only the
#'     curves that pass the gate (`gate`) are clustered,
#'     and the others go to cluster `0`, which has no flat component
#'     here. The mean curves are then unit-norm directions. When fewer
#'     curves pass than a clustering needs (twice the number of
#'     coordinates of a curve plus 4), the result has no clusters: these
#'     curves are in cluster `0`, the mean curves and bands in
#'     `metadata()` have no columns and `centers`, `coef` and `criteria`
#'     no rows, with a message of class `jeraNoClusters`. (Fewer usable
#'     curves offered than that is an error, as without `shape`.)
#' @param gate The level of the gate of `shape = TRUE`, between 0 and 1.
#'     A curve is clustered when two things hold. There is a curve: the F
#'     test of the curve against no curve (the Wald test on the
#'     covariance and the degrees of freedom of the fit,
#'     `metadata(res)$df`) has a p-value below `gate` and a Storey
#'     q-value below `gate` among the usable curves offered. And the
#'     curve has a direction: its squared norm is at least 4 times the
#'     trace of its covariance, inflated to the F-test as in the mixture
#'     (Details). For a covariance that is the same in all directions
#'     the second condition is itself a bound on the p-value (0.003 with
#'     4 coordinates of a curve, 0.018 with 2); for others it asks more
#'     of a curve in a direction of little noise and less of one in a
#'     direction of much noise, which alone can pass it with a p-value
#'     of up to 0.4 (4 coordinates). The q-value makes the gate follow
#'     the share of the curves offered that are there: where none is, as
#'     with all features of data without a difference, few curves or
#'     none pass, and most such fits have no clusters (Details). The
#'     p-value matters where nearly all are there (the default, features
#'     called for a difference): a Storey q-value can then be far below
#'     its p-value. The second condition keeps
#'     out curves that are there but whose direction is mostly noise,
#'     which blur the clusters: with the test alone the clusters were
#'     not kept in 2 of 12 clusterings of real fits and in 1 of 12 of
#'     simulated data. The gate is a rule of selection, not an error
#'     rate of the clusters: the features offered by default were chosen
#'     on the same data. `gate = 1` switches the gate off, and every
#'     curve that is not zero is clustered. A curve without degrees of
#'     freedom has no test and gets `NA`. Until December 2026
#'     `gate` was the multiple of the trace (default 4) and there was no
#'     test (#217). A value above 1 stops with a message.
#' @param criterion `"ICL"` or `"BIC"`, the criterion that picks `K`.
#' @param nstart Number of k-means starts for the initial clusters.
#' @param minProb Smallest posterior probability for a feature to be
#'     given a cluster; below it `cluster` is `NA`. With `flat = FALSE`
#'     every feature belongs to a cluster; with one cluster `maxProb` is 1
#'     for all and `minProb` leaves out nothing. Membership then says
#'     nothing about noise. (Belongs by the model, which has no component
#'     for noise then: the probabilities of a feature over the clusters sum
#'     to 1. With several clusters a feature whose largest probability is
#'     below `minProb` still gets `NA`, as does one without a usable curve.)
#' @param level Level of the pointwise bands of the mean curves.
#' @param band Which band the mean curves get: `"samples"` (the default),
#'     from the residuals of the fit, with the individuals of the fit, or
#'     otherwise its samples, as the units and t quantiles; or `"features"`,
#'     from the information of the mixture fit alone, with normal
#'     quantiles, which is conditional on the samples (see Details).
#' @param BPPARAM A [BiocParallel::BiocParallelParam]; its number of
#'     workers is the number of OpenMP threads, as in [compareCurves()].
#'
#' @return A `DataFrame` with a row per feature in `features`: `cluster`
#'     (factor; `0` is the flat component; `NA` below `minProb` and for
#'     features without a usable curve), `maxProb`, `prob` (matrix of
#'     the posterior probability of every cluster), `misfit` and
#'     `pMisfit` (see Details). `maxProb` is the certainty of the
#'     assignment against the other components (the other clusters and,
#'     with `flat = TRUE`, the flat component). `pMisfit` is the closeness
#'     of the curve to its cluster. A curve can be assigned with certainty
#'     to a cluster that it does not fit. `metadata()` holds
#'     `centers` (clusters x coordinates) and `coef` (mean curves as basis
#'     coefficients), `cov` (the covariance \eqn{T_k} of the true curves),
#'     `pi`, `grid`, `meanCurve`, `lower` and `upper` (grid x clusters),
#'     `band` (the band of every cluster, `"samples"` or `"features"`;
#'     `NA` for a cluster without a band, whose information matrix is
#'     singular) and `bandDf` (grid x clusters, the degrees of freedom of
#'     the t quantiles; `NA` where the band is not that of `"samples"`),
#'     `spread` (pointwise standard deviation of the true curves in the
#'     cluster), `criteria` (log-likelihood, BIC and ICL per `K`, on the
#'     subsample), `members` (IDs with probability of at least
#'     `minProb` per cluster) and `universe` (all clustered IDs). For GO
#'     enrichment use `members` against `universe`, not the genome.
#'     `rowNumbers` is `TRUE` when `res` is of an input without row names,
#'     and absent otherwise.
#'
#' @references Bovy J, Hogg DW, Roweis ST (2011). Extreme deconvolution:
#'     inferring complete distribution functions from noisy, heterogeneous
#'     and incomplete observations. Ann Appl Stat 5:1657-1677.
#'
#'     Chiou JM, Li PL (2007). Functional clustering and identifying
#'     substructures of longitudinal data. J R Stat Soc B 69:679-699.
#'
#'     James GM, Sugar CA (2003). Clustering for sparsely sampled
#'     functional data. J Am Stat Assoc 98:397-408.
#'
#'     Yang Y, Carbonetto P, Gerard D, Stephens M (2024). Improved methods
#'     for empirical Bayes multivariate multiple testing and effect size
#'     estimation. arXiv:2406.08784. doi:10.48550/arXiv.2406.08784
#'
#'     Biernacki C, Celeux G, Govaert G (2000). Assessing a mixture model
#'     for clustering with the integrated completed likelihood. IEEE Trans
#'     Pattern Anal Mach Intell 22:719-725.
#'
#'     Bell RM, McCaffrey DF (2002). Bias reduction in standard errors for
#'     linear regression with multi-stage samples. Surv Methodol
#'     28:169-181.
#'
#'     Kumar L, Futschik ME (2007). Mfuzz: a software package for soft
#'     clustering of microarray data. Bioinformation 2:5-7.
#'     doi:10.6026/97320630002005
#'
#'     Schwämmle V, Jensen ON (2018). VSClust: feature-based
#'     variance-sensitive clustering of omics data. Bioinformatics
#'     34:2965-2972. doi:10.1093/bioinformatics/bty224
#'
#'     Rau A, Maugis-Rabusseau C (2018). Transformation and model choice
#'     for RNA-seq co-expression analysis. Brief Bioinform 19:425-436.
#'     doi:10.1093/bib/bbw128
#'
#' @examples
#' set.seed(1)
#' res <- compareCurves(simulateCurves(300))
#' cl <- clusterCurves(res, K = 2:3, nstart = 1)
#' table(cl$cluster, useNA = "ifany")
#' md <- S4Vectors::metadata(cl)
#' matplot(md$grid, md$meanCurve, type = "l", xlab = "time")
#'
#' @export
clusterCurves <- function(
    res,
    K = 2:8,
    curves = c("difference", "A", "B"),
    features = res$category %in% c("change", "gain", "loss"),
    flat = TRUE,
    shape = FALSE,
    gate = 0.05,
    criterion = c("ICL", "BIC"),
    nstart = 3L,
    minProb = 0.8,
    level = 0.95,
    band = c("samples", "features"),
    BPPARAM = BiocParallel::SerialParam()
) {
    .wholeResult(res)
    curves <- match.arg(curves)
    criterion <- match.arg(criterion)
    band <- match.arg(band)
    if (shape) {
        .clGateLevel(gate)
    }
    nthreads <- BiocParallel::bpnworkers(BPPARAM)
    md <- S4Vectors::metadata(res)
    b <- md$basis
    features <- .featureRows(features, res)
    ids <- rownames(res)[features]
    gr <- .centredGram(b)
    ev <- eigen(gr$G, symmetric = TRUE)
    E <- ev$vectors[, ev$values > 1e-10 * max(ev$values), drop = FALSE]
    Kb <- nrow(gr$G)
    iA <- 2 + seq_len(Kb)
    iB <- iA + Kb
    GE <- gr$Gh %*% E
    cc <- switch(
        curves,
        difference = .curveCoords(md, rbind(-GE, GE), c(iA, iB), features),
        A = .curveCoords(md, GE, iA, features),
        B = .curveCoords(md, GE, iB, features)
    )
    Z <- cc$Z
    V <- .tInflate(Z, cc$V, md$df[features], nthreads)
    R <- ncol(Z)
    ## usable features: finite curve and a positive definite covariance
    ok <- rowSums(is.finite(Z)) == R &
        colSums(is.finite(matrix(V, R * R))) == R * R
    ok[ok] <- !is.na(.cholInverse(V[,, ok, drop = FALSE], nthreads)[1L, 1L, ])
    if (sum(ok) < 2 * (R + 2)) {
        stop("too few usable features")
    }
    ## shape: a curve is clustered by its direction when two things hold
    ## (#217). There is a curve: the F test of the curve, on the covariance
    ## and the degrees of freedom of the fit, has its p-value and its
    ## q-value among the usable curves offered below `gate` (the p-value
    ## as in the practice of selecting by adjusted p-values, which are
    ## never below the p-value; a Storey q-value can be, where most curves
    ## offered are there). And its noise leaves the direction standing:
    ## the squared norm is at least .clDirection times the trace of the
    ## covariance, as inflated for the mixture. The rest goes to cluster 0.
    ## gate = 1 switches both conditions off; a curve that is zero has no
    ## direction then either (0 / 0 in .unitShape()), and zero is a
    ## squared norm within rounding of it, relative to the trace. A curve
    ## without a test (no degrees of freedom) is not judged at any `gate`
    ## and gets NA, as a curve that is not usable. The degrees of freedom
    ## are those of the fit (`df`), as in the mixture; with random curves
    ## of individuals the test of a single contrast in compareCurves() has
    ## its own degrees of freedom, which the gate does not use
    gated <- rep(FALSE, length(ok))
    if (shape) {
        flat <- FALSE
        W <- .rowQuad(
            Z[ok, , drop = FALSE],
            .cholInverse(cc$V[,, ok, drop = FALSE], nthreads)
        )
        p <- stats::pf(W / R, R, md$df[features][ok], lower.tail = FALSE)
        tr <- colSums(
            matrix(V[,, ok, drop = FALSE], R * R)[
                1L + (seq_len(R) - 1L) * (R + 1L),
                ,
                drop = FALSE
            ]
        )
        n2 <- rowSums(Z[ok, , drop = FALSE]^2)
        pass <- if (gate < 1) {
            p < gate & .qvalue(p) < gate & n2 >= .clDirection * tr
        } else {
            n2 > .Machine$double.eps * tr
        }
        pass[is.na(p)] <- NA
        gated[ok] <- !is.na(pass) & !pass
        ok[ok] <- pass %in% TRUE
        if (sum(ok) < 2 * (R + 2)) {
            return(.clNoClusters(
                ids,
                ok,
                gated,
                gate,
                2 * (R + 2),
                .evalBasis(b, .grid(b, 96L)),
                .grid(b, 96L),
                R,
                curves,
                minProb,
                isTRUE(md$rowNumbers)
            ))
        }
    }
    Zo <- Z[ok, , drop = FALSE]
    Vo <- V[,, ok, drop = FALSE]
    ## the covariances as the fit gives them, without the inflation, for
    ## the mean of a cluster and its band (.clMeans)
    Vm <- cc$V[,, ok, drop = FALSE]
    norm <- NULL
    if (shape) {
        norm <- sqrt(rowSums(Zo^2))
        u <- .unitShape(Zo, Vo)
        Vm <- .unitShape(Zo, Vm)$V
        Zo <- u$Z
        Vo <- u$V
    }
    J <- nrow(Zo)
    ## typical error variance: median over features of the mean variance
    tau2 <- stats::median(colMeans(
        matrix(Vo, R * R)[1L + (seq_len(R) - 1L) * (R + 1L), , drop = FALSE]
    ))
    K <- sort(unique(as.integer(K[K >= 1 & K * (R + 2) <= J])))
    if (!length(K)) {
        stop(
            "'K' is too large for the number of features",
            if (shape) {
                sprintf(
                    paste0(
                        " (shape = TRUE: %d curves pass the gate, and a ",
                        "cluster needs %d)"
                    ),
                    J,
                    R + 2L
                )
            }
        )
    }

    ch <- .clChooseK(Zo, Vo, K, flat, tau2, criterion, nstart, nthreads)
    fit <- ch$fit
    crit <- ch$crit
    ## the mean of every cluster and its information, from the covariances
    ## without the inflation
    cm <- .clMeans(Zo, Vm, fit, nthreads)

    ## clusters in order of the peak time of their mean curve, around the
    ## cycle of a periodic basis of one period (.peakOrder)
    k <- ncol(fit$mu)
    tg <- .grid(b, 96L)
    Bg <- .evalBasis(b, tg)
    H <- sweep(Bg, 2, gr$m) %*% gr$Ghi %*% E
    meanCurve <- H %*% cm$mu
    o <- .peakOrder(tg[max.col(t(meanCurve), ties.method = "first")], b)
    lab <- c(if (flat || shape) "0", seq_len(k))
    prob <- matrix(
        NA_real_,
        length(features),
        length(lab),
        dimnames = list(ids, lab)
    )
    prob[ok, ] <- if (shape) {
        cbind(0, fit$resp[, o, drop = FALSE])
    } else {
        fit$resp[, c(if (flat) k + 1L, o), drop = FALSE]
    }
    prob[gated, ] <- rep(c(1, rep(0, k)), each = sum(gated))
    pm <- replace(prob, is.na(prob), -1)
    w <- max.col(pm, ties.method = "first")
    maxProb <- ifelse(ok | gated, pm[cbind(seq_along(w), w)], NA_real_)
    cl <- factor(lab[w], levels = lab)
    ## NA below minProb, and for a feature without a usable curve (maxProb
    ## NA: a comparison that is NA selects nothing, and such a feature kept
    ## the first label and was a member of that cluster)
    cl[!((maxProb >= minProb) %in% TRUE)] <- NA
    out <- S4Vectors::DataFrame(
        cluster = cl,
        maxProb = maxProb,
        row.names = ids
    )
    out$prob <- prob
    ## misfit: D^2 of each curve from its most probable cluster (the centre
    ## of the mixture, fit$mu), with that cluster's covariance plus the
    ## curve's own (the flat component: V_j alone); chi-square on R under
    ## the model, as V_j is inflated to the F-test
    colmap <- if (shape) c(NA_integer_, o) else c(if (flat) k + 1L, o)
    d2 <- .xdMisfit(Zo, Vo, fit, colmap[w[ok]], nthreads)
    out$misfit <- NA_real_
    out$misfit[ok] <- d2
    out$pMisfit <- stats::pchisq(out$misfit, R, lower.tail = FALSE)

    z <- stats::qnorm((1 + level) / 2)
    ## solve() stops on a singular information matrix (a cluster that the
    ## features do not determine): no standard error for that cluster
    Finv <- lapply(o, \(i) tryCatch(solve(cm$Fc[,, i]), error = \(e) NULL))
    se <- vapply(
        seq_len(k),
        \(i) {
            if (is.null(Finv[[i]])) {
                return(rep(NA_real_, length(tg)))
            }
            sqrt(pmax(rowSums((H %*% Finv[[i]]) * H), 0))
        },
        numeric(length(tg))
    )
    ## half-widths of the bands: those of band = "features", and for
    ## band = "samples" those from the residuals of the fit where they exist
    hw <- z * se
    bandK <- rep("features", k)
    bandDf <- matrix(NA_real_, length(tg), k)
    if (band == "samples") {
        M <- matrix(0, ncol(md$coef), ncol(GE))
        if (curves != "B") {
            M[iA, ] <- if (curves == "A") GE else -GE
        }
        if (curves != "A") {
            M[iB, ] <- GE
        }
        bs <- .clBands(
            md,
            features[ok],
            Vm,
            fit,
            o,
            Finv,
            H,
            M,
            norm,
            level,
            nthreads
        )
        got <- is.na(bs$why)
        hw[, got] <- bs$hw[, got]
        bandK[got] <- "samples"
        bandDf[, got] <- bs$df[, got]
    }
    bandK[vapply(Finv, is.null, NA)] <- NA
    Tk <- fit$Tc[,, o, drop = FALSE]
    mu <- cm$mu[, o, drop = FALSE]
    ## shape: the mean of unit directions is shorter than 1; report the
    ## direction, a unit-norm curve
    sc <- if (shape) 1 / sqrt(colSums(mu^2)) else rep(1, k)
    lab1 <- as.character(seq_len(k))
    nm <- function(m) `colnames<-`(m, lab1)
    S4Vectors::metadata(out) <- list(
        centers = `rownames<-`(t(mu) * sc, lab1),
        coef = `dimnames<-`(
            t(gr$Ghi %*% E %*% mu) * sc,
            list(lab1, colnames(Bg))
        ),
        cov = `dimnames<-`(Tk, list(NULL, NULL, lab1)),
        pi = `names<-`(
            if (shape) {
                g <- sum(gated) / sum(ok | gated)
                c(g, (1 - g) * fit$pi[o])
            } else {
                fit$pi[c(if (flat) k + 1L, o)]
            },
            lab
        ),
        grid = tg,
        meanCurve = nm(H %*% mu * rep(sc, each = length(tg))),
        lower = nm((H %*% mu - hw) * rep(sc, each = length(tg))),
        upper = nm((H %*% mu + hw) * rep(sc, each = length(tg))),
        band = `names<-`(bandK, lab1),
        bandDf = nm(bandDf),
        spread = nm(vapply(
            seq_len(k),
            \(i) {
                sc[i] * sqrt(pmax(rowSums((H %*% Tk[,, i]) * H), 0))
            },
            numeric(length(tg))
        )),
        criteria = crit,
        curves = curves,
        shape = shape,
        minProb = minProb,
        members = split(ids, cl),
        universe = ids[ok | gated]
    )
    ## row numbers in place of names (compareCurves()) are not names of
    ## features: matchClusters() needs to know
    if (isTRUE(md$rowNumbers)) {
        S4Vectors::metadata(out)$rowNumbers <- TRUE
    }
    out
}

## The gate of shape mode has two parts (#217). The test, at the level
## `gate`, says that there is a curve, and gives the gate its rate on data
## without curves. .clDirection says that the curve has a direction: the
## squared norm of a curve of noise has the trace of its covariance as its
## mean, and a curve is clustered by shape when it is at least this
## multiple of it (a norm of twice its noise). It was the whole gate
## until #217, as the default of `gate`; on real fits it keeps the curves
## whose direction is itself noise out of the clusters, which the test
## alone does not: with them the clusters were not kept in 2 of 12
## clusterings of real fits and 1 of 12 of simulated data at the level
## 0.05, and in others at stricter levels (issue #217). The trace is that
## of the covariance as inflated to the F-test: for V = s2 I the ratio is
## qchisq(p, R, lower.tail = FALSE) / R whatever the degrees of freedom,
## so the condition is p <= pchisq(4 R, R, lower.tail = FALSE) there
## (0.003 for R = 4). It differs from a test where V is not spherical: a
## curve in the direction of most noise passes with a p-value of up to
## pchisq(4, R, lower.tail = FALSE) (0.4 for R = 4), which is how curves
## of noise came through the old gate, and a curve in a direction of
## little noise needs far more than the test asks.
.clDirection <- 4

## The level of the gate of shape mode: one number in (0, 1]. A value
## above 1 is the gate as it was until #217, a multiple of the trace of
## the covariance: it stops and says what the argument means now.
.clGateLevel <- function(gate) {
    if (!is.numeric(gate) || length(gate) != 1L || is.na(gate) || gate <= 0) {
        stop("'gate' must be one number above 0 and at most 1", call. = FALSE)
    }
    if (gate > 1) {
        stop(
            sprintf(
                paste(
                    "gate = %s: 'gate' is a level now, at most 1. With",
                    "shape = TRUE a curve is clustered when the p-value of",
                    "its F test and its q-value among the features offered",
                    "are below 'gate' (default 0.05; 1 lets every curve",
                    "pass) and its squared norm is at least %d times the",
                    "trace of its covariance. 'gate' was that multiple",
                    "(default 4), which is fixed now"
                ),
                format(gate),
                .clDirection
            ),
            call. = FALSE
        )
    }
    invisible(gate)
}

## The result of shape mode when fewer curves pass the gate than one
## cluster needs: the table and the metadata of clusterCurves() without a
## cluster. Every curve that was judged is in cluster 0 (ok: the few that
## passed, gated: the others), and the metadata have no columns. With a
## message that gives the numbers.
.clNoClusters <- function(
    ids,
    ok,
    gated,
    gate,
    need,
    Bg,
    tg,
    R,
    curves,
    minProb,
    rowNumbers
) {
    judged <- ok | gated
    out <- S4Vectors::DataFrame(
        cluster = factor(ifelse(judged, "0", NA), levels = "0"),
        maxProb = ifelse(judged, 1, NA_real_),
        row.names = ids
    )
    out$prob <- matrix(
        ifelse(judged, 1, NA_real_),
        length(ids),
        1L,
        dimnames = list(ids, "0")
    )
    out$misfit <- NA_real_
    out$pMisfit <- NA_real_
    none <- matrix(numeric(0), length(tg), 0L)
    S4Vectors::metadata(out) <- list(
        centers = matrix(numeric(0), 0L, R),
        coef = matrix(
            numeric(0),
            0L,
            ncol(Bg),
            dimnames = list(NULL, colnames(Bg))
        ),
        cov = array(numeric(0), c(R, R, 0L)),
        pi = c("0" = 1),
        grid = tg,
        meanCurve = none,
        lower = none,
        upper = none,
        band = stats::setNames(character(0), character(0)),
        bandDf = none,
        spread = none,
        criteria = data.frame(
            K = integer(0),
            Keff = integer(0),
            logLik = numeric(0),
            BIC = numeric(0),
            ICL = numeric(0)
        ),
        curves = curves,
        shape = TRUE,
        minProb = minProb,
        members = split(ids, out$cluster),
        universe = ids[judged]
    )
    if (rowNumbers) {
        S4Vectors::metadata(out)$rowNumbers <- TRUE
    }
    rule <- if (gate < 1) {
        sprintf(
            paste(
                "the p-value and the q-value of the F test of the curve",
                "below gate = %s, and a squared norm of at least %d times",
                "the trace of the covariance"
            ),
            format(gate),
            .clDirection
        )
    } else {
        "gate = 1: every curve that is not zero"
    }
    txt <- sprintf(
        paste(
            "shape = TRUE: %d of the %d usable curves offered pass the gate",
            "(%s) and a clustering needs %d: the result has no clusters,",
            "and these curves are in cluster 0"
        ),
        sum(ok),
        sum(judged),
        rule,
        need
    )
    message(structure(
        class = c("jeraNoClusters", "message", "condition"),
        list(message = paste0(txt, "\n"), call = NULL)
    ))
    out
}

## The mean of every cluster of the mixture `fit` and its information from
## the covariances V (R x R x features) of the curves Z (features x R): mu_k
## = F_k^-1 sum_j W_j z_j and F_k = sum_j W_j, W_j = r_jk (T_k + V_j)^-1,
## with the responsibilities r_jk and the covariances T_k of the fit.
## clusterCurves() gives the covariances as the fit of the curves has them.
## The mixture itself is fitted on covariances inflated to the F test
## (.tInflate), whose factor grows with the size of the estimated curve:
## as weights of the mean they favour the small curves of a cluster, and
## the mean curve comes out too small (#194). Features with r_jk < 1e-8 or
## without an inverse of T_k + V_j are left out, as in .xdStep(). A cluster
## with a singular information keeps the mean of the mixture (it has no
## band).
.clMeans <- function(Z, V, fit, nthreads) {
    R <- ncol(Z)
    mu <- fit$mu
    Fc <- fit$Fc
    for (i in seq_len(ncol(mu))) {
        r <- fit$resp[, i]
        use <- which(r >= 1e-8)
        if (!length(use)) {
            next
        }
        W <- .cholInverse(
            V[,, use, drop = FALSE] + as.vector(fit$Tc[,, i]),
            nthreads
        )
        ## T_k + V_j without an inverse: left out, as in .xdStep()
        inv <- !is.na(W[1L, 1L, ])
        use <- use[inv]
        W <- matrix(W[,, inv], R * R) * rep(r[use], each = R * R)
        Fi <- matrix(rowSums(W), R)
        ## sum_j W_j z_j: the row (b - 1) R + a of W holds W_j[a, b]
        zt <- t(Z[use, , drop = FALSE])
        zt <- zt[rep(seq_len(R), each = R), , drop = FALSE]
        S <- rowSums(matrix(rowSums(W * zt), R))
        Fc[,, i] <- Fi
        m <- tryCatch(solve(Fi, S), error = \(e) NULL)
        if (!is.null(m)) mu[, i] <- m
    }
    list(mu = mu, Fc = Fc)
}

## The order of the clusters by the peak times of their mean curves. A
## periodic basis of one period has no first time: the clusters are taken
## around the cycle, from the one after the largest gap between
## consecutive peaks, so that a moved origin of the time axis leaves the
## order as it is while one gap is the largest. Of gaps that are equally
## large the one whose next peak is earliest is taken: that depends on
## the origin. Any other basis: by the peak time.
.peakOrder <- function(peak, basis) {
    o <- order(peak)
    k <- length(o)
    if (k < 2L || !.periodic(basis)) {
        return(o)
    }
    gap <- diff(c(peak[o], peak[o[1L]] + basis$period))
    first <- min(which(gap >= max(gap) - 1e-8 * basis$period) %% k + 1L)
    o[(first + seq_len(k) - 2L) %% k + 1L]
}

## The band of the mean curves of clusterCurves(band = "samples"): what each
## unit (an individual of the fit, otherwise a sample) adds to the mean
## curve of a cluster through the residuals of the fit. With X the design,
## e_j the least-squares residuals of logNorm of feature j after X and M
## (p x R) the map from the coefficients to the coordinates of the
## clustered curve, unit i adds psi_ji = M' (X'X)^-1 X_i' A_i e_ji to the
## coordinates of feature j, with A_i = (I - H_ii)^-1/2 (Bell and McCaffrey
## 2002: the symmetric root, a generalised inverse where an eigenvalue is
## 0), and d_i = F^-1 sum_j W_j psi_ji to the mean curve of cluster k, with
## W_j = r_jk (T_k + V_j)^-1 and F = sum_j W_j. The covariance of the mean
## curve is CT + sum_i d_i d_i', where CT = F^-1 [sum_j W_j T_k (T_k +
## V_j)^-1] F^-1 is the part of the spread of the true curves.
##
## .clBands(): the half-width of the band and its degrees of freedom for
## every cluster (grid x clusters), and `why` a cluster has none (NA where
## it has one), with one message for the clusters without. rows: the
## clustered rows of the fit; V, fit: their covariances and the mixture; o:
## the order of the clusters; Finv: the inverse of the information of each
## (NULL: singular); H: the grid in coordinates; norm: the norms of the
## curves with shape = TRUE (the residuals are divided as the curves are).
.clBands <- function(md, rows, V, fit, o, Finv, H, M, norm, level, nthreads) {
    k <- length(o)
    hw <- df <- matrix(NA_real_, nrow(H), k)
    d <- .clBandDesign(md, rows, M, H, norm)
    why <- rep(d$why %||% NA_character_, k)
    why[vapply(Finv, is.null, NA)] <-
        "a singular information matrix, which leaves no band at all"
    for (i in which(is.na(why))) {
        b <- .clBandCluster(
            d,
            V,
            fit$resp[, o[i]],
            fit$Tc[,, o[i]],
            Finv[[i]],
            H,
            nthreads
        )
        if (is.character(b)) {
            why[i] <- b
            next
        }
        hw[, i] <- stats::qt((1 + level) / 2, b$df) * b$se
        df[, i] <- b$df
    }
    if (!all(is.na(why))) {
        txt <- sprintf(
            paste(
                "%d of %d clusters have no band from the samples (%s);",
                "see metadata()$band\n"
            ),
            sum(!is.na(why)),
            k,
            toString(unique(why[!is.na(why)]))
        )
        cnd <- structure(
            class = c("jeraClusterBand", "message", "condition"),
            list(message = txt, call = NULL)
        )
        message(cnd)
    }
    list(hw = hw, df = df, why = why)
}

## What the band of .clBands() needs and that does not depend on the
## cluster. P (samples x R): the rows A_i X_i (X'X)^-1 M, so that psi_ji =
## P_i' e_ji; E (features x samples): the residuals; u: the unit of every
## sample; df: the degrees of freedom of Bell and McCaffrey for the curve
## at each time of the grid, tr(G)^2 / tr(G^2) with G_ih = g_i' (I - H)_ih
## g_h (units x units) and g_i = P_i H_t'. `why` when there is no band.
.clBandDesign <- function(md, rows, M, H, norm = NULL) {
    X <- md$design
    Y <- md$logNorm
    if (is.null(X) || is.null(Y) || ncol(X) != nrow(M) || ncol(Y) != nrow(X)) {
        return(list(
            why = paste(
                "no 'logNorm' and 'design' in metadata(res) that match the",
                "coefficients"
            )
        ))
    }
    n <- nrow(X)
    ## the columns on one scale and the QR decomposition, not X'X: a trend
    ## over times in milliseconds or nearly dependent covariates make the
    ## normal equations numerically singular
    sc <- sqrt(colSums(X^2))
    qx <- if (all(sc > 0)) qr(X / rep(sc, each = n))
    if (is.null(qx) || qx$rank < ncol(X) || n - qx$rank < 1L) {
        return(list(why = "no residual degrees of freedom"))
    }
    Q <- qr.Q(qx)
    IH <- diag(n) - tcrossprod(Q)
    Y <- Y[rows, , drop = FALSE]
    E <- Y - tcrossprod(Y %*% Q, Q)
    if (!is.null(norm)) {
        E <- E / norm
    }
    id <- md$individual %||% seq_len(n)
    u <- match(id, unique(id))
    ## X (X'X)^-1 M = Q R^-T M, with M in the scale and order of the columns
    P <- (M / sc)[qx$pivot, , drop = FALSE] |>
        backsolve(r = qr.R(qx), transpose = TRUE)
    P <- Q %*% P
    ## the variance of the curve at each time under independent errors, in
    ## units of the error variance
    v0 <- colSums(tcrossprod(P, H)^2)
    ## A_i of a unit with one sample: 1 / sqrt(1 - leverage)
    one <- tabulate(u)[u] == 1L
    h <- diag(IH)
    P[one, ] <- P[one, , drop = FALSE] *
        (h[one] > 1e-8) /
        sqrt(pmax(h[one], 1e-8))
    for (i in unique(u[!one])) {
        s <- which(u == i)
        e <- eigen(IH[s, s], symmetric = TRUE)
        v <- e$vectors[, e$values > 1e-8, drop = FALSE]
        A <- v %*% (t(v) / sqrt(e$values[e$values > 1e-8]))
        P[s, ] <- A %*% P[s, , drop = FALSE]
    }
    a <- tcrossprod(P, H)
    ## tr(G) and tr(G^2) of every time, from G itself (sums of terms of
    ## one sign: the short forms of the traces cancel where a sample has
    ## a leverage near 1). Units of one sample: G = (I - H) * a a'
    tr <- if (all(one)) {
        rbind(colSums(h * a^2), colSums(a^2 * (IH^2 %*% a^2)))
    } else {
        vapply(
            seq_len(nrow(H)),
            \(t) {
                G <- rowsum(t(rowsum(IH * a[, t], u)) * a[, t], u)
                c(sum(diag(G)), sum(G^2))
            },
            c(0, 0)
        )
    }
    ## tr(G) is the expectation of sum_i (g_i' e_i)^2 and equals v0 when
    ## every I - H_ii has an inverse. Where a unit determines a part of the
    ## curve alone (the one individual of a group, a sample with leverage
    ## 1), its residuals say nothing about that part and tr(G) is smaller:
    ## the variation between units cannot be estimated for the curve
    if (!all(tr[1L, ] >= (1 - 1e-6) * v0)) {
        return(list(
            why = paste(
                "a unit that determines a part of the curve alone, so that the",
                "variation between units cannot be estimated"
            )
        ))
    }
    df <- tr[1L, ]^2 / tr[2L, ]
    if (!all(is.finite(df))) {
        return(list(why = "no residual degrees of freedom"))
    }
    list(P = P, E = E, u = u, df = df)
}

## The standard error of the mean curve of one cluster on the grid and its
## degrees of freedom (Satterthwaite, with CT taken as known), or the
## reason why there is none. d: .clBandDesign(); V: the covariances of the
## curves (R x R x features); r: the probabilities of the cluster; Tk: its
## covariance; Finv: the inverse of its information.
.clBandCluster <- function(d, V, r, Tk, Finv, H, nthreads) {
    R <- ncol(H)
    ## the features that enter the information of the cluster (.xdStep)
    use <- r >= 1e-8
    J <- sum(use)
    E <- d$E[use, , drop = FALSE]
    if (anyNA(E)) {
        return("missing values in metadata(res)$logNorm")
    }
    Wi <- .cholInverse(V[,, use, drop = FALSE] + as.vector(Tk), nthreads)
    W <- Wi * rep(r[use], each = R * R)
    ## sum_j W_j psi_ji of every unit: Q[, , s] = sum_j W_j e_js per sample,
    ## times the row of P of the sample, summed over the samples of the unit
    Q <- array(matrix(W, R * R) %*% E, c(R, R, ncol(E)))
    S <- 0
    for (b in seq_len(R)) {
        S <- S + matrix(Q[, b, ], R) * rep(d$P[, b], each = R)
    }
    D <- rowsum(t(S), d$u) %*% t(Finv)
    WT <- array(matrix(aperm(W, c(3, 1, 2)), J * R) %*% Tk, c(J, R, R))
    CT <- matrix(colSums(matrix(.bmm(WT, aperm(Wi, c(3, 1, 2))), J)), R)
    CT <- Finv %*% CT %*% Finv
    vT <- pmax(rowSums((H %*% ((CT + t(CT)) / 2)) * H), 0)
    vI <- rowSums(tcrossprod(H, D)^2)
    df <- ifelse(vI > 0, (vT + vI)^2 / (vI^2 / d$df), Inf)
    list(se = sqrt(vT + vI), df = df)
}

## The number of clusters of clusterCurves(): the mixture is fitted for
## every K (on a sample of 5000 features when there are more), and the
## fit with the best criterion is kept and refitted on all features.
## Returns the fit and the table of the criteria.
.clChooseK <- function(Zo, Vo, K, flat, tau2, criterion, nstart, nthreads) {
    R <- ncol(Zo)
    J <- nrow(Zo)
    sub <- if (J > 5000L) sort(sample.int(J, 5000L)) else seq_len(J)
    fits <- lapply(K, \(k) {
        Zs <- Zo[sub, , drop = FALSE]
        Vs <- Vo[,, sub, drop = FALSE]
        .xdFit(
            Zs,
            Vs,
            .xdInit(Zs, Vs, k, flat, tau2, nstart),
            flat,
            tau2,
            nthreads
        )
    })
    crit <- do.call(
        rbind,
        lapply(seq_along(fits), \(i) {
            f <- fits[[i]]
            k <- ncol(f$mu)
            npar <- k * (R + R * (R + 1) / 2) + k + flat - 1
            bic <- -2 * f$ll + npar * log(length(sub))
            ent <- -sum(f$resp * log(pmax(f$resp, 1e-300)))
            data.frame(
                K = K[i],
                Keff = k,
                logLik = f$ll,
                BIC = bic,
                ICL = bic + 2 * ent
            )
        })
    )
    ## the best criterion; among ties (a larger K that lost components) the
    ## fewest clusters
    cr <- crit[[criterion]]
    top <- which(cr <= min(cr) + 0.01)
    fit <- fits[[top[which.min(crit$Keff[top])]]]
    if (length(sub) < J) {
        fit <- .xdFit(Zo, Vo, fit, flat, tau2, nthreads)
    }
    list(fit = fit, crit = crit)
}

## Squared Mahalanobis distance of each curve z_j (rows of Z) from the
## centre of its component a_j, with covariance T_a + V_j (components
## beyond ncol(fit$mu): the flat one, centre 0 and no spread).
.xdMisfit <- function(Z, V, fit, a, nthreads = 1L) {
    R <- ncol(Z)
    k <- ncol(fit$mu)
    d2 <- rep(NA_real_, nrow(Z))
    for (cc in unique(a[!is.na(a)])) {
        i <- which(a == cc)
        flatC <- cc > k
        D <- sweep(
            Z[i, , drop = FALSE],
            2,
            if (flatC) rep(0, R) else fit$mu[, cc]
        )
        A <- V[,, i, drop = FALSE] +
            if (flatC) 0 else as.vector(fit$Tc[,, cc])
        Ai <- .cholInverse(A, nthreads)
        d2[i] <- .rowQuad(D, Ai)
    }
    d2
}

## Directions z / ||z|| with covariance V / ||z||^2: the noise of the
## curve relative to its size, radial component included (the projected
## delta-method form is singular on the sphere and, with a small radial
## ridge, over-splits the curved set of directions).
.unitShape <- function(Z, V) {
    n2 <- rowSums(Z^2)
    list(Z = Z / sqrt(n2), V = V / rep(n2, each = prod(dim(V)[1:2])))
}

## k-means start for the mixture: cluster covariances are the within-cluster
## covariances (overdispersed, which EM tightens faster than it widens
## narrow ones), floored at the typical error variance tau2; the flat
## component starts with a tenth of the weight.
.xdInit <- function(Z, V, k, flat, tau2, nstart) {
    R <- ncol(Z)
    ## start values only: MacQueen avoids Hartigan-Wong's Quick-TRANSfer
    ## warnings on large sets of nearly tied directions
    cl <- stats::kmeans(
        Z,
        k,
        nstart = nstart,
        iter.max = 200L,
        algorithm = "MacQueen"
    )$cluster
    Tc <- vapply(
        seq_len(k),
        \(i) {
            S <- if (sum(cl == i) > R) {
                stats::cov(Z[cl == i, , drop = FALSE])
            } else {
                diag(tau2, R)
            }
            e <- eigen(S, symmetric = TRUE)
            e$vectors %*% (pmax(e$values, tau2) * t(e$vectors))
        },
        matrix(0, R, R)
    )
    w <- tabulate(cl, k) / nrow(Z)
    list(
        mu = vapply(
            seq_len(k),
            \(i) colMeans(Z[cl == i, , drop = FALSE]),
            numeric(R)
        ),
        Tc = array(Tc, c(R, R, k)),
        pi = if (flat) c(0.9 * w, 0.1) else w
    )
}

## EM for the mixture from start p (mu, Tc, pi), with the regularised M-step
## of Bovy et al. (2011, eq. 19): the MAP estimate under an inverse-Wishart
## prior on every T_k with mode tau2 I that counts as R + 2 observations
## (1 degree of freedom, scale (R + 2) tau2 I; the penalty of Yang et al.
## 2024 with lambda = R + 2). Components with fewer than R + 2 effective
## members are dropped. Returns the final parameters, the responsibilities
## and information of the last E-step, and its log-likelihood.
.xdFit <- function(Z, V, p, flat, tau2, nthreads) {
    maxit <- 100L
    tol <- 1e-5 # smallest change in the mean log-likelihood per feature
    R <- ncol(Z)
    J <- nrow(Z)
    nu <- R + 2
    mu <- p$mu
    Tc <- p$Tc
    pi <- p$pi
    ll0 <- -Inf
    for (it in seq_len(maxit)) {
        k <- ncol(mu)
        s <- .xdStep(Z, V, mu, Tc, pi, flat, nthreads)
        ll <- sum(s$ll)
        done <- abs(ll - ll0) < tol * J
        ll0 <- ll
        if (done || it == maxit) {
            break
        }
        n <- colSums(s$resp)
        keep <- n[seq_len(k)] >= nu
        if (!any(keep)) {
            break
        }
        if (!all(keep)) {
            ll0 <- -Inf
        }
        mu <- s$S1[, keep, drop = FALSE] / rep(n[seq_len(k)][keep], each = R)
        Tc <- array(
            vapply(
                which(keep),
                \(i) {
                    m <- mu[, match(i, which(keep))]
                    S <- (s$Sbb[,, i] -
                        n[i] * tcrossprod(m) +
                        nu * tau2 * diag(R)) /
                        (n[i] + nu)
                    (S + t(S)) / 2
                },
                matrix(0, R, R)
            ),
            c(R, R, sum(keep))
        )
        pi <- n[c(which(keep), if (flat) k + 1L)]
        pi <- pi / sum(pi)
    }
    list(mu = mu, Tc = Tc, pi = pi, resp = s$resp, Fc = s$F, ll = ll)
}

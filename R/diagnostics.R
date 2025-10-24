#' Residual diagnostics for Slingshot curves
#'
#' @description Compute and visualise diagnostic summaries of projection
#'   residuals for simultaneous principal curves fitted by Slingshot. These
#'   helpers make it easier to assess how well each lineage captures the data in
#'   the reduced dimensional space.
#'
#' @param x A \code{PseudotimeOrdering}, \code{SlingshotDataSet} or compatible
#'   object containing fitted Slingshot curves.
#' @param lineage Optional character vector of lineage names to include in the
#'   diagnostics. Defaults to \code{NULL}, meaning all detected lineages. Any
#'   unavailable names are ignored with a warning. Duplicate entries are removed
#'   while preserving the order in which they were supplied.
#' @param na.rm Logical, whether to remove cells with missing information before
#'   returning the diagnostics. Defaults to \code{FALSE}.
#' @param normalize Logical, whether to divide projection distances by a robust
#'   scale estimate (the median absolute deviation). Defaults to \code{FALSE}.
#'
#' @return \code{curveResiduals} returns a data frame with one row per
#'   cell-lineage combination and the columns
#'   \code{cell_id}, \code{lineage}, \code{distance}, \code{pseudotime} and
#'   \code{weight}.
#'
#' @examples
#' data("slingshotExample")
#' rd <- slingshotExample$rd
#' cl <- slingshotExample$cl
#' pto <- slingshot(rd, cl)
#' curveResiduals(pto)
#'
#' @seealso \code{\link{plotCurveResiduals}}
#'
#' @importFrom stats mad sd complete.cases
#' @export
curveResiduals <- function(x, lineage = NULL, na.rm = FALSE, normalize = FALSE) {
    curves <- slingCurves(x)
    if (length(curves) == 0) {
        stop("No curves detected.")
    }
    X <- slingReducedDim(x)
    if (is.null(X)) {
        stop("Reduced dimensional representation is missing.")
    }
    cell_ids <- rownames(X)
    if (is.null(cell_ids)) {
        cell_ids <- as.character(seq_len(nrow(X)))
    }
    pst <- slingPseudotime(x, na = FALSE)
    weights <- slingCurveWeights(x, as.probs = TRUE)
    lineage_names <- names(curves)
    if (is.null(lineage_names)) {
        lineage_names <- paste0("Lineage", seq_along(curves))
    }
    if (!is.null(lineage)) {
        requested_lineages <- lineage
        available_lineages <- lineage_names
        lineage <- unique(lineage[lineage %in% available_lineages])
        missing_lineages <- setdiff(requested_lineages, available_lineages)
        if (length(missing_lineages) > 0) {
            warning("Ignoring unavailable lineages: ",
                paste(missing_lineages, collapse = ", "))
        }
        if (length(lineage) == 0) {
            stop("None of the requested lineages are available.")
        }
        curves <- curves[lineage]
        lineage_names <- lineage
    }
    pst <- pst[, lineage_names, drop = FALSE]
    weights <- weights[, lineage_names, drop = FALSE]

    residuals <- lapply(seq_along(curves), function(ii) {
        curve <- curves[[ii]]
        dist <- abs(curve$dist_ind)
        if (normalize) {
            scale <- stats::mad(dist, center = 0, constant = 1, na.rm = TRUE)
            if (is.na(scale) || scale == 0) {
                scale <- stats::sd(dist, na.rm = TRUE)
            }
            if (is.na(scale) || scale == 0) {
                scale <- 1
            }
            dist <- dist / scale
        }
        data.frame(
            cell_id = cell_ids,
            lineage = lineage_names[[ii]],
            distance = dist,
            pseudotime = pst[, ii],
            weight = weights[, ii],
            stringsAsFactors = FALSE
        )
    })
    residuals <- do.call(rbind, residuals)
    residuals$lineage <- factor(residuals$lineage, levels = lineage_names)
    if (na.rm) {
        residuals <- residuals[stats::complete.cases(residuals), , drop = FALSE]
    }
    rownames(residuals) <- NULL
    residuals
}

#' Plot projection residual diagnostics
#'
#' @description Create a simple boxplot summary of projection residuals for each
#'   lineage.
#'
#' @param x A \code{PseudotimeOrdering}, \code{SlingshotDataSet} or compatible
#'   object containing fitted Slingshot curves.
#' @param lineage Optional character vector of lineage names to display. Any
#'   unavailable names are ignored with a warning. Duplicate entries are removed
#'   while preserving their original order.
#' @param na.rm Logical, passed to \code{curveResiduals}.
#' @param normalize Logical, passed to \code{curveResiduals}.
#' @param ... Additional parameters passed to \code{graphics::boxplot}.
#'
#' @return Invisibly returns the data frame produced by
#'   \code{curveResiduals} for the plotted lineages.
#'
#' @seealso \code{\link{curveResiduals}}
#'
#' @importFrom graphics boxplot
#' @export
plotCurveResiduals <- function(x, lineage = NULL, na.rm = TRUE,
        normalize = FALSE, ...) {
    diagnostics <- curveResiduals(x, lineage = lineage, na.rm = na.rm,
        normalize = normalize)
    if (!is.null(lineage)) {
        diagnostics <- diagnostics[diagnostics$lineage %in% lineage,
            , drop = FALSE]
    }
    if (nrow(diagnostics) == 0) {
        stop("No residuals available for the requested lineages.")
    }
    ylab <- if (normalize) {
        "Scaled projection distance"
    } else {
        "Projection distance"
    }
    graphics::boxplot(distance ~ lineage, data = diagnostics,
        ylab = ylab, xlab = "Lineage", ...)
    invisible(diagnostics)
}

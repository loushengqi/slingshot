#' @title Plot Slingshot output
#' @name plot-SlingshotDataSet
#' @aliases plot-SlingshotDataSet plot,SlingshotDataSet,ANY-method
#'
#' @description Tools for visualizing lineages inferred by \code{slingshot}.
#'
#' @param x a \code{SlingshotDataSet} with results to be plotted.
#' @param type character, the type of output to be plotted, can be one of
#'   \code{"lineages"}, \code{"curves"}, \code{"both"}, \code{"residuals"},
#'   \code{"confidence"}, or \code{"weights"} (by partial matching), see
#'   Details for more.
#' @param linInd integer, an index indicating which lineages should be plotted
#'   (default is to plot all lineages). If \code{col} is a vector, it will be
#'   subsetted by \code{linInd}.
#' @param show.constraints logical, whether or not the user-specified initial
#'   and terminal clusters should be specially denoted by green and red dots,
#'   respectively.
#' @param add logical, indicates whether the output should be added to an
#'   existing plot.
#' @param dims numeric, which dimensions to plot (default is \code{1:2}).
#' @param asp numeric, the y/x aspect ratio, see \code{\link{plot.window}}.
#' @param cex numeric, amount by which points should be magnified, see
#'   \code{\link{par}}.
#' @param lwd numeric, the line width, see \code{\link{par}}.
#' @param col character or numeric, color(s) for plotted objects. When drawing
#'   diagnostic panels, these supply the base colors for points or lines.
#' @param ... additional parameters to be passed to \code{\link{lines}} when
#'   drawing lineages and curves, or to \code{\link{plot}} when requesting
#'   diagnostic displays.
#'
#' @details If \code{type == 'lineages'}, straight line connectors between
#'   cluster centers will be plotted. If \code{type == 'curves'}, simultaneous
#'   principal curves will be plotted. Diagnostic types (\code{'residuals'},
#'   \code{'confidence'}, and \code{'weights'}) produce pseudotime-based
#'   summaries via \code{plotSlingshotDiagnostics}.
#'
#' @details When \code{type} is not specified, the function will first check the
#'   \code{curves} slot and plot the curves, if present. Otherwise,
#'   \code{lineages} will be plotted, if present.
#'
#' @return returns \code{NULL}.
#'
#' @examples
#' data("slingshotExample")
#' rd <- slingshotExample$rd
#' cl <- slingshotExample$cl
#' pto <- slingshot(rd, cl, start.clus = "1")
#' plot(SlingshotDataSet(pto), type = 'b')
#'
#' # add to existing plot
#' sds <- as.SlingshotDataSet(pto)
#' plot(rd, col = 'grey50', asp = 1)
#' lines(sds, lwd = 3)
#'
#' @import graphics
#' @export
plot.SlingshotDataSet <- function(x, type = NULL,
                                  linInd = NULL,
                                  show.constraints = FALSE,
                                  add = FALSE,
                                  dims = seq_len(2),
                                  asp = 1,
                                  cex = 2,
                                  lwd = 2,
                                  col = 1,
                                  ...) {
    diag.types <- c("residuals", "confidence", "weights")
    base.types <- c("curves", "lineages", "both")
    all.types <- c(base.types, diag.types)
    curves <- FALSE
    lineages <- FALSE
    if(is.null(type)){
        if(length(slingCurves(x)) > 0){
            type <- 'curves'
        }else if(length(slingLineages(x)) > 0){
            type <- 'lineages'
        }else{
            stop('No lineages or curves detected.')
        }
    }else{
        type <- all.types[pmatch(type, all.types)]
        if(is.na(type)){
            stop('Unrecognized type argument.')
        }
    }
    if(type %in% diag.types){
        if(add){
            warning("`add` is ignored for diagnostic plots.")
        }
        if(show.constraints){
            warning("`show.constraints` is ignored for diagnostic plots.")
        }
        diag.args <- list(...)
        diag.args <- c(list(x = x,
                            type = type,
                            linInd = linInd,
                            col = col,
                            lwd = lwd),
                       diag.args)
        do.call(plotSlingshotDiagnostics, diag.args)
        return(invisible(NULL))
    }

    col <- rep(col, length(slingLineages(x)))
    
    if(type %in% c('lineages','both')){
        lineages <- TRUE
    }
    if(type %in% c('curves','both')){
        curves <- TRUE
    }
    
    if(lineages & (length(slingLineages(x))==0)){
        stop('No lineages detected.')
    }
    if(curves & (length(slingCurves(x))==0)){
        stop('No curves detected.')
    }
    
    if(is.null(linInd)){
        linInd <- seq_along(slingLineages(x))
    }else{
        linInd <- as.integer(linInd)
        if(!all(linInd %in% seq_along(slingLineages(x)))){
            if(any(linInd %in% seq_along(slingLineages(x)))){
                linInd.removed <-
                    linInd[! linInd %in% seq_along(slingLineages(x))]
                linInd <-
                    linInd[linInd %in% seq_along(slingLineages(x))]
                message('Unrecognized lineage indices (linInd): ',
                        paste(linInd.removed, collapse = ", "))
            }else{
                stop('None of the provided lineage indices',
                     ' (linInd) were found.')
            }
        }
    }
    
    if(lineages){
        X <- reducedDim(x)
        clusterLabels <- slingClusterLabels(x)
        connectivity <- slingMST(x)
        clusters <- rownames(connectivity)
        nclus <- nrow(connectivity)
        centers <- t(vapply(clusters,function(clID){
            w <- clusterLabels[,clID]
            return(apply(X, 2, weighted.mean, w = w))
        }, rep(0,ncol(X))))
        rownames(centers) <- clusters
        X <- X[rowSums(clusterLabels) > 0, , drop = FALSE]
        clusterLabels <- clusterLabels[rowSums(clusterLabels) > 0, ,
                                       drop = FALSE]
        linC <- slingParams(x)
        clus2include <- unique(unlist(slingLineages(x)[linInd]))
    }
    
    if(!add){
        xs <- NULL
        ys <- NULL
        if(lineages){
            xs <- c(xs, centers[,dims[1]])
            ys <- c(ys, centers[,dims[2]])
        }
        if(curves){
            npoints <- nrow(slingCurves(x)[[1]]$s)
            xs <- c(xs, as.numeric(vapply(slingCurves(x),
                                          function(c){ c$s[,dims[1]] }, 
                                          rep(0,npoints))))
            ys <- c(ys, as.numeric(vapply(slingCurves(x),
                                          function(c){ c$s[,dims[2]] }, 
                                          rep(0,npoints))))
        }
        plot(x = NULL, y = NULL, asp = asp,
             xlim = range(xs), ylim = range(ys),
             xlab = colnames(reducedDim(x))[dims[1]],
             ylab = colnames(reducedDim(x))[dims[2]])
    }
    
    if(lineages){
        for(i in seq_len(nclus-1)){
            for(j in seq(i+1,nclus)){
                if(connectivity[i,j]==1 &
                   all(clusters[c(i,j)] %in% clus2include)){
                    lines(centers[c(i,j), dims],
                          lwd = lwd, col = col[1], ...)
                }
            }
        }
        points(centers[clusters %in% clus2include, dims],
               cex = cex, pch = 16, col = col[1])
        if(show.constraints){
            if(any(linC$start.given)){
                points(centers[clusters %in%
                                   linC$start.clus[linC$start.given], dims,
                               drop=FALSE], cex = cex / 2,
                       col = 'green3', pch = 16)
            }
            if(any(linC$end.given)){
                points(centers[clusters %in%
                                   linC$end.clus[linC$end.given] &
                                   clusters %in% clus2include,
                               dims,drop=FALSE], cex = cex / 2,
                       col = 'red2', pch = 16)
            }
        }
        
    }
    if(curves){
        for(ii in seq_along(slingCurves(x))[linInd]){
            c <- slingCurves(x)[[ii]]
            lines(c$s[c$ord, dims], lwd = lwd, col = col[ii], ...)
        }
    }
    invisible(NULL)
}


#' @rdname plot-SlingshotDataSet
#' @importFrom graphics lines
#' @export
lines.SlingshotDataSet <- function(x,
                                   type = NULL,
                                   dims = seq_len(2),
                                   ...) {
    plot(x, type = type, add = TRUE, dims = dims, ...)
    invisible(NULL)
}

#' @title Diagnostic plots for Slingshot fits
#' @name plotSlingshotDiagnostics
#'
#' @description Visualization utilities for assessing Slingshot trajectory
#'   inference results. Diagnostic plots summarize fitted residuals, empirical
#'   confidence bands, or lineage assignment weights along pseudotime for each
#'   lineage.
#'
#' @param x an object containing Slingshot output, such as a
#'   \code{SlingshotDataSet}, \code{PseudotimeOrdering}, or compatible
#'   \code{SingleCellExperiment}.
#' @param type character, specifying which diagnostic to draw. Accepted values
#'   are \code{"residuals"}, \code{"confidence"}, or \code{"weights"}.
#' @param linInd integer vector specifying which lineages to include. Defaults
#'   to all available lineages.
#' @param smoothing logical, whether to overlay a smoothed trend line when
#'   plotting residuals or weights.
#' @param bins integer, number of pseudotime bins used to estimate confidence
#'   intervals for residual distances.
#' @param conf.levels numeric vector with values between 0 and 1 giving the
#'   central coverage for the plotted confidence envelopes (for example,
#'   \code{c(0.5, 0.95)}).
#' @param fill character vector of colors used to shade confidence envelopes.
#' @param col character vector giving base colors used for points.
#' @param smooth.col character vector giving the color for trend lines or
#'   median trajectories.
#' @param lwd numeric, line width for smoothed trends or median trajectories.
#' @param point.cex numeric, expansion factor for plotted points.
#' @param probabilities logical, whether lineage weights should be rescaled to
#'   sum to one across lineages before plotting.
#' @param ... additional arguments passed to \code{plot} for each panel.
#'
#' @return Invisibly returns \code{NULL}.
#'
#' @examples
#' data("slingshotExample")
#' rd <- slingshotExample$rd
#' cl <- slingshotExample$cl
#' sds <- slingshot(rd, cl, start.clus = "1")
#' sds <- SlingshotDataSet(sds)
#' plotSlingshotDiagnostics(sds, type = "residuals")
#'
#' @export
plotSlingshotDiagnostics <- function(x,
                                     type = c("residuals", "confidence",
                                              "weights"),
                                     linInd = NULL,
                                     smoothing = TRUE,
                                     bins = 20,
                                     conf.levels = c(0.5, 0.95),
                                     fill = "steelblue",
                                     col = "grey40",
                                     smooth.col = "firebrick",
                                     lwd = 2,
                                     point.cex = 0.6,
                                     probabilities = TRUE,
                                     ...) {
    type <- match.arg(type)
    curves <- slingCurves(x)
    if(length(curves) == 0){
        stop('No curves detected.')
    }
    pst <- slingPseudotime(x, na = FALSE)
    if(is.null(dim(pst)) || ncol(pst) == 0){
        stop('No pseudotime values available for plotting.')
    }
    weights.raw <- slingCurveWeights(x, as.probs = FALSE)
    weights.display <- slingCurveWeights(x, as.probs = probabilities)
    weights.raw[is.na(weights.raw)] <- 0
    weights.display[!is.finite(weights.display)] <- 0
    if(is.null(linInd)){
        linInd <- seq_len(ncol(pst))
    }else{
        linInd <- as.integer(linInd)
        if(!all(linInd %in% seq_len(ncol(pst)))){
            valid <- linInd[linInd %in% seq_len(ncol(pst))]
            if(length(valid) == 0){
                stop('None of the provided lineage indices (linInd) were found.')
            }
            message('Unrecognized lineage indices (linInd): ',
                    paste(setdiff(linInd, valid), collapse = ', '))
            linInd <- valid
        }
    }
    lineage.names <- colnames(pst)
    if(is.null(lineage.names)){
        lineage.names <- paste0('Lineage ', seq_len(ncol(pst)))
    }
    dist.mat <- vapply(curves, function(pc){
        if(!is.null(pc$dist_ind)){
            return(as.numeric(pc$dist_ind))
        }
        if(!is.null(pc$distances)){
            return(as.numeric(pc$distances))
        }
        if(!is.null(pc$dist)){
            return(as.numeric(pc$dist))
        }
        rep(NA_real_, length(pc$lambda))
    }, numeric(nrow(pst)))
    rownames(dist.mat) <- rownames(pst)
    colnames(dist.mat) <- names(curves)
    dots <- list(...)
    layout_for <- function(k){
        if(k <= 1){
            return(c(1, 1))
        }
        nr <- floor(sqrt(k))
        nc <- ceiling(k / nr)
        while(nr * nc < k){
            nr <- nr + 1
            nc <- ceiling(k / nr)
        }
        c(nr, nc)
    }
    panel.layout <- layout_for(length(linInd))
    op <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(op))
    graphics::par(mfrow = panel.layout)
    col <- rep(col, length.out = length(linInd))
    smooth.col <- rep(smooth.col, length.out = length(linInd))
    fill <- rep(fill, length.out = max(1, length(conf.levels)))
    show_message_panel <- function(main.label, msg){
        graphics::plot.new()
        graphics::title(main = main.label)
        graphics::text(0.5, 0.5, labels = msg)
    }
    for(ii in seq_along(linInd)){
        lin <- linInd[ii]
        name <- lineage.names[lin]
        idx <- weights.raw[, lin] > 0 &
            !is.na(pst[, lin]) &
            !is.na(dist.mat[, lin])
        if(type == "residuals"){
            if(sum(idx, na.rm = TRUE) < 2){
                show_message_panel(name, 'Insufficient data to plot residuals.')
                next
            }
            xvals <- pst[idx, lin]
            yvals <- dist.mat[idx, lin]
            plot.args <- c(list(x = xvals,
                                y = yvals),
                           dots)
            if(is.null(plot.args$xlab)){
                plot.args$xlab <- 'Pseudotime'
            }
            if(is.null(plot.args$ylab)){
                plot.args$ylab <- 'Residual distance'
            }
            if(is.null(plot.args$main)){
                plot.args$main <- name
            }
            if(is.null(plot.args$col)){
                plot.args$col <- col[ii]
            }
            if(is.null(plot.args$pch)){
                plot.args$pch <- 16
            }
            if(is.null(plot.args$cex)){
                plot.args$cex <- point.cex
            }
            do.call(graphics::plot, plot.args)
            if(isTRUE(smoothing) && length(unique(xvals)) > 1){
                sm <- stats::lowess(xvals, yvals)
                graphics::lines(sm, col = smooth.col[ii], lwd = lwd)
            }
            next
        }
        if(type == "weights"){
            idx.w <- weights.display[, lin] > 0 & !is.na(pst[, lin])
            if(sum(idx.w, na.rm = TRUE) < 2){
                show_message_panel(name, 'Insufficient data to plot weights.')
                next
            }
            xvals <- pst[idx.w, lin]
            yvals <- weights.display[idx.w, lin]
            plot.args <- c(list(x = xvals,
                                y = yvals),
                           dots)
            if(is.null(plot.args$xlab)){
                plot.args$xlab <- 'Pseudotime'
            }
            if(is.null(plot.args$ylab)){
                plot.args$ylab <- 'Lineage weight'
            }
            if(is.null(plot.args$main)){
                plot.args$main <- name
            }
            if(is.null(plot.args$col)){
                plot.args$col <- col[ii]
            }
            if(is.null(plot.args$pch)){
                plot.args$pch <- 16
            }
            if(is.null(plot.args$cex)){
                plot.args$cex <- point.cex
            }
            if(is.null(plot.args$ylim)){
                if(isTRUE(probabilities)){
                    plot.args$ylim <- c(0, 1)
                }else{
                    plot.args$ylim <- range(yvals, na.rm = TRUE)
                }
            }
            do.call(graphics::plot, plot.args)
            graphics::abline(h = c(0, 1), col = grDevices::adjustcolor('grey60',
                                                                        alpha.f = 0.5),
                             lty = 3)
            if(isTRUE(smoothing) && length(unique(xvals)) > 1){
                sm <- stats::lowess(xvals, yvals)
                graphics::lines(sm, col = smooth.col[ii], lwd = lwd)
            }
            next
        }
        # confidence intervals
        if(sum(idx, na.rm = TRUE) < 5){
            show_message_panel(name, 'Insufficient data to plot confidence.')
            next
        }
        lambda <- pst[idx, lin]
        resid <- dist.mat[idx, lin]
        if(length(unique(lambda)) < 2){
            show_message_panel(name, 'Pseudotime range too small for confidence plot.')
            next
        }
        bins <- max(1L, as.integer(bins))
        breaks <- seq(min(lambda, na.rm = TRUE),
                      max(lambda, na.rm = TRUE),
                      length.out = bins + 1)
        if(length(unique(breaks)) < 2){
            show_message_panel(name, 'Unable to determine pseudotime bins.')
            next
        }
        bin.id <- cut(lambda, breaks = breaks, include.lowest = TRUE, labels = FALSE)
        valid <- !is.na(bin.id)
        if(!any(valid)){
            show_message_panel(name, 'Unable to determine pseudotime bins.')
            next
        }
        split.idx <- split(seq_along(resid[valid]), bin.id[valid])
        centers <- vapply(split.idx, function(i){
            mean(lambda[valid][i], na.rm = TRUE)
        }, numeric(1))
        med <- vapply(split.idx, function(i){
            stats::median(resid[valid][i], na.rm = TRUE)
        }, numeric(1))
        conf.levels <- sort(unique(conf.levels[conf.levels > 0 & conf.levels < 1]),
                            decreasing = TRUE)
        quantiles <- vector("list", length(conf.levels))
        bin.mask <- !is.na(centers) & !is.na(med)
        if(length(conf.levels) > 0){
            for(jj in seq_along(conf.levels)){
                level <- conf.levels[jj]
                lower.p <- (1 - level) / 2
                upper.p <- 1 - lower.p
                q.lower <- vapply(split.idx, function(i){
                    stats::quantile(resid[valid][i], probs = lower.p,
                                     na.rm = TRUE, type = 7)
                }, numeric(1))
                q.upper <- vapply(split.idx, function(i){
                    stats::quantile(resid[valid][i], probs = upper.p,
                                     na.rm = TRUE, type = 7)
                }, numeric(1))
                quantiles[[jj]] <- rbind(lower = q.lower, upper = q.upper)
                bin.mask <- bin.mask & !is.na(q.lower) & !is.na(q.upper)
            }
        }
        if(!any(bin.mask)){
            show_message_panel(name, 'Insufficient data to estimate confidence.')
            next
        }
        centers <- centers[bin.mask]
        med <- med[bin.mask]
        if(length(quantiles) > 0){
            quantiles <- lapply(quantiles, function(q){
                q[, bin.mask, drop = FALSE]
            })
        }
        if(length(centers) < 2){
            show_message_panel(name, 'Insufficient data to plot confidence.')
            next
        }
        plot.args <- c(list(x = centers,
                            y = med,
                            type = 'n'),
                       dots)
        if(is.null(plot.args$xlab)){
            plot.args$xlab <- 'Pseudotime'
        }
        if(is.null(plot.args$ylab)){
            plot.args$ylab <- 'Residual distance'
        }
        if(is.null(plot.args$main)){
            plot.args$main <- name
        }
        if(is.null(plot.args$xlim)){
            plot.args$xlim <- range(centers, na.rm = TRUE)
        }
        y.range <- med
        if(length(quantiles) > 0){
            y.range <- c(y.range, unlist(quantiles, use.names = FALSE))
        }
        if(is.null(plot.args$ylim)){
            plot.args$ylim <- range(y.range, na.rm = TRUE)
        }
        do.call(graphics::plot, plot.args)
        if(length(quantiles) > 0){
            alpha.seq <- seq(0.6, 0.2, length.out = length(quantiles))
            for(jj in seq_along(quantiles)){
                q <- quantiles[[jj]]
                graphics::polygon(x = c(centers, rev(centers)),
                                  y = c(q["upper", ], rev(q["lower", ])),
                                  border = NA,
                                  col = grDevices::adjustcolor(fill[jj],
                                                               alpha.f = alpha.seq[jj]))
            }
        }
        graphics::lines(centers, med, col = smooth.col[ii], lwd = lwd)
    }
    invisible(NULL)
}



#' @name plot3d-SlingshotDataSet
#' @title Plot Slingshot output in 3D
#'
#' @description Tools for visualizing lineages inferred by \code{slingshot}.
#'
#' @param x a \code{SlingshotDataSet} with results to be plotted.
#' @param type character, the type of output to be plotted, can be one of
#'   \code{"lineages"}, \code{curves}, or \code{both} (by partial matching), see
#'   Details for more.
#' @param linInd integer, an index indicating which lineages should be plotted
#'   (default is to plot all lineages). If \code{col} is a vector, it will be
#'   subsetted by \code{linInd}.
#' @param add logical, indicates whether the output should be added to an
#'   existing plot.
#' @param dims numeric, which dimensions to plot (default is \code{1:3}).
#' @param aspect either a logical indicating whether to adjust the aspect ratio
#'   or a new ratio, see \code{\link[rgl:plot3d]{plot3d}}.
#' @param size numeric, size of points for MST (default is \code{10}), see
#'   \code{\link[rgl:plot3d]{plot3d}}.
#' @param col character or numeric, color(s) for lines, see \code{\link{par}}.
#' @param ... additional parameters to be passed to \code{lines3d}.
#'
#' @details If \code{type == 'lineages'}, straight line connectors between
#'   cluster centers will be plotted. If \code{type == 'curves'}, simultaneous
#'   principal curves will be plotted.
#'
#' @details When \code{type} is not specified, the function will first check the
#'   \code{curves} slot and plot the curves, if present. Otherwise,
#'   \code{lineages} will be plotted, if present.
#'
#' @return returns \code{NULL}.
#'
#' @examples
#' \donttest{
#' library(rgl)
#' data("slingshotExample")
#' rd <- slingshotExample$rd
#' cl <- slingshotExample$cl
#' rd <- cbind(rd, rnorm(nrow(rd)))
#' pto <- slingshot(rd, cl, start.clus = "1")
#' sds <- SlingshotDataSet(pto)
#' plot3d.SlingshotDataSet(sds, type = 'b')
#'
#' # add to existing plot
#' plot3d(rd, col = 'grey50', aspect = 'iso')
#' plot3d.SlingshotDataSet(sds, lwd = 3, add = TRUE)
#' }
# #' @importFrom rgl plot3d
#' @export
plot3d.SlingshotDataSet <- function(x,
                                    type = NULL,
                                    linInd = NULL,
                                    add = FALSE,
                                    dims = seq_len(3),
                                    aspect = 'iso',
                                    size = 10,
                                    col = 1,
                                    ...){
    if (!requireNamespace("rgl", quietly = TRUE)) {
        stop("Package 'rgl' is required for 3D plotting.",
             call. = FALSE)
    }
    col <- rep(col, length(slingLineages(x)))
    n <- nrow(reducedDim(x))
    curves <- FALSE
    lineages <- FALSE
    if(is.null(type)){
        if(length(slingCurves(x)) > 0){
            type <- 'curves'
        }else if(length(slingLineages(x)) > 0){
            type <- 'lineages'
        }else{
            stop('No lineages or curves detected.')
        }
    }else{
        type <- c('curves','lineages','both')[pmatch(type,c('curves','lineages',
                                                            'both'))]
        if(is.na(type)){
            stop('Unrecognized type argument.')
        }
    }

    if(type %in% c('lineages','both')){
        lineages <- TRUE
    }
    if(type %in% c('curves','both')){
        curves <- TRUE
    }

    if(lineages & (length(slingLineages(x))==0)){
        stop('No lineages detected.')
    }
    if(curves & (length(slingCurves(x))==0)){
        stop('No curves detected.')
    }

    if(is.null(linInd)){
        linInd <- seq_along(slingLineages(x))
    }else{
        linInd <- as.integer(linInd)
        if(!all(linInd %in% seq_along(slingLineages(x)))){
            if(any(linInd %in% seq_along(slingLineages(x)))){
                linInd.removed <-
                    linInd[! linInd %in% seq_along(slingLineages(x))]
                linInd <-
                    linInd[linInd %in% seq_along(slingLineages(x))]
                message('Unrecognized lineage indices (linInd): ',
                        paste(linInd.removed, collapse = ", "))
            }else{
                stop('None of the provided lineage indices',
                     ' (linInd) were found.')
            }
        }
    }

    if(lineages){
        X <- reducedDim(x)
        clusterLabels <- slingClusterLabels(x)
        connectivity <- slingMST(x)
        clusters <- rownames(connectivity)
        nclus <- nrow(connectivity)
        centers <- t(vapply(clusters,function(clID){
            w <- clusterLabels[,clID]
            return(apply(X, 2, weighted.mean, w = w))
        }, rep(0,ncol(X))))
        rownames(centers) <- clusters
        X <- X[rowSums(clusterLabels) > 0, , drop = FALSE]
        clusterLabels <- clusterLabels[rowSums(clusterLabels) > 0, ,
                                       drop = FALSE]
        clus2include <- unique(unlist(slingLineages(x)[linInd]))
    }

    if(!add){
        xs <- NULL
        ys <- NULL
        zs <- NULL
        if(lineages){
            xs <- c(xs, centers[,dims[1]])
            ys <- c(ys, centers[,dims[2]])
            zs <- c(zs, centers[,dims[3]])
        }
        if(curves){
            npoints <- nrow(slingCurves(x)[[1]]$s)
            xs <- c(xs, as.numeric(vapply(slingCurves(x), function(c){
                c$s[,dims[1]] }, rep(0,npoints))))
            ys <- c(ys, as.numeric(vapply(slingCurves(x), function(c){
                c$s[,dims[2]] }, rep(0,npoints))))
            zs <- c(zs, as.numeric(vapply(slingCurves(x), function(c){
                c$s[,dims[3]] }, rep(0,npoints))))
        }
        rgl::plot3d(x = NULL, y = NULL, z = NULL, aspect = aspect,
                    xlim = range(xs), ylim = range(ys), zlim = range(zs),
                    xlab = colnames(reducedDim(x))[dims[1]],
                    ylab = colnames(reducedDim(x))[dims[2]],
                    zlab = colnames(reducedDim(x))[dims[3]])
    }

    if(lineages){
        for(i in seq_len(nclus-1)){
            for(j in seq(i+1,nclus)){
                if(connectivity[i,j]==1 &
                   all(clusters[c(i,j)] %in% clus2include)){
                    rgl::lines3d(x = centers[c(i,j),dims[1]],
                                 y = centers[c(i,j),dims[2]],
                                 z = centers[c(i,j),dims[3]],
                                 col = col[1], ...)
                }
            }
        }
        rgl::points3d(centers[clusters %in% clus2include, dims],
               size = size, col = col[1])
    }
    if(curves){
        for(ii in seq_along(slingCurves(x))[linInd]){
            c <- slingCurves(x)[[ii]]
            rgl::lines3d(c$s[c$ord,dims], col = col[ii], ...)
        }
    }
    invisible(NULL)
}

#' @title Pairs plot of Slingshot output
#' @name pairs-SlingshotDataSet
#'
#' @description A tool for quickly visualizing lineages inferred by
#'   \code{slingshot}.
#'
#' @param x a \code{SlingshotDataSet} with results to be plotted.
#' @param type character, the type of output to be plotted, can be one of
#'   \code{"lineages"}, \code{curves}, or \code{both} (by partial matching), see
#'   Details for more.
#' @param show.constraints logical, whether or not the user-specified initial
#'   and terminal clusters should be specially denoted by green and red dots,
#'   respectively.
#' @param col character, color vector for points.
#' @param pch integer or character specifying the plotting symbol, see
#'   \code{\link{par}}.
#' @param cex numeric, amount by which points should be magnified, see
#'   \code{\link{par}}.
#' @param lwd numeric, the line width, see \code{\link{par}}.
#' @param ... additional parameters for \code{plot} or \code{axis}, see
#'   \code{\link[graphics]{pairs}}.
#' @param labels character, the names of the variables, see
#'   \code{\link[graphics]{pairs}}.
#' @param horInd see \code{\link[graphics]{pairs}}.
#' @param verInd see \code{\link[graphics]{pairs}}.
#' @param lower.panel see \code{\link[graphics]{pairs}}.
#' @param upper.panel see \code{\link[graphics]{pairs}}.
#' @param diag.panel see \code{\link[graphics]{pairs}}.
#' @param text.panel see \code{\link[graphics]{pairs}}.
#' @param label.pos see \code{\link[graphics]{pairs}}.
#' @param line.main see \code{\link[graphics]{pairs}}.
#' @param cex.labels see \code{\link[graphics]{pairs}}.
#' @param font.labels see \code{\link[graphics]{pairs}}.
#' @param row1attop see \code{\link[graphics]{pairs}}.
#' @param gap see \code{\link[graphics]{pairs}}.
#'
#' @details If \code{type == 'lineages'}, straight line connectors between
#'   cluster centers will be plotted. If \code{type == 'curves'}, simultaneous
#'   principal curves will be plotted.
#'
#' @details When \code{type} is not specified, the function will first check the
#'   \code{curves} slot and plot the curves, if present. Otherwise,
#'   \code{lineages} will be plotted, if present.
#'
#' @return returns \code{NULL}.
#'
#' @examples
#' data("slingshotExample")
#' rd <- slingshotExample$rd
#' cl <- slingshotExample$cl
#' pto <- slingshot(rd, cl, start.clus = "1")
#' pairs(SlingshotDataSet(pto))
#'
#' @importFrom grDevices dev.flush dev.hold
#' @import graphics
#' @export
pairs.SlingshotDataSet <-
    function (x, type = NULL, show.constraints = FALSE, col = NULL,
              pch = 16, cex=1, lwd=2, ...,
              labels, horInd = seq_len(nc), verInd = seq_len(nc),
              lower.panel = FALSE, upper.panel = TRUE,
              diag.panel = NULL, text.panel = textPanel,
              label.pos = 0.5 + has.diag/3, line.main = 3,
              cex.labels = NULL, font.labels = 1,
              row1attop = TRUE, gap = 1)
    {
        #####
        lp.sling <- lower.panel
        up.sling <- upper.panel
        panel <- points
        if(!up.sling){
            upper.panel <- NULL
        }else{
            upper.panel <- panel
        }
        if(!lower.panel){
            lower.panel <- NULL
        }else{
            lower.panel <- panel
        }
        log = ""
        sds <- x
        x <- reducedDim(sds)
        curves <- FALSE
        lineages <- FALSE
        if(is.null(type)){
            if(length(slingCurves(sds)) > 0){
                type <- 'curves'
            }else if(length(slingLineages(sds)) > 0){
                type <- 'lineages'
            }else{
                stop('No lineages or curves detected.')
            }
        }else{
            type <- c('curves','lineages','both')[pmatch(type,
                                                         c('curves','lineages',
                                                           'both'))]
            if(is.na(type)){
                stop('Unrecognized type argument.')
            }
        }
        if(type %in% c('lineages','both')){
            lineages <- TRUE
        }
        if(type %in% c('curves','both')){
            curves <- TRUE
        }
        if(lineages & (length(slingLineages(sds))==0)){
            stop('No lineages detected.')
        }
        if(curves & (length(slingCurves(sds))==0)){
            stop('No curves detected.')
        }
        if(lineages){
            forest <- slingMST(sds)
            clusters <- rownames(forest)
            nclus <- nrow(forest)
            centers <- t(vapply(clusters,function(clID){
                w <- slingClusterLabels(sds)[,clID]
                return(apply(x, 2, weighted.mean, w = w))
            }, rep(0,ncol(reducedDim(sds)))))
            rownames(centers) <- clusters
            linC <- slingParams(sds)
        }
        range.max <- max(apply(x,2,function(xi){
            r <- range(xi, na.rm = TRUE)
            return(abs(r[2] - r[1]))
        }))
        plot.ranges <- apply(x,2,function(xi){
            mid <- (max(xi,na.rm = TRUE) + min(xi,na.rm = TRUE))/2
            return(c(mid - range.max/2, mid + range.max/2))
        })
        if(is.null(col)){
            if(requireNamespace("RColorBrewer", quietly = TRUE)) {
                cc <- c(RColorBrewer::brewer.pal(9, "Set1")[-c(1,3,6)],
                        RColorBrewer::brewer.pal(7, "Set2")[-2],
                        RColorBrewer::brewer.pal(6, "Dark2")[-5],
                        RColorBrewer::brewer.pal(8, "Set3")[-c(1,2)])
            } else {
                cc <- seq_len(100)
            }
            col <- cc[apply(slingClusterLabels(sds),1,which.max)]
        }
        #####
        if(doText <- missing(text.panel) || is.function(text.panel))
            textPanel <-
            function(x = 0.5, y = 0.5, txt, cex, font)
                text(x, y, txt, cex = cex, font = font)

        localAxis <- function(side, x, y, xpd, bg, col=NULL, lwd=NULL, main,
                              oma, ...) {
            ## Explicitly ignore any color argument passed in as
            ## it was most likely meant for the data points and
            ## not for the axis.
            xpd <- NA
            if(side %% 2L == 1L && xl[j]) xpd <- FALSE
            if(side %% 2L == 0L && yl[i]) xpd <- FALSE
            if(side %% 2L == 1L) Axis(x, side = side, xpd = xpd, ...)
            else Axis(y, side = side, xpd = xpd, ...)
        }

        localPlot <- function(..., main, oma, font.main, cex.main) plot(...)
        localLowerPanel <- function(..., main, oma, font.main, cex.main)
            lower.panel(...)
        localUpperPanel <- function(..., main, oma, font.main, cex.main)
            upper.panel(...)
        localDiagPanel <- function(..., main, oma, font.main, cex.main)
            diag.panel(...)

        dots <- list(...); nmdots <- names(dots)
        if (!is.matrix(x)) {
            x <- as.data.frame(x)
            for(i in seq_along(names(x))) {
                if(is.factor(x[[i]]) || is.logical(x[[i]]))
                    x[[i]] <- as.numeric(x[[i]])
                if(!is.numeric(unclass(x[[i]])))
                    stop("non-numeric argument to 'pairs'")
            }
        } else if (!is.numeric(x)) stop("non-numeric argument to 'pairs'")
        panel <- match.fun(panel)
        if((has.lower <- !is.null(lower.panel)) && !missing(lower.panel))
            lower.panel <- match.fun(lower.panel)
        if((has.upper <- !is.null(upper.panel)) && !missing(upper.panel))
            upper.panel <- match.fun(upper.panel)
        if((has.diag  <- !is.null( diag.panel)) && !missing( diag.panel))
            diag.panel <- match.fun( diag.panel)

        if(row1attop) {
            tmp <- lower.panel; lower.panel <- upper.panel; upper.panel <- tmp
            tmp <- has.lower; has.lower <- has.upper; has.upper <- tmp
        }

        nc <- ncol(x)
        if (nc < 2L) stop("only one column in the argument to 'pairs'")
        if(!all(horInd >= 1L & horInd <= nc))
            stop("invalid argument 'horInd'")
        if(!all(verInd >= 1L & verInd <= nc))
            stop("invalid argument 'verInd'")
        if(doText) {
            if (missing(labels)) {
                labels <- colnames(x)
                if (is.null(labels)) labels <- paste("var", 1L:nc)
            }
            else if(is.null(labels)) doText <- FALSE
        }
        oma <- if("oma" %in% nmdots) dots$oma
        main <- if("main" %in% nmdots) dots$main
        if (is.null(oma))
            oma <- c(4, 4, if(!is.null(main)) 6 else 4, 4)
        opar <- par(mfrow = c(length(horInd), length(verInd)),
                    mar = rep.int(gap/2, 4), oma = oma)
        on.exit(par(opar))
        dev.hold(); on.exit(dev.flush(), add = TRUE)

        xl <- yl <- logical(nc)
        if (is.numeric(log)) xl[log] <- yl[log] <- TRUE
        else {xl[] <- grepl("x", log); yl[] <- grepl("y", log)}
        for (i in if(row1attop) verInd else rev(verInd))
            for (j in horInd) {
                l <- paste0(ifelse(xl[j], "x", ""), ifelse(yl[i], "y", ""))
                localPlot(x[, j], x[, i], xlab = "", ylab = "",
                          axes = FALSE, type = "n", ..., log = l,
                          xlim = plot.ranges[,j], ylim = plot.ranges[,i])
                if(i == j || (i < j && has.lower) || (i > j && has.upper) ) {
                    box()
                    if(i == 1  && (!(j %% 2L) || !has.upper || !has.lower ))
                        localAxis(1L + 2L*row1attop, x[, j], x[, i], ...)
                    if(i == nc && (  j %% 2L  || !has.upper || !has.lower ))
                        localAxis(3L - 2L*row1attop, x[, j], x[, i], ...)
                    if(j == 1  && (!(i %% 2L) || !has.upper || !has.lower ))
                        localAxis(2L, x[, j], x[, i], ...)
                    if(j == nc && (  i %% 2L  || !has.upper || !has.lower ))
                        localAxis(4L, x[, j], x[, i], ...)
                    mfg <- par("mfg")
                    if(i == j) {
                        if (has.diag) localDiagPanel(as.vector(x[, i]), ...)
                        if (doText) {
                            par(usr = c(0, 1, 0, 1))
                            if(is.null(cex.labels)) {
                                l.wid <- strwidth(labels, "user")
                                cex.labels <- max(0.8, min(2, .9 / max(l.wid)))
                            }
                            xlp <- if(xl[i]) 10^0.5 else 0.5
                            ylp <- if(yl[j]) 10^label.pos else label.pos
                            text.panel(xlp, ylp, labels[i],
                                       cex = cex.labels, font = font.labels)
                        }
                    } else if(i < j){
                        if(up.sling){
                            points(as.vector(x[, j]), as.vector(x[, i]),
                                   col = col, cex = cex, pch=pch, ...)
                            if(lineages){
                                for(ii in seq_len(nclus-1)){
                                    for(jj in seq(ii+1,nclus)){
                                        if(forest[ii,jj]==1){
                                            seg.col <- 1
                                            lines(centers[c(ii,jj),j],
                                                  centers[c(ii,jj),i],
                                                  lwd = lwd, col = seg.col, ...)
                                        }
                                    }
                                }
                                points(centers[,j],centers[,i], pch = pch,
                                       cex=2*cex)
                                if(show.constraints){
                                    if(any(linC$start.given)){
                                        st.ind <- clusters %in%
                                            linC$start.clus[linC$start.given]
                                        points(centers[st.ind,j],
                                               centers[st.ind,i], cex = cex,
                                               col = 'green3',
                                               pch = pch)
                                    }
                                    if(any(linC$end.given)){
                                        en.ind <- clusters %in%
                                            linC$end.clus[linC$end.given]
                                        points(centers[en.ind,j],
                                               centers[en.ind,i], cex = cex,
                                               col = 'red2', pch = pch)
                                    }
                                }
                            }
                            if(curves){
                                for(c in slingCurves(sds)){
                                    lines(c$s[c$ord,c(j,i)], lwd = lwd,
                                          col=1, ...)
                                }
                            }
                        }
                    }
                    else{
                        if(lp.sling){
                            points(as.vector(x[, j]), as.vector(x[, i]),
                                   col = col, cex = cex, pch=pch, ...)
                            if(lineages){
                                for(ii in seq_len(nclus-1)){
                                    for(jj in seq(ii+1,nclus)){
                                        if(forest[ii,jj]==1){
                                            seg.col <- 1
                                            lines(centers[c(ii,jj),j],
                                                  centers[c(ii,jj),i],
                                                  lwd = lwd, col = seg.col,...)
                                        }
                                    }
                                }
                                points(centers[,j],centers[,i], pch = pch,
                                       cex = 2*cex)
                                if(show.constraints){
                                    if(any(linC$start.given)){
                                        st.ind <- clusters %in%
                                            linC$start.clus[linC$start.given]
                                        points(centers[st.ind,j],
                                               centers[st.ind,i], cex = cex,
                                               col = 'green3',
                                               pch = pch)
                                    }
                                    if(any(linC$end.given)){
                                        en.ind <- clusters %in%
                                            linC$end.clus[linC$end.given]
                                        points(centers[en.ind,j],
                                               centers[en.ind,i], cex = cex,
                                               col = 'red2', pch = pch)
                                    }
                                }
                            }
                            if(curves){
                                for(c in slingCurves(sds)){
                                    lines(c$s[c$ord,c(j,i)],lwd = lwd,
                                          col=1, ...)
                                }
                            }
                        }
                    }
                    if (any(par("mfg") != mfg))
                        stop("the 'panel' function made a new plot")
                } else par(new = FALSE)

            }
        if (!is.null(main)) {
            font.main <- if("font.main" %in% nmdots){
                dots$font.main
            }else par("font.main")
            cex.main <- if("cex.main" %in%
                           nmdots) dots$cex.main else par("cex.main")
            mtext(main, 3, line.main, outer=TRUE, at = 0.5, cex = cex.main,
                  font = font.main)
        }
        invisible(NULL)
    }



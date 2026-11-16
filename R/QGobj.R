## Create an object that allows calculations of aspects of a NCSS fit
##
##' Create an object that allows calculations of aspects of a NCSS fit
##'
##' Combines the \code{\link{QG}} matrices for the knots \code{ti} with
##' the fitted values of a natural cubic smoothing spline (NCSS) at those
##' knots, and the second derivatives of the spline at the knots that they
##' imply.  The result is used by \code{\link{area.ncss}}; for maxima,
##' rates and their locations use \code{\link{curvefeatures}} with
##' \code{splinebasis(QG(ti))}.
##'
##' @title A NCSS object
##' @param ti a vector of values that form the knots of the NCSS
##' @param ghat a vector of fitted values of the NCSS at the (sorted,
##' unique) \code{ti}
##' @param varcov an optional variance matrix of \code{ghat}; if given,
##' \code{\link{area.ncss}} also returns a standard error
##' @return a list with the components of \code{\link{QG}}, together with
##' \code{ghat}, \code{ghat2} (the second derivatives at the knots, which are
##' zero at the end knots) and \code{varcov}
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
QGobj <- function(ti, ghat, varcov = NULL) {
    QGlst <- splinetools::QG(ti)
    if (length(ghat) != length(QGlst$knots))
        stop("ghat must have one value for each unique value of ti.\n")
    ghat <- as.vector(ghat)
    ghat2 <- c(0, solve(QGlst$G, t(QGlst$Q) %*% ghat), 0)
    invisible(c(QGlst, list(ghat = ghat, ghat2 = ghat2, varcov = varcov)))
}

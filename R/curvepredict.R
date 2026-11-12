## Predicted curves with standard errors on any grid
##
##' Predicted spline curves, with standard errors, on any grid
##'
##' Evaluates a curve \eqn{g(x) = a(x)^T\theta}, or a derivative of it, at
##' the values \code{x}, with standard errors from the variance matrix of
##' the coefficients.  The result has the form of the \code{pvals}
##' component of \code{predict.asreml}, so it can be used wherever those
##' predictions are, for example to plot a smooth curve with prediction
##' interval bands on a fine grid.
##'
##' This is the way to obtain smooth predicted curves from an \code{spl()}
##' term in \code{asreml}: predict at the data values (the knots) with
##' \code{vcov = TRUE}, and use those predictions as \code{coef} with
##' \code{basis = QG(knots)}.  Predicting with \code{asreml} directly on a
##' fine grid gives the linear interpolation between the data values, not
##' the cubic spline (see \code{\link{splcheck}}).
##'
##' @title Predicted spline curves with standard errors
##' @param coef the coefficients of one curve (a vector, or a one-row
##' matrix)
##' @param basis a \code{\link{splinebasis}} object, or an object that
##' \code{splinebasis} accepts (for example \code{QG(knots)} for a natural
##' cubic spline whose coefficients are its values at the knots)
##' @param x the values at which to predict
##' @param vcov an optional variance matrix of the coefficients
##' @param deriv the order of the derivative (0 for the curve)
##' @param xname the name of the column holding \code{x}
##' @return A data frame with columns \code{xname}, \code{predicted.value}
##' and, if \code{vcov} is given, \code{std.error}.
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @seealso \code{\link{curvevalues}}, \code{\link{curvefeatures}}
##' @examples
##' kn <- c(0, 1, 2.5, 4, 5)
##' g <- c(0, 2, 1, 3, 2)                 # values at the knots
##' p <- curvepredict(g, QG(kn), seq(0, 5, by = 0.5), vcov = diag(5) * 0.1)
##' head(p)
##' @export
##'
curvepredict <- function(coef, basis, x, vcov = NULL, deriv = 0, xname = "x") {
    sb <- .asbasis(basis)
    coef <- .checkcoef(coef, sb)
    if (nrow(coef) != 1) stop("coef must be a single curve.\n")
    A <- .ppbasis(sb, x, deriv)
    out <- data.frame(x = x, predicted.value = as.vector(A %*% coef[1, ]))
    if (!is.null(vcov)) {
        vcov <- as.matrix(vcov)
        if (any(dim(vcov) != sb$ncol)) stop("vcov must be ", sb$ncol, " x ", sb$ncol, ".\n")
        out$std.error <- sqrt(pmax(0, rowSums((A %*% vcov) * A)))
    }
    names(out)[1] <- xname
    out
}

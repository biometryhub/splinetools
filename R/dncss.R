## Construct a mixed model natural cubic smoothing spline derivative
## object
##
##' Construct a mixed model NCSS derivative object
##'
##' This function constructs a NCSS derivative object: the first derivative
##' at \code{tt} of the natural cubic spline with the given knots and
##' values \code{ghat} at the knots, and if \code{ghatvcov} is given its
##' variance matrix.  \code{\link{curvevalues}} with a
##' \code{\link{splinebasis}} of \code{QG(knots)} gives the same values,
##' and derivatives of any order.
##'
##' @title NCSS derivative object
##' @param tt the value(s) to evaluate the derivarive of a NCSS
##' @param knots the knots points used in the fitted NCSS
##' @param ghat the estimated values at the knot points of the fitted NCSS
##' @param ghatvcov the estimated variance-covariance matrix
##' @return A list consisting of
##' \enumerate{
##' \item predicted first derivative values
##' \item the knots used,
##' \item standard errors of the predicted first derivatives if \code{ghatvcov} is not null
##' \item the full variance matrix of the predicted first derivatives if \code{ghatvcov} is not null
##' \item matrices \code{dA} and \code{dV} used to construct the predictions:
##' the derivative is \code{dA \%*\% ghat + dV \%*\% gamma}, where
##' \code{gamma} holds the second derivatives at all the knots (zero at the
##' end knots)
##' }
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @seealso \code{\link{curvevalues}}, \code{\link{curvefeatures}}
##' @export
dncss <- function(tt, knots, ghat, ghatvcov=NULL) {
    knots <- sort(unique(knots))
    QGObject <- splinetools::QG(knots)
    Q <- QGObject$Q
    G <- QGObject$G
    Ginv <- solve(G)
    QT <- t(Q)
    ghat2 <- c(0, Ginv %*% QT %*% ghat, 0)
    nk <- length(knots)
    hi <- diff(knots)
    dA <- dV <- matrix(0, length(tt), nk)
    ## Between knots t_j and t_{j+1}, with a = t - t_j, b = t_{j+1} - t
    ## (Green and Silverman, 1994, section 2.1), the curvature terms are
    ##   gamma_j:     -a b (1 + b/h)/6,   derivative -{(b - a)(1 + b/h) - a b/h}/6
    ##   gamma_{j+1}: -a b (1 + a/h)/6,   derivative -{(b - a)(1 + a/h) + a b/h}/6
    jj <- findInterval(tt, knots, rightmost.closed = TRUE, all.inside = TRUE)
    for (ii in seq_along(tt)) {
        j <- jj[ii]; h <- hi[j]
        a <- tt[ii] - knots[j]; b <- knots[j + 1] - tt[ii]
        dA[ii, j] <- -1/h
        dA[ii, j + 1] <- 1/h
        dV[ii, j] <- -((b - a) * (1 + b/h) - a * b/h)/6
        dV[ii, j + 1] <- -((b - a) * (1 + a/h) + a * b/h)/6
    }
    dghat <- dA %*% ghat + dV %*% ghat2
    dghatse <- c()
    dghatvcov <- c()
    if(!is.null(ghatvcov)) {
        Trans <- dA + dV[, -c(1, nk), drop = FALSE] %*% Ginv %*% QT
        dghatvcov <- Trans %*% ghatvcov %*% t(Trans)
        dghatse <- sqrt(diag(dghatvcov))
    }
    invisible(list(dghat=dghat, knots=knots, dghatse=dghatse, dghatvcov=dghatvcov, dA=dA, dV=dV))
}

## Construct a B-spline object
##
##' Construct a B-spline basis function object
##'
##' This function calculates a matrix of evalautions of B-splines
##' of a specified number of knots and degree
##' @title B-spline basis object
##' @param x the values at which the B-spline matrix will be evaluated
##' @param xl left hand knot point
##' @param xr right hand knot point
##' @param nknots number of equally space knots to be used.  This includes
##' xl and xr
##' @param deg degree (NOT order) of the B-spline functions
##' @param integral a logical that should be set to \code{TRUE} if the area
##' under each B-spline should be calculated.  The default is \code{TRUE}.
##' @param normalise a logical.  If \code{TRUE}, the returned B-splines have
##' area equal to 1.  The default is \code{FALSE}.
##' @return A list consisting of the x values, knots, the degree, the B-spline
##' matrix, the distance between the knots, and if \code{integral = TRUE},
##' the areas of the original B-splines.
##' @author Paul Eilers and Brian Marx.  Modified by
##' Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
bbase <- function(x, xl, xr, nknots, deg, integral = TRUE, normalise = FALSE) {
    ndx <- nknots - 1
    dx <- (xr - xl) / ndx
    knots <- seq(xl - deg * dx, xr + deg * dx, by = dx)
    P <- outer(x, knots, splinetools::tpower, deg)
    n <- dim(P)[2]
    D <- diff(diag(n), diff = deg + 1) / (gamma(deg + 1) * dx ^ deg)
    if (integral) {
        tknots  <- c(rep(xl, deg), seq(xl, xr, by = dx), rep(xr, deg))
        PI <- c()
        dd <- diff(diag(deg+2), diff=deg+1)
        for (ii in (deg+2):length(tknots)) {
            PI  <- c(PI, sum((splinetools::tpower(tknots[ii], knots[(ii-deg-1):ii], deg+1) -
                              splinetools::tpower(tknots[ii-deg-1], knots[(ii-deg-1):ii], deg+1))*dd/(deg+1)))
        }
        Barea <- (-1)^(deg+1) * PI / factorial(deg)/dx^deg
    }
    B <- (-1) ^ (deg + 1) * P %*% t(D)
    if (normalise) B <- sweep(B, 2, Barea, "/")
    results <- list(x = x, x1 = xl, xr = xr, knots = knots, degree = deg, Bs = B,
                    dx = dx, integral = integral, normalise = normalise)
    if (integral) results <- c(results, list(area = Barea))
    invisible(results)
}

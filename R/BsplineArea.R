## Find the area under a set of Bspline basis functions
##
##' Find the area under a set of Bspline basis functions
##'
##' This function calculates the area under a set of B-spline basis functions
##' from lower to upper limits
##' @title Areas under Bspline functions between two specified limits
##' @param x the values at which the B-spline matrix will be evaluated
##' @param xl left hand knot point
##' @param xr right hand knot point
##' @param nknots number of equally space knots to be used.  This includes
##' xl and xr
##' @param deg degree (NOT order) of the B-spline functions
##' @param lower the lower limit of integration for all basis functions
##' @param upper the upper limit of integration for all basis functions
##' @return A vector of areas for each of the basis functions
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
BsplineArea <- function(x, xl, xr, nknots, deg, lower=0, upper=1) {
    ndx <- nknots - 1
    dx <- (xr - xl) / ndx
    knots <- seq(xl - deg * dx, xr + deg * dx, by = dx)
        PI <- c()
        dd <- diff(diag(deg+2), diff=deg+1)
        for (ii in (deg+2):length(knots)) {
            PI  <- c(PI, sum((splinetools::tpower(upper, knots[(ii-deg-1):ii], deg+1) -
                              splinetools::tpower(lower, knots[(ii-deg-1):ii], deg+1))*dd/(deg+1)))
        }
    Barea <- abs((-1)^(deg+1) * PI / factorial(deg))/dx^deg
    Barea[Barea < 1e-10] <- 0
    Barea
}

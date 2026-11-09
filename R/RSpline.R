## Construct a Regression spline object
##
##' Construct a Regression spline object
##'
##' This function constructs a Regression spline object
##' @title Regression spline object
##' @param x the values at which the Regressionspline matrix will be evaluated
##' @param xl left hand knot point
##' @param xr right hand knot point
##' @param nknots number of equally space knots to be used.  This includes
##' xl and xr
##' @param deg degree of the Regression spline basis
##' @param xname the name of the indexing variable for the mbf key
##' @return A list consisting of the unqiue x values, knots, the degree and the P-spline
##' random component design matrix
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
Rspline <- function(x, xl, xr, nknots, deg, xname) {
##### Generate a data frame with x and B-spline Bs matrix
    xs  <- sort(x)
    Rspl <- splinetools::rbase(xs, xl, xr, nknots, deg)
    Rs <- as.data.frame(Rspl$Rs)
    Rs <- cbind.data.frame(xs, Rs)
    names(Rs) <- c(xname, paste(xname, 1:(dim(Rs)[2]-1), sep="."))
    invisible(list(xs=xs, knots=Rspl$knots, degree=deg, Rs=Rs))
}

## Construct a Regression spline basis
##
##' Construct a Regression spline basis function matrix
##'
##' This function calculates a matrix of evalautions of Regression splines
##' of a specified number of knots and degree
##' @title Regression spline basis function matrix
##' @param x the values at which the Regression spline matrix will be evaluated
##' @param xl left hand knot point
##' @param xr right hand knot point
##' @param nknots number of equally space knots to be used.  This includes
##' xl and xr
##' @param deg degree of the Regression spline functions
##' @return A list consisting of the knots, the degree and the Regression spline matrix
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
rbase <- function(x, xl, xr, nknots, deg){
###  of degree deg
    ndx <- nknots-1
    dx <- (xr - xl) / ndx
    knots <- seq(xl, xr, by = dx)
    Rs <- matrix(0, length(x), length(knots))

    for(ii in 1:length(knots)) {
        Rs[, ii]  <- splinetools::tpower(x, knots[ii], deg)
    }
    invisible(list(knots = knots, degree=deg, Rs=Rs))
}

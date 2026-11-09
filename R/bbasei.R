## Construct a B-spline function at an x
##
##' Construct a B-spline function at an x
##'
##' This function constructs a B-spline function
##' at a specific location x
##' @title B-spline constructor
##' @param x the values at which the derivative of the B-spline function
##' will be evaluated
##' @param knots the knots for the B-spline function
##' @param i the index of the B-spline function being evaluated
##' @param deg degree of the B-spline function
##' @return A B-spline function evaluated at x
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
bbasei <- function(x, knots, i, deg){
    nknots <- length(knots)
    dx <- knots[deg+2]-knots[deg+1]
    if(i > nknots-deg-1) return(NULL)
    P <- outer(x, knots[i:(i+deg+1)], splinetools::tpower, deg)
    n <- dim(P)[2]
    D <- diff(diag(n), diff = deg + 1) / (gamma(deg + 1) * dx ^ (deg))
    B <- (-1) ^ (deg + 1) * P %*% t(D)
    B
}

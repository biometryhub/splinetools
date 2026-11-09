##' The truncated power function for B-spline bases and derivatives
##'
##' This function calculates the truncated power function for
##' values of the variate using knot points
##' @title truncated power function
##' @param x the values that the the power function is to be
##' evaluated
##' @param knots the knot point(s) to be used
##' @param deg the power of the function
##' @return the power function evaluated at the x values
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
tpower <- function(x, knots, deg){
### Truncated p-th power function
    (x - knots) ^ deg * (x > knots)
}

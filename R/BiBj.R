## Construct a product of two B-spline functions
##
##' Construct a product of two B-spline functions
##'
##' This function constructs the product of two B-spline functions
##' @title Product of two B-spline functions
##' @param x the values at which the B-spline functions will be evaluated
##' @param deg1 degree of the first B-spline function
##' @param deg2 degree of the second B-spline function
##' @param i the index for the first B-spline function
##' @param j the index for the second B-spline function
##' @param knots1 the knots for the first B-spline function
##' @param knots2 the knots for the second B-spline function
##' @return A B-spline product evaluated at x
##' @export
BiBj <- function(x, deg1, deg2, i, j, knots1, knots2) {
    if(i > length(knots1)) stop(" knots1 of wrong length\n")
    if(j > length(knots2)) stop(" knots2 of wrong length\n")
    Bi <- bbasei(x, knots1, i, deg1)
    Bj <- bbasei(x, knots2, j, deg2)
    Bi*Bj
}

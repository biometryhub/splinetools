## Differencing design matrix for P-splines
##
##' Differencing design matrix for P-splines
##'
##' This function forms the design matrix based on differencing
##' needed for mixed model P-spline
##' @title Differencing matrix for P-splines
##' @param k size of the vector to be differenced
##' @param di order of differencing
##' @return the differencing design matrix required for P-splines
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
DDTDi <- function(k, di=2) {
    D <- t(diff(diag(k), difference=di))
    D %*% solve(t(D) %*% D)
}

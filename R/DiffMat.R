## Differencing matrix for P-splines
##
##' Differencing matrix for P-splines
##'
##' This function forms the matrix based on differencing needed for mixed
##' model P-spline design matrix construction
##' @title Differencing matrix for P-splines
##' @param k size of the vector to be differenced
##' @param di order of differencing
##' @return the differencing matrix required for P-splines
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
DiffMat <- function(k, di=2) {
    diff(diag(k), difference=di)
}

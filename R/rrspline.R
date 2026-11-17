##  P-spline random regression variance matrix
##
##' P-spline random regression variance matrix
##'
##' This function provides the variance matrix and derivatives for a
##' random regression P-spline with order of difference equal to 2.
##' If \code{q} is the number of basis functions being used in the
##' model, two cases are allowed: a random regression spline with
##' full random coefficients (2 x q parameters) and a reduced rank
##' random coefficient model (q + 1 parameters).  Thus the number of
##' elements in \code{kappa} determines which model is to be used.  For a
##' single random linear component (intercept or slope) use
##' \code{\link{r1spline}} directly, on the basis with the other linear
##' column removed.
##'
##' @title P-spline random regression variance matrix
##' @param order the size of the full matrix of basis functions.
##' @param kappa the vector of parameters for the variance matrix.  The length
##' of this vector determines the form of the variance model.
##' @return a list with the variance matrix, \code{G}, and derivatives of
##' \code{G} with respect to the parameters.
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
rrspline <- function(order, kappa)
{
    if(length(kappa) != 2*order & length(kappa) != order+1) stop("\n kappa is not the correct length\n")
    if(length(kappa) == 2*order) {
        G.list <- r2spline(order, kappa)
    }
    else if(length(kappa) == order+1) {
        G.list = r4spline(order, kappa)
    }
    G.list
}

##  P-spline random regression variance matrix
##
##' P-spline random regression variance matrix
##'
##' This function provides the variance matrix and derivatives for a
##' random regression P-spline with order of difference equal to 2, on the
##' full basis \eqn{(1, t, Z)} of \code{\link{rrbasis}}.  If \code{q} is
##' the number of basis functions, two cases are allowed: a random
##' regression spline with full random coefficients (\code{2 q}
##' parameters, \code{\link{r2spline}}) and a reduced rank model in which
##' the intercept and slope are perfectly correlated (\code{q + 1}
##' parameters, \code{\link{r4spline}}).  The number of elements in
##' \code{kappa} determines which model is used.  The reduced rank model
##' includes a zero intercept or a zero slope variance as special cases;
##' these can also be fitted exactly, without the ridge \code{r4spline}
##' needs, with \code{\link{r1spline}} on the basis with that linear
##' column removed.
##'
##' @title P-spline random regression variance matrix
##' @param order the size of the full matrix of basis functions.
##' @param kappa the vector of parameters for the variance matrix.  The length
##' of this vector determines the form of the variance model.
##' @param ridge the relative ridge for the reduced rank model; see
##' \code{\link{r4spline}}.
##' @return a list with the variance matrix, \code{G}, and derivatives of
##' \code{G} with respect to the parameters.
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
rrspline <- function(order, kappa, ridge = 1e-6)
{
    if (length(kappa) == 2 * order) {
        r2spline(order, kappa)
    } else if (length(kappa) == order + 1) {
        r4spline(order, kappa, ridge = ridge)
    } else stop("\n kappa is not the correct length\n")
}

## Variance heterogeneity model function
##
##' Variance heterogeneity model function
##'
##' This function provides the components for own to enable log-linear
##' modelling of a diagonal variance matrix using B-splines.  It requires
##' \code{Bs.vh} to exist in the parent frame.
##' @title Variance model using B-splines
##' @param order the number of levels of the mbf factor defining the variance
##' model
##' @param kappa the initial vector of values for the B-spline coefficients
##' that define the variance model
##' @param Bs the B-spline basis matrix that is equal to \code{Bs.vh} which
##' must exist in parent frame and which is used in fitting the model
##' @return A list consisting of the variance matrix and the derivatiaves
##' of the variance matrix with respect to kappa
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @seealso \code{\link{ownfun}} to bind the extra argument(s) instead of
##' using a fixed global name
##' @export
##'
varhet <- function (order, kappa, Bs = Bs.vh)
{
    p <- dim(Bs)[2]
    lam <- as.vector(Bs %*% matrix(kappa, ncol=1))
    G <- diag(lam)
    dG <- vector(length = p, "list")
    for (ii in 1:p) {
        dG[[ii]] <- diag(Bs[, ii])
    }
    c(list(G), dG)
}

## Diagonal MET beta model
##
##' Diagonal MET beta model
##'
##' This function is used in own for construting the required components
##' for a diagonal MET model using FDA in asreml
##' @title Diagonal MET beta model
##' @param order the number of levels for an mbf object in asreml
##' @param kappa the parameter vector for the diagonal model
##' @param nsites  The number of sites in the experiment that also defines the
##' number of parameters in the diagonal structure
##' @return A list of the variance matrix and the derivative of the
##' variance matrix with respect to kappa
##' @seealso \code{\link{ownfun}} to bind the extra argument(s) instead of
##' using a fixed global name
##' @export
##' @details If the variable \code{mynsites} is a variate in R specifying
##' the number of sites, and \code{kappa <- rep(0.1, mynsites)}, the
##' model term in asreml is
##' \code{own(mbf("wv"), "betadiag", kappa, rep("V", mynsites), rep("P", mynsites))}
##'
betadiag <- function(order, kappa, nsites=mynsites){
    if(length(kappa) != nsites) stop(" incorrect number of parameters for the specified number of sites\n")
    if((order %% nsites) != 0) stop (" mismatch between mbf structure and nsites\n")
    nbasis <-  order/nsites
###
###  Variance-covariance matrix
###
    Gs <- kronecker(diag(kappa), diag(nbasis))
###
### Derivatives of the variance-covariance matrix with respect to each parameter
### in a list
###
    dGs <- vector(length=nsites, "list")
    for (ii in 1:nsites) {
        e.ii <- rep(0, nsites)
        e.ii[ii] <- 1
        dGs[[ii]] <- kronecker(diag(e.ii) , diag(nbasis))
    }
    c(list(Gs),dGs)
}

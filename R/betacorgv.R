## corgv MET beta model
##
##' corgv MET beta model
##'
##' This function is used in own for construting the required components
##' for a corgv MET model using FDA in asreml
##' @title corgv MET beta model
##' @param order the number of levels for an mbf object in asreml
##' @param kappa the parameter vector for the corgv model
##' @param nsites  The number of sites in the experimentm that also the defines the
##' number of parameters in the corgh structure.  It is assigned to \code{mysites} which must be defined outside the \code{asreml} call.
##' @return A list of the variance matrix and the derivative of the
##' variance matrix with respect to kappa
##' @seealso \code{\link{ownfun}} to bind the extra argument(s) instead of
##' using a fixed global name
##' @export
##' @details If the variable \code{mynsites} is a variate in R specifying the number of
##' sites, and \code{kappa <- c(rep(0.1, 1 + mynsites*(mynsites11)/2))}, the model term in
##' asreml is
##' \code{own(mbf("wv"), "betacorgv", kappa, c(rep("R", mynsites*(mynsites-1)/2),
##' rep("V", 1)), c(rep("U", mynsites*(mynsites-1)/2, "P")))}
##'
betacorgv <- function(order, kappa, nsites=mynsites){
    ncorr <- (nsites*(nsites-1)/2)
    npars <- ncorr + 1
    if(length(kappa) != npars) stop(" incorrect number of parameters for the specified number of sites\n")
    if((order %% nsites) != 0) stop (" mismatch between mbf structure and nsites\n")
    nbasis <-  order/nsites
    corrs <- kappa[1:ncorr]
    vars <- kappa[(ncorr+1)]
    if(any(vars < 0)) stop(" negative variance(s) in betacorgh\n")
    corr.mat <- matrix(0, nsites, nsites)
    corr.mat[upper.tri(corr.mat)] <- corrs
    corr.mat <- diag(nsites) + corr.mat + t(corr.mat)
    Gs <- vars * corr.mat
###
###  Variance-covariance matrix
###
    Gs <- kronecker(Gs, diag(nbasis))
###
### Derivatives of the variance-covariance matrix with respect to each parameter
### in a list
###
    dGs <- vector(length=npars, "list")
    kk <- 0
    for (ii in 1:(nsites-1)) {
        e.ii <- rep(0, nsites)
        e.ii[ii] <- 1
        for (jj in (ii+1):nsites) {
            kk <- kk+1
            e.jj <- rep(0, nsites)
            e.jj[jj] <- 1
            dcorr.ij <- sqrt(vars) * t(sqrt(vars) * e.ii %*% t(e.jj))
            dcorr.ij <-  dcorr.ij + t(dcorr.ij)
            dGs[[kk]] <- kronecker(dcorr.ij , diag(nbasis))
        }
    }
    dGs[[ncorr+1]] <- kronecker(corr.mat, diag(nbasis))
    c(list(Gs),dGs)
}

## corgh MET beta model
##
##' corgh MET beta model
##'
##' This function is used in own for constructing the required components
##' for a corgh MET model using FDA in asreml
##' @title corgh MET beta model
##' @param order the number of levels for an mbf object in asreml
##' @param kappa the parameter vector for the corgh model
##' @param nsites  The number of sites in the experimentm that also the defines the
##' number of parameters in the corgh structure.  It is assigned to \code{mynsites}
##' which must be defined outside the \code{asreml} call.
##' @return A list of the variance matrix and the derivative of the
##' variance matrix with respect to kappa
##' @seealso \code{\link{ownfun}} to bind the extra argument(s) instead of
##' using a fixed global name
##' @export
##' @details If the variable \code{mynsites} is a variate in R specifying the number of
##' sites, and \code{kappa <- c(rep(0.1, mynsites*(mynsites+1)/2))}, the model term in
##' asreml is
##' \code{own(mbf("wv"), "betacorgh", kappa, c(rep("R", mynsites*(mynsites-1)/2)),
##' rep("V", mynsites)), c(rep("U", mynsite*(mynsites-1)/2), rep("P", mynsites)))}
##'
betacorgh <- function(order, kappa, nsites=mynsites){
    npars <- (nsites*(nsites+1)/2)
    if(length(kappa) != npars) stop(" incorrect number of parameters for the specified number of sites\n")
    if((order %% nsites) != 0) stop (" mismatch between mbf structure and nsites\n")
    nbasis <-  order/nsites
    ncorr <- (nsites*(nsites-1)/2)
    corrs <- kappa[1:ncorr]
    vars <- kappa[(ncorr+1):npars]
    if(any(vars < 0)) stop(" negative variance(s) in betacorgh\n")
    corr.mat <- matrix(0, nsites, nsites)
    corr.mat[upper.tri(corr.mat)] <- corrs
    corr.mat <- diag(nsites) + corr.mat + t(corr.mat)
    Gs <- sqrt(vars) * t(sqrt(vars) * corr.mat)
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
        v.ii <- diag(e.ii)
        dGs[[ncorr+ii]] <- kronecker(v.ii , diag(nbasis))
        for (jj in (ii+1):nsites) {
            kk <- kk+1
            e.jj <- rep(0, nsites)
            e.jj[jj] <- 1
            dcorr.ij <- sqrt(vars) * t(sqrt(vars) * e.ii %*% t(e.jj))
            dcorr.ij <-  dcorr.ij + t(dcorr.ij)
            dGs[[kk]] <- kronecker(dcorr.ij , diag(nbasis))
        }
    }
    e.ns <- rep(0, nsites)
    e.ns[nsites] <- 1
    v.ns <- diag(e.ns)
    dGs[[ncorr+nsites]] <- kronecker(v.ns , diag(nbasis))
    c(list(Gs),dGs)
}

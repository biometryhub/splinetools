## FAk MET beta model
##
##' Factor Analytic MET beta model
##'
##' This function is used in own for construting the required components
##' for a factor analytic (given the number of factors) MET model using FDA in asreml
##' @title Factor Analytic MET beta model
##' @param order the number of levels for an mbf object in asreml
##' @param kappa the parameter vector for the Factor Analytic model
##' @param nsites  The number of sites in the experimentm that also the defines the
##' number of parameters in the corgh structure.  It is assigned to \code{mysites}
##' which must be defined outside the \code{asreml} call.
##' @param nfac The number of factors to be fitted.  The value \code{n.fac} must be
##' specified in R exactly using that name.
##' @return A list of the variance matrix and the derivative of the
##' variance matrix with respect to kappa
##' @seealso \code{\link{ownfun}} to bind the extra argument(s) instead of
##' using a fixed global name
##' @export
##' @details If the variable \code{mynsites} is a variate in R specifying the number of
##' sites, and \code{kappa <- c(rep(0.1, mynsites*(mynsites+1)/2))}, the model term in
##' asreml is
##' \code{own(mbf("wv"), "betafa", kappa, c(rep("L", mynsites*n.fac), rep("V", mynsites)),
##' c(rep("P", mynsites), fac.con))}
##' where \code{fac.con} defines the constaints for the factor parameters.  For example
##' for an FA(2), \code{fac.con <- c(rep("U", mynsites), "F", rep("U", mynsites-1))}
##'
betafa <- function(order, kappa, nsites=mynsites, nfac = n.fac){
    if(nsites < 3) stop("  Too few sites for an FA model\n")
    max.fac <- floor((2*nsites + 1 - sqrt(8*nsites + 1))/2)
    if(nfac > max.fac) nfac <- max.fac
    npars <- (nfac + 1) *nsites - (nfac*(nfac-1)/2)
    if(length(kappa) != npars) stop(" incorrect number of parameters for the specified number of sites\n")
    if((order %% nsites) != 0) stop (" mismatch between mbf structure and nsites\n")
    nbasis <-  order/nsites
    nlam <- npars-nsites
    lams <- kappa[1:nlam]
    vars <- kappa[(nlam+1):npars]
    if(any(vars < 0)) stop(" negative variance(s) in betafa\n")
    lam.mat <- matrix(lams, nsites, nfac)
##    lam.mat[upper.tri(lam.mat)] <- 0
    Gs <- lam.mat %*% t(lam.mat) + diag(vars)
    print(Gs)
    if(Matrix::rankMatrix(Gs) < nsites) {
        eps <- mean(diag(Gs))/10
        Gs <-  Gs + eps*diag(nsites)
    }
###
###  Variance-covariance matrix
###
    Gs <- kronecker(Gs, diag(nbasis))
###
### Derivatives of the variance-covariance matrix with respect to each parameter
### in a list
###
    dGs <- vector(length=npars, "list")
    for (ii in 1:nsites) {
        e.ii <- rep(0, nsites)
        e.ii[ii] <- 1
        dGs[[nlam+ii]] <- kronecker(e.ii , diag(nbasis))
    }
    kk <- 0
    for (jj in 1:nfac) {
        for(ii in jj:nsites) {
            kk <- kk+1
            e.ii <- rep(0, nsites)
            e.ii[ii] <- 1
            dlam.ij <- matrix(0, nsites, nfac)
            dlam.ij[ii, jj] <- 1
            dlam.ij <-  dlam.ij %*% t(lam.mat)
            dlam.ij <- dlam.ij + t(dlam.ij)
            dGs[[kk]] <- kronecker(dlam.ij , diag(nbasis))
        }
    }
    c(list(Gs),dGs)
}

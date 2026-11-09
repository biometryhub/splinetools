##  reduced rank P-spline random regression variance matrix
##
##' reduced rank P-spline random regression variance matrix
##'
##' This function provides the variance matrix and derivatives for
##' a random regression P-spline where the linear components require a
##' single variance.
##'
##' @title Reduced rank P-spline random regression variance matrix
##' @param order the size of the full matrix of basis functions.
##' @param kappa the vector of parameters for the variance matrix.
##' These are in the order of the conditional
##' regression parameters, the variance, and the smoothing parameter.
##' @return a list with the variance matrix, \code{G}, and derivatives of
##' \code{G} with respect to the parameters.
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
r1spline <- function(order, kappa) {
    order1 <- order-1
    Lub  <- var.cond <- diag(order1)
    beta <- matrix(kappa[2:(order1-1)], ncol=1)
    Lub[2:(order1-1), 1] <- beta
    sigrr <- kappa[order1]
    var.cond <- diag(c(sigrr, rep(kappa[order+1], order-2)))
    G <- Lub %*% var.cond %*% t(Lub) ## + 0.001*diag(order)
    dG <- vector("list", length=order)
    kk <- 1
####################  beta
    for (ii in 1:(order-2)) {
        kk <- kk+1
        eii <- matrix(0, order-2, 1)
        eii[ii, 1] <- 1
        tmp.2 <- eii %*% t(beta)
        dG[[kk]] <- sigrr * rbind(cbind(0, t(eii)), cbind(eii, tmp.2 + t(tmp.2)))
    }
###################  sigrr
    kk <- kk+1
    dG[[kk]] <- rbind(cbind(1, beta), cbind(t(beta), diag(order-2)))
##################   lambda
    kk <- kk+1
    dG[[kk]] <- diag(c(0,0, rep(1, order-2)))
    c(list(G), dG)
}

##  reduced rank P-spline random regression variance matrix
##
##' reduced rank P-spline random regression variance matrix
##'
##' This function provides the variance matrix and derivatives for
##' a random regression P-spline where the linear components require a
##' reduced rank formulation.
##'
##' The reduced rank variance matrix is singular by construction, and
##' \code{asreml} requires a positive definite variance structure, so a
##' small constant, \code{0.001} times the identity, is added to it.  This
##' does not affect the derivatives.
##'
##' @title Reduced rank P-spline random regression variance matrix
##' @param order the size of the full matrix of basis functions.
##' @param kappa the vector of parameters for the variance matrix.
##' These are in the order of the reduced rank \code{k}, block conditional
##' regression parameters, the slope variance, and the smoothing parameter.
##' @return a list with the variance matrix, \code{G}, and derivatives of
##' \code{G} with respect to the parameters.
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
r4spline <- function(order, kappa) {
    order1 <- order-1
    Lub  <- var.cond <- diag(order1)
    kb <- matrix(c(kappa[1], 1), 2, 1)
    Kb <- matrix(0, order, order1)
    Kb[1:2, 1] <- kb
    Kb[3:order, 2:order1] <- diag(order-2)
    beta <- matrix(kappa[2:(order1)], ncol=1)
    Lub[2:(order1), 1] <- beta
    sig22 <- kappa[order]
    betakb <- beta %*% t(kb)
    Bs22 <- beta * sig22
    var.cond <- diag(c(sig22, rep(kappa[order+1], order-2)))
    dG <- vector("list", length=order+1)
    ## singular by construction; a small ridge makes it positive definite
    ## for asreml (as in the version used to fit the paper's model 6)
    G <- Kb %*% Lub %*% var.cond %*% t(Lub) %*% t(Kb) + 0.001*diag(order)
    kk <- 1
####################  k
    dKb  <- rbind(cbind(t(kb), t(beta)), matrix(0, order1, order))
    dG[[kk]] <- sig22 *(dKb + t(dKb))
####################  beta
    for (ii in 1:(order-2)) {
        kk <- kk+1
        eii <- matrix(0, order-2, 1)
        eii[ii, 1] <- 1
        tmp.1 <- eii %*% t(kb)
        tmp.2 <- eii %*% t(beta)
        dG[[kk]] <- sig22 * rbind(cbind(matrix(0, 2, 2), t(tmp.1)), cbind(tmp.1, tmp.2 + t(tmp.2)))
    }
###################  sig22
    kk <- kk+1
    tmp.3 <- kb %*% t(beta)
    dG[[kk]] <- rbind(cbind(kb %*% t(kb), tmp.3), cbind(t(tmp.3), beta %*% t(beta)))
##################   lambda
    if(length(kappa) == order + 1) {
        kk <- kk+1
        dG[[kk]] <- diag(c(0,0, rep(1, order-2)))
    }
    c(list(G), dG)
}

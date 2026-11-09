##  P-spline random regression variance matrix
##
##' P-spline random regression variance matrix
##'
##' This function provides the variance matrix and derivatives for
##' a random regression P-spline with order of difference equal to 2.
##'
##' @title P-spline random regression variance matrix
##' @param order the size of the full matrix of basis functions.
##' @param kappa the vector of parameters for the variance matrix.
##' These are in the order of the block conditional regression parameters,
##' the parameters of a modified Cholesky decomposition of the random regression
##' variance matrix, and the smoothing parameter(s).
##' @return a list with the variance matrix, \code{G}, and derivatives of
##' \code{G} with respect to the parameters.
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
r2spline <- function(order, kappa)
{
    Lut  <- var.cond <- diag(order)
    Lut[3:order, 1:2] <- kappa[1:(2*(order-2))]
    Bsr <-Lut[3:order, 1:2]
    Lrr <- var.rr <- diag(2)
    Lrr[2,1] <- kappa[2*order-3]
    diag(var.rr) <- kappa[c(2*order-2, 2*order-1)]
    LD <- Lrr %*% var.rr
    BL  <- Bsr %*% Lrr
    Grr <- LD %*% t(Lrr)
    BG <- Bsr %*% Grr
    var.cond[1:2,1:2]  <- Grr
    diag(var.cond[3:order,3:order]) <- rep(kappa[2*order], order-2)
    G <- Lut %*% var.cond %*% t(Lut)
    dG <- vector("list", length = 2*order)
    kk <- 0
####################  B_ut
    for (jj in 1:2) {
        for (ii in 1:(order-2)) {
            kk <- kk+1
            eii <- matrix(0, order-2, 1)
            eii[ii, 1] <- 1
            tmp.1 <- eii %*% Grr[jj, ]
            tmp.2 <- eii %*% t(BG)[jj, ]
            dG[[kk]] <- rbind(cbind(matrix(0, 2, 2), t(tmp.1)), cbind(tmp.1, tmp.2 + t(tmp.2)))
        }
    }
###################  l_ij
    kk <- kk+1
    tmp.3 <- matrix(c(0, LD[1,1], LD[1,1], 2*LD[2,1]), 2, 2)
    tmp.4 <- Bsr %*% tmp.3
    ## tmp.3 = d G_rr / d l21 is already symmetric, so dLij is the whole
    ## derivative of G (adding its transpose would double it)
    dLij <- rbind(cbind(tmp.3, t(tmp.4)), cbind(tmp.4, tmp.4 %*% t(Bsr)))
    dG[[kk]] <- dLij
###################  d_jj
    for (jj in 1:2) {
        kk <- kk+1
        Lejj <- matrix(Lrr[, jj], 2, 1)
        BLejj <- matrix(BL[, jj], order-2, 1)
        tmp.5 <- BLejj %*% t(Lejj)
        dG[[kk]] <- rbind(cbind(Lejj %*% t(Lejj), t(tmp.5)), cbind(tmp.5, BLejj %*% t(BLejj)))
    }
###################  lambda
    kk <- kk+1
    dG[[kk]] <- diag(c(0,0, rep(1, order-2)))
    c(list(G), dG)
}

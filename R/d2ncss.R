## The second derivative of a NCSS at a specific t
##
##' Construct the second derivative of a NCSS
##'
##' This function constructs a NCSS second derivative
##'
##' @title NCSS second derivative
##' @param tt the value to evaluate the derivarive of a NCSS
##' @param knots the knots points used in the fitted NCSS
##' @param ghat the estimated values at the knot points of the fitted NCSS
##' @return The value of the second derivative at the specified value
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
d2ncss <- function(tt, knots, ghat) {
    if(length(tt) > 1) stop(" This function calculates the second derivative for a single value\n")
    knots <- sort(unique(knots))
    QGObject <- splinetools::QG(knots)
    Q <- QGObject$Q
    G <- QGObject$G
    Ginv <- solve(G)
    QT <- t(Q)
    ghat2 <- c(0, Ginv %*% QT %*% ghat,0)
    nk <- length(knots)
    hi <- diff(knots)
    d2V <- matrix(0, 1, nk)
    jj <- (1:length(knots))[knots - tt > 0][1]-1
    if(!any(knots - tt > 0)) {
        jj <- length(knots)-1
    }
    d2ghat <- ((tt-knots[jj])*ghat2[jj+1] + (knots[jj+1]-tt)*ghat2[jj])/hi[jj]
    d2ghat
}

## Construct a mixed model natural cubic smoothing spline derivative
## object
##
##' Construct a mixed model NCSS derivative object
##'
##' This function constructs a NCSS derivative object
##'
##' @title NCSS derivative object
##' @param tt the value(s) to evaluate the derivarive of a NCSS
##' @param knots the knots points used in the fitted NCSS
##' @param ghat the estimated values at the knot points of the fitted NCSS
##' @param ghatvcov the estimated variance-covariance matrix
##' @return A list consisting of
##' \enumerate{
##' \item predicted first derivative values
##' \item the knots used,
##' \item standard errors of the predicted first derivatives if \code{ghatvcov} is not null
##' \item the full variance matrix of the predicted first derivatives if \code{ghatvcov} is not null
##' \item matrices \code{dA} and \code{dV} used to construct the predictions
##' }
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
dncss <- function(tt, knots, ghat, ghatvcov=NULL) {
    knots <- sort(unique(knots))
    QGObject <- splinetools::QG(knots)
    Q <- QGObject$Q
    G <- QGObject$G
    Ginv <- solve(G)
    QT <- t(Q)
    ghat2 <- c(0, Ginv %*% QT %*% ghat,0)
    nk <- length(knots)
    hi <- diff(knots)
    dA <- dV <- matrix(0, length(tt), nk)
    ## Derivatives with respect to tt of the V matrix entries
    fViijj <- function(tt, kjj, kjj1, hjj) {
        -(kjj1-tt)*(tt-kjj)*(1+(tt-kjj)/hjj)/6
    }
    dViijj <- Deriv::Deriv(fViijj, "tt")
    fViijj1 <- function(tt, kjj, kjj1, hjj) {
        -(kjj1-tt)*(tt-kjj)*(1+(kjj1-tt)/hjj)/6
    }
    dViijj1 <- Deriv::Deriv(fViijj1, "tt")
    for (ii in 1:length(tt)) {
        ##            print(ii)
##            print(xx - xs[ii] > 0)
        jj <- (1:length(knots))[knots - tt[ii] > 0][1]-1
        if(!any(knots - tt[ii] > 0)) jj <- length(knots)-1
##            print(jj)
##            print(xx[jj])
##            print(xs[ii])
        dA[ii, jj] <- -1/hi[jj]
        dA[ii, jj+1] <- 1/hi[jj]
        dV[ii, jj] <- dViijj(tt[ii], knots[jj], knots[jj+1], hi[jj])
        dV[ii, jj+1] <- dViijj1(tt[ii], knots[jj], knots[jj+1], hi[jj])
    }
##    dV <- dV[,-c(1, nk)]

    dghat <- dA %*% ghat + dV %*% ghat2
    dghatse <- c()
    dghatvcov <- c()
    if(!is.null(ghatvcov)) {
        Trans <- dA + dV %*% Ginv %*% QT
        dghatvcov <- Trans %*% ghatvcov %*% t(Trans)
        dghatse <- sqrt(diag(dghatvcov))
    }
    invisible(list(dghat=dghat, knots=knots, dghatse=dghatse, dghatvcov=dghatvcov, dA=dA, dV=dV))
}

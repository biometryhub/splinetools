## Q and G matrices for a NCSS
##
##' Construct the Q and G matrices of a NCSS
##'
##' This function constructs \code{Q} and \code{G} matrices for a NCSS
##'
##' @title QG function for NCSS
##' @param ti a vector of values, the unique values of which will be the knots
##' @return a list with the knots, the differences between successive knots,
##' and the \code{Q} and \code{G} matrices
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
QG <- function(ti) {
    ##
    ## Q and R for splines
    ##
    ## Silverman and Green (1993), chapter 2
    ##
    ti <- sort(unique(ti))
    hi <- diff(ti)
    nknots <- length(ti)
    Q <- matrix(0,nknots,nknots-1)
    for(j in 2:(nknots-1)){
        Q[j-1,j] <- 1/hi[j-1]
        Q[j,j] <- - (1/hi[j-1]) - (1/hi[j])
        Q[j+1,j] <- 1/hi[j]
    }
    Q<-Q[,-1]

    G <- matrix(0, nknots, nknots)
    for(j in 2:(nknots-1)){
        G[j,j+1] <- hi[j]/6
        G[j+1,j] <- hi[j]/6
        G[j,j] <- (hi[j-1] + hi[j])/3
    }
    G <- G[-c(1, nknots), -c(1, nknots)]
    invisible(list(knots=ti, hi=hi, Q=Q, G=G))
}


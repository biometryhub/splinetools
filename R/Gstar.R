## G star matrix for an adaptive NCSS
##
##' Construct the G star matrix of an adaptive NCSS
##'
##' This function constructs \code{G.star} matrix for an adaptive NCSS.
##' It is the \code{G} matrix of \code{\link{QG}} with each knot spacing
##' \eqn{h_i} replaced by \eqn{\lambda_i h_i}, so that it equals \code{G}
##' when all the \eqn{\lambda_i} are 1.
##'
##' @title Gstar function for an adaptive NCSS
##' @param ti a vector of values, the unique values of which will be the knots
##' @param lambda a vector of parameters for the adaptive parameters, one
##' for each interval between successive knots
##' @return the \code{G.star} matrix, of size (number of knots - 2).
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
Gstar <- function(ti, lambda) {
    ti <- sort(unique(ti))
    hi <- diff(ti)
    if(length(lambda) != length(hi)) stop("lambda is not the correct length.\n")
    nknots <- length(ti)
    G.star <- matrix(0, nknots, nknots)
    for(jj in 2:(nknots-1)){
        G.star[jj,jj+1] <- G.star[jj+1,jj] <- lambda[jj]*hi[jj]/6
        G.star[jj,jj] <- (lambda[jj-1]*hi[jj-1] + lambda[jj]*hi[jj])/3
    }
    G.star <- G.star[-c(1, nknots), -c(1, nknots)]
    G.star
}

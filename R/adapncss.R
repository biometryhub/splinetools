## Adaptive NCSS function
##
##' Adaptive NCSS function
##'
##' This function is used in own for constructing the required components
##' for adaptive NCSS models in asreml
##' @title Adaptive NCSS
##' @param order the number of levels for an mbf object in asreml
##' @param kappa the parameter vector for the adaptive NCSS
##' @param QGobj an argument specifying a QG object found using the \code{QG}
##' function in \code{splinetools}.  This is assigned to myQG AND THIS NAME
##' MUST BE USED when the QG object is created externally to this function.
##' If \code{QGobj} has a component \code{Bs}, the smoothing parameters for
##' the knot intervals are modelled as \code{Bs \%*\% kappa}; \code{Bs} must
##' then have one row per knot interval (\code{order + 1} rows) and one
##' column per element of \code{kappa}.
##' @return A list of the variance matrix and the derivative of the
##' variance matrix with respect to kappa
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @seealso \code{\link{ownfun}} to bind the extra argument(s) instead of
##' using a fixed global name
##' @export
##'
adapncss <- function(order, kappa, QGobj = myQG) {
    pp <- length(kappa)
    hi <- QGobj$hi
    ti <- QGobj$knots
    GG <- QGobj$G
    dG.star <- vector(length=pp, "list")
    if(is.null(QGobj$Bs)) {
        if(pp != order+1) stop("parameter vector not of the correct size.\n")
        G.star <- Gstar(ti, kappa)
        if(dim(G.star)[1] != order) stop("There is a mis-match between times and order.\n")
        dG.star[[1]] <- matrix(0, order, order)
        dG.star[[1]][1,1] <- hi[1]/3
        for (ii in 2:(pp-1)){
            dG.star[[ii]] <- matrix(0, order, order)
            dG.star[[ii]][ii-1, ii-1] <- hi[ii]/3
            dG.star[[ii]][ii-1,ii] <- dG.star[[ii]][ii,ii-1] <- hi[ii]/6
            dG.star[[ii]][ii, ii] <- hi[ii]/3
        }
        dG.star[[pp]] <- matrix(0, order, order)
        dG.star[[pp]][pp-1,pp-1] <- hi[pp]/3
    }
    else {
        Bs <- QGobj$Bs
        if(dim(Bs)[2] != pp) stop("parameter vector not of the correct size.\n")
           lambda <- Bs %*% kappa
           dlambda <- Bs
           qq <- dim(Bs)[1]
           if(qq != order+1) stop("QGobj$Bs must have one row per knot interval (order + 1 rows).\n")
           G.star <- Gstar(ti, lambda)
           ## Row ii of Bs is interval ii; G.star is order x order (= qq-1)
           for (jj in 1:pp) {
               dG.star[[jj]] <- matrix(0, order, order)
               for (ii in 2:(qq-1)) {
                   dG.star[[jj]][ii-1, ii-1] <- (dlambda[ii-1, jj]*hi[ii-1] + dlambda[ii, jj]*hi[ii])/3
                   dG.star[[jj]][ii-1, ii] <- dG.star[[jj]][ii, ii-1] <- dlambda[ii, jj]*hi[ii]/6
               }
               dG.star[[jj]][qq-1, qq-1] <- (dlambda[qq-1, jj]*hi[qq-1] + dlambda[qq, jj]*hi[qq])/3
           }
    }
    Gi.star  <- solve(G.star)
    Gmat <- GG %*% Gi.star %*% GG
    dGmat <-lapply(dG.star, function(el, GG, Gi.star)
        -GG %*% Gi.star %*% el %*% Gi.star %*% GG, GG=GG, Gi.star=Gi.star)
    c(list(Gmat), dGmat)
}

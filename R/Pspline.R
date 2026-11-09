## Construct a mixed model P-spline random component object
##
##' Construct a mixed model P-spline random component object
##'
##' This function uses B-splines and a difference penalty to construct
##' a P-spline object for the random component of the mixed model
##' formulation of a P-spline
##' @title Pspline random component object
##' @param x the values at which the B-spline matrix will be evaluated
##' @param xl left hand knot point
##' @param xr right hand knot point
##' @param nknots number of equally space knots to be used.  This includes
##' xl and xr
##' @param deg degree of the B-spline functions
##' @param order the order of differencing in the penalty
##' @param xname the name of the indexing variable for the mbf key
##' @param method a string, either "EilersMarx" or any other string, and in the latter case,
##' the method of Boer (2023) Statistical Modelling, is used to construct a P-spline object
##' @param integral a logical.  If \code{TRUE}, the area under each B-spline
##' is returned.  The default is \code{TRUE}.
##' @param normalise a logical.  If \code{TRUE}, the returned B-splines have
##' area equal to 1.  The default is \code{FALSE}.
##' @return A list consisting of the unique x values, the knots, the degree of the B-spline
##' basis, the order of differencing for the P-spline penalty, the B-spline matrix used,
##' the differencing component of the P-spline random component and the P-spline
##' random component design matrix with an indexing column for merging
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
Pspline <- function(x, xl, xr, nknots, deg, order, xname, method = "EilersMarx",
                    integral = TRUE, normalise = FALSE) {
    xx  <- sort(x)
    Bspl <- splinetools::bbase(xx, xl, xr, nknots, deg, integral = integral, normalise = normalise)
    Bs <- Bspl$Bs
    qq <- dim(Bs)[2]
    Xx <- matrix(rep(1, qq), qq, 1)
    if(order > 1) Xx <- cbind(Xx, stats::poly(1:qq, order-1))
    Xx  <- qr.Q(qr(Xx))
    Xx[, 1] <- -Xx[, 1]
    Xs  <- Bs %*% Xx
    Xs <- as.data.frame(Xs)
    Xs  <- cbind.data.frame(xx, Xs)
    names(Xs) <- c(xname, paste(xname, 1:dim(Xx)[2], sep="."))
    DD <- diff(diag(qq), differences=order)
    if(method == "EilersMarx") {
        Delta <- t(DD) %*% solve(DD %*% t(DD))
        Zs <- Bs %*% Delta
        Zs <- as.data.frame(Zs)
        Zs <- cbind.data.frame(xx, Zs)
        names(Zs) <- c(xname, paste(xname, 1:dim(DD)[1], sep="."))
        results <- list(xx=xx, xname=xname, nknots=nknots, knots=Bspl$knots, dx = Bspl$dx, degree=Bspl$degree, order=order, Bs=Bs, La = Xx, Delta = Delta, Xs = Xs, Zs = Zs, method=method, integral = integral, normalise = normalise)
    }
    else {
############  Martin Boer formulation  k=order
        method <- "Boer"
        if(order > 1) xs <- xl + (1:order - 1)*(xr-xl)/(order-1)
        else xs = (xl+xr)/2
        Bspl.star <- splinetools::bbase(xs, xl, xr, nknots, deg)
        Bs.star <- Bspl.star$Bs
        Penalty  <- t(DD) %*% DD + t(Bs.star) %*% Bs.star
        Bs <- as.data.frame(Bs)
        Bs <- cbind.data.frame(xx, Bs)
        names(Bs) <- c(xname, paste(xname, 1:(dim(Bs)[2]-1), sep="."))
        results <- list(xx=xx, xname=xname, nknots=nknots, knots=Bspl$knots, dx = Bspl$dx, degree=Bspl$degree, order=order, Xs = Xs, Bs = Bs, Penalty=Penalty, xs=xs, DD=DD, Bs.star = Bs.star, method=method, integral = integral, normalise = normalise)
    }
    if (integral)
        results <- c(results, list(area = Bspl$area))
    invisible(results)
}

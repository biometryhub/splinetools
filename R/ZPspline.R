## Construct a mixed model ZP-spline random component object
##
##' Construct a mixed model P-spline random component object
##'
##' This function uses B-splines and a difference penalty to construct
##' a ZP-spline object for the random component of the mixed model
##' formulation of a ZP-spline
##' @title ZPspline random component object
##' @param x the values at which the ZB-spline matrix will be evaluated
##' @param xl left hand knot point
##' @param xr right hand knot point
##' @param nknots number of equally space knots to be used.  This includes
##' xl and xr
##' @param deg degree of the B-spline functions
##' @param order the order of differencing in the penalty
##' @param xname the name of the indexing variable for the mbf key
##' @return A list consisting of the unique x values, the knots, the degree
##' of the ZB-spline basis, the order of differencing for the ZP-spline
##' penalty, the ZB-spline matrix used, the differencing component of the
##' ZP-spline random component and the ZP-spline fixed and
##' random components design matrix with an indexing column for merging
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
ZPspline <- function(x, xl, xr, nknots, deg, order, xname) {
##### Generate a data frame with x and P-spline Z matrix
    xs  <- sort(x)
    ZBspl <- splinetools::ZBspline(x, xl, xr, nknots, deg, xname)
    ZBs <- as.matrix(ZBspl$Zs[, -1])
    qq <- dim(ZBs)[2]
    Xx <- matrix(rep(1, qq), qq, 1)
    if(order > 1) Xx <- cbind(Xx, stats::poly(1:qq, order-1))
    La  <- qr.Q(qr(Xx))
    La[, 1] <- -La[, 1]
    D2 <- diff(diag(qq), differences=order)
    Delta <- t(D2) %*% solve(D2 %*% t(D2))
    Xs  <- ZBs %*% La
    Xs <- as.data.frame(Xs)
    Xs  <- cbind.data.frame(xs, Xs)
    names(Xs) <- c(xname, paste(xname, 1:dim(La)[2], sep="."))
    Zs <- ZBs %*% Delta
    Zs <- as.data.frame(Zs)
    Zs <- cbind.data.frame(xs, Zs)
    names(Zs) <- c(xname, paste(xname, 1:dim(D2)[1], sep="."))
    invisible(list(xs=xs, xname=xname, knots=ZBspl$knots, degree=ZBspl$degree, order=order, ZBs=ZBs, La = La, Delta = Delta, Xs = Xs, Zs = Zs))
}

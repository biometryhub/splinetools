## Construct a ZB-spline object
##
##' Construct a ZB-spline object
##'
##' This function constructs a ZB-spline object which is the derivative of
##' a B-spline of degree one higher than the resulting ZBspline. The
##' construction ensures that the integral of each ZBspline is zero as required.
##' @title ZB-spline object
##' @param x the values at which the ZB-spline matrix will be evaluated
##' @param xl left hand knot point
##' @param xr right hand knot point
##' @param nknots number of equally space internal knots to be used.  This
##' includes xl and xr
##' @param deg degree of the ZB-spline functions
##' @param xname the name of the indexing variable for the mbf key
##' @return A list consisting of the knots, the degree and the ZB-spline
##' data frame
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
ZBspline <- function(x, xl, xr, nknots, deg, xname) {
##### Generate a data frame with x and a ZBspline matrix
    xs <- sort(x)
    Bspl.obj <- splinetools::bbase(xs, xl, xr, nknots, deg+1, integral=TRUE, normalise=TRUE)
    Bs <- Bspl.obj$Bs
    Zs  <- Bs %*% (- t(splinetools::DiffMat(dim(Bs)[2], di=1)))
    Zs <- cbind.data.frame(xs, Zs)
    names(Zs) <- c(xname, paste(xname, 1:(dim(Zs)[2]-1), sep="."))
    invisible(list(Bspl.obj=Bspl.obj, knots=Bspl.obj$knots, degree=deg, Zs=Zs))
}

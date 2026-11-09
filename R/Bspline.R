## Construct a B-spline object
##
##' Construct a B-spline object: standard or derivative
##'
##' This function constructs a B-spline object
##' @title B-spline object
##' @param x the values at which the B-spline matrix will be evaluated
##' @param xl left hand knot point
##' @param xr right hand knot point
##' @param nknots number of equally space internal knots to be used.  This
##' includes xl and xr
##' @param deg degree of the base B-spline functions
##' @param xname the name of the indexing variable for the mbf key
##' @param deriv order of the derivative.  The default is \code{deriv=0}.
##' @param integral a logical.  If \code{TRUE}, the area under each B-spline
##' is returned.  The default is \code{TRUE}.
##' @param normalise a logical.  If \code{TRUE}, the returned B-splines have
##' area equal to 1.  The default is \code{FALSE}.
##' @return A list consisting of the x values, left and right hand internal
##' knots, full set of knots, the degree, the B-spline
##' data frame, the order of the derivative, if the area under each B-spline
##' has been calculated (integral), whether the integral of
##' the B-splines is equal to 1 (normalise) and the areas under each B-spline
##' (before any possible normalisation).  If \code{deriv} is non-zero, the
##' B-spline basis matrix for the derivatiave is given in \code{dBs} and the
##' degree of the B-spline derivative is given in \code{ddegree}.
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
Bspline <-
    function (x, xl=min(x), xr=max(x), nknots=unique(x), deg=3, xname="xx",
              deriv = 0, integral = TRUE, normalise = FALSE)
{
    xx <- sort(x)
    Bspl <- splinetools::bbase(xx, xl, xr, nknots, deg - deriv,
        integral = integral, normalise = normalise)
    Bs <- Bspl$Bs
    if (deriv > 0) {
        dBs <- Bs %*% splinetools::DiffMat(dim(Bs)[2]+deriv, di = deriv)/Bspl$dx^deriv
        dBs <- cbind.data.frame(xx, dBs)
        names(dBs) <- c(xname, paste(xname, 1:(dim(dBs)[2] -
            1), sep = "."))
    }
    Bs <- cbind.data.frame(xx, Bs)
    names(Bs) <- c(xname, paste(xname, 1:(dim(Bs)[2] - 1), sep = "."))
    results <- list(x = x, xl = xl, xr = xr, nknots=nknots, knots = Bspl$knots, degree = deg,
        Bs = Bs, dx = Bspl$dx, deriv = deriv, integral = integral, normalise = normalise)
    if (deriv > 0)
        results <- c(results, list(dBs = dBs, ddegree = deg -
            deriv))
    if (integral)
        results <- c(results, list(area = Bspl$area))
    class(results) <- "Bspline"
    invisible(results)
}

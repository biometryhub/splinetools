## Find the derivative and or prediction of a NCSS for specific times
##
##' Find the derivative and or prediction of a NCSS for specific times
##'
##' This function is used for finding the maximum of a NCSS and the
##' associated time.  To find the maximum and time to maximum of an NCSS, a
##' call to uniroot (a and b are the end-points of the interval to be
##' searched,  b > a) is required using
##' uniroot(ncssmax, c(a, b), tt.init, QGObject, root=TRUE)
##' and this will return the time at which the maximum occurs.
##' Running ncssmax with the time and \code{root=FALSE} will give the maximum
##' in component \code{gt}.  Component \code{dt}, the derivative at that time,
##' should have value zero.  This provides a check that it is a turning point.
##' @title Maximum and time to maximum for a NCSS
##' @param tt0 starting value for the time
##' @param QGObject a list with components knot points (\code{ti}),
##' predicted values (\code{ghat})and second derivatives (\code{ghat2})
##' @param root a logical.  If \code{TRUE}, the derivatives for each value in
##' \code{tt0} is returned, otherwise, predicted values are also returned.
##' @return Either the derivative if root is \code{TRUE}, or a list of three
##' components, the time, value of the curve at the time, and the derivative
##' at the time (should be zero).
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
ncssmax <- function(tt0, QGObject, root=TRUE) {
    tknots <- QGObject$knots
    if(length(t) == 1) tt <- list(tt0)
    else tt <- as.list(tt0)
    where.LR <- splinetools::LeftRight(tt, tknots)
    h <- unlist(lapply(where.LR, function(el)
        el["tR"] - el["iL"]))
    gL <- unlist(lapply(where.LR, function(el, QGObject) {
        QGObject$ghat[el["iL"]]}, QGObject))
    gR <- unlist(lapply(where.LR, function(el, QGObject) {
        QGObject$ghat[el["iR"]]}, QGObject))
    d2L <- unlist(lapply(where.LR, function(el, QGObject) {
        QGObject$ghat2[el["iL"]]}, QGObject))
    d2R <- unlist(lapply(where.LR, function(el, QGObject) {
        QGObject$ghat2[el["iL"]]}, QGObject))
    dt <- (gR-gL)/h - ((tR-t)*((1+(t-tL)/h)*d2R + (1+(tr-t)/h)*d2L))/6 +
        ((t-tL)*((1+(t-tL)/h)*d2R + (1+(tr-t)/h)*d2L))/6 -
        ((t-tL)*(tR-t)*((1+1/h)*d2R + (1-1/h)*d2L))/6
    if(root) {
        return(dt)
    }
    else {
        gt <- ((t-tL)*gR + (tR-t)*gL)/h - ((t-tL)*(tR-t)*((1+(t-tL)/h)*d2R +
                                                          (1+(tr-t)/h)*d2L))/6
        return(data.frame(t=t, gt=gt, dt=dt))
    }
}

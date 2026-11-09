##
## Calculate Area under a NCSS curve
##
##' Calculate Area under a NCSS curve
##'
##' This function calculates the area under a natural cubic smoothing
##' spline (NCSS) between its first and last knots.  If \eqn{g_i} are the
##' fitted values and \eqn{\gamma_i} the second derivatives at the knots
##' \eqn{t_i}, with \eqn{h_i = t_{i+1} - t_i}, the area is exactly
##' \deqn{\sum_i h_i (g_i + g_{i+1})/2 - \sum_i h_i^3 (\gamma_i + \gamma_{i+1})/24.}
##' Since the \eqn{\gamma_i} are linear in the \eqn{g_i}, the area is a
##' linear function of the fitted values, and if a variance matrix for
##' them is supplied a standard error is also returned.
##'
##' @title Area under a NCSS
##' @param QGobject An object found using the \code{\link{QGobj}} function
##' @return The area under the NCSS, or if \code{QGobject} contains a
##' variance matrix \code{varcov}, a list with the area and its standard
##' error \code{se}.
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
area.ncss <- function(QGobject) {
    hi <- QGobject$hi
    nknots <- length(hi) + 1
    ## weights of g (trapezoidal part) and of the second derivatives
    aT <- c(hi, 0) + c(0, hi)
    bT <- c(hi^3, 0) + c(0, hi^3)
    ## gamma = [0; G^{-1} Q^T; 0] g, so the area is Tmat %*% g
    Gamma <- rbind(0, solve(QGobject$G, t(QGobject$Q)), 0)
    Tmat <- matrix(aT/2, 1, nknots) - matrix(bT, 1, nknots) %*% Gamma / 24
    Area <- sum(Tmat * QGobject$ghat)
    results <- Area
    if (!is.null(QGobject$varcov)) {
        SE.Area <- sqrt(as.numeric(Tmat %*% QGobject$varcov %*% t(Tmat)))
        results <- list(Area = Area, se = SE.Area)
    }
    results
}

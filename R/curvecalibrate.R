## Calibration (inverse prediction) for spline curves
##
##' Calibration: where a spline curve, or its derivative, takes a given value
##'
##' For each curve \eqn{g(x) = a(x)^T\theta} finds every \eqn{x} at which
##' \eqn{g^{(d)}(x) = y_0}, for example the time at which a growth curve
##' reaches a given size (\code{deriv = 0}) or at which the growth rate
##' falls to a given level (\code{deriv = 1}), and an interval for each
##' solution by inverting a prediction interval (Verbyla et al., 1999,
##' section 4.4):
##' \deqn{\{x : (y_0 - \hat g^{(d)}(x))^2 \le \chi^2_{1, 1-\alpha}\,
##'   (\sigma_0^2 + a^{(d)}(x)^T V a^{(d)}(x))\},}
##' where \eqn{V} is the (prediction error) variance matrix of
##' \eqn{\hat\theta} and \eqn{\sigma_0^2} (\code{var0}) the variance of
##' \eqn{y_0}: zero when \eqn{y_0} is a fixed target, or the residual
##' variance when \eqn{y_0} is a new observation, as in classical
##' calibration.  Davidian and Giltinan (1995) found inverting a prediction
##' interval the best approach for calibration in nonlinear mixed models.
##'
##' The curves are piecewise polynomial, so both the solutions and the end
##' points of the intervals are found exactly, as polynomial roots on each
##' interval between knots, for splines of any degree.  The interval can be
##' asymmetric, and can reach an end of the range (\code{x.open}) when the
##' curve is nearly flat.  If a curve takes the value \eqn{y_0} more than
##' once (\code{n.sol > 1}) the calibration is ambiguous and each solution
##' is reported; the interval about each is the part of the whole set
##' containing it.  The location of an extremum of \eqn{g^{(r)}} is the
##' special case \code{deriv = r + 1}, \code{y0 = 0}, \code{var0 = 0}, which
##' \code{\link{curvefeatures}} uses.
##'
##' @title Calibration (inverse prediction) for spline curves
##' @inheritParams curvefeatures
##' @param y0 the value(s) of \eqn{g^{(d)}} to calibrate
##' @param var0 the variance of \code{y0}: 0 for a fixed target, or for a
##' new observation its variance (for example the residual variance at
##' that point); a scalar or one value per element of \code{y0}
##' @param deriv the order \eqn{d} of the derivative (0 for the curve)
##' @return A data frame with one row per curve, value of \code{y0} and
##' solution: \code{curve}, \code{y0}, \code{x} (the solution, \code{NA} if
##' there is none), \code{slope} (\eqn{g^{(d+1)}} at \code{x}),
##' \code{n.sol} (the number of solutions for that curve and \code{y0}),
##' and if \code{vcov} is given \code{x.lwr}, \code{x.upr}, \code{x.open}
##' and \code{se.x} (the delta method standard error, for comparison).
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @references
##' Davidian, M. and Giltinan, D. M. (1995) \emph{Nonlinear Models for
##' Repeated Measurement Data}. Chapman and Hall, London.
##'
##' Verbyla, A. P., Cullis, B. R., Kenward, M. G. and Welham, S. J. (1999)
##' The analysis of designed experiments and longitudinal data by using
##' smoothing splines (with discussion). \emph{Journal of the Royal
##' Statistical Society, Series C}, \strong{48}, 269--311.
##' @seealso \code{\link{curvefeatures}}, \code{\link{curvepredict}}
##' @examples
##' x <- seq(0, 1, length = 21)
##' Ps <- Pspline(x, 0, 1, nknots = 6, deg = 3, order = 2, xname = "x")
##' th <- rbind(a = c(0, 2, 1, -1, 0.5, 0, -0.5, 0.2))
##' ## where does the curve reach 1, and its slope fall to 1?
##' curvecalibrate(th, Ps, y0 = 1, vcov = diag(8) * 0.01)
##' curvecalibrate(th, Ps, y0 = 1, vcov = diag(8) * 0.01, deriv = 1)
##' @export
##'
curvecalibrate <- function(coef, basis, y0, vcov = NULL, var0 = 0, deriv = 0,
                           lower = NULL, upper = NULL, level = 0.95) {
    sb <- .asbasis(basis)
    coef <- .checkcoef(coef, sb)
    lims <- .limits(sb, lower, upper)
    if (deriv >= sb$degree) stop("deriv must be less than the degree of the basis.\n")
    var0 <- rep(var0, length.out = length(y0))
    if (any(var0 < 0)) stop("var0 must be non-negative.\n")
    q <- sb$ncol; n <- nrow(coef)
    Vi <- NULL
    if (!is.null(vcov)) {
        vcov <- as.matrix(vcov)
        if (nrow(vcov) == q && n > 1) {
            Vi <- function(i) vcov
        } else {
            if (nrow(vcov) != q * n)
                stop("vcov must have ", q * n, " rows (rows of coef times basis functions), or ", q, ".\n")
            Vi <- function(i) { idx <- (i - 1) * q + seq_len(q); vcov[idx, idx, drop = FALSE] }
        }
    }
    z <- sqrt(stats::qchisq(level, 1))
    rows <- list()
    for (i in seq_len(n)) {
        th <- coef[i, ]
        V <- if (is.null(Vi)) NULL else Vi(i)
        for (k in seq_along(y0)) {
            xs <- .solve1(th, sb, deriv, y0[k], lims[1], lims[2])
            if (length(xs) == 0) {
                r <- data.frame(curve = rownames(coef)[i], y0 = y0[k], x = NA_real_,
                                slope = NA_real_, n.sol = 0L)
                if (!is.null(V)) { r$x.lwr <- NA_real_; r$x.upr <- NA_real_
                                   r$x.open <- NA; r$se.x <- NA_real_ }
                rows[[length(rows) + 1]] <- r
                next
            }
            slope <- as.vector(.ppbasis(sb, xs, deriv + 1) %*% th)
            r <- data.frame(curve = rownames(coef)[i], y0 = y0[k], x = xs, slope = slope,
                            n.sol = length(xs))
            if (!is.null(V)) {
                iv <- t(vapply(xs, function(x0)
                    .invset(th, V, sb, deriv, y0[k], var0[k], x0, z, lims[1], lims[2]),
                    numeric(4)))
                r$x.lwr <- iv[, "lwr"]; r$x.upr <- iv[, "upr"]; r$x.open <- as.logical(iv[, "open"])
                ad <- .ppbasis(sb, xs, deriv)
                r$se.x <- sqrt(pmax(0, var0[k] + rowSums((ad %*% V) * ad))) / abs(slope)
            }
            rows[[length(rows) + 1]] <- r
        }
    }
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    out
}

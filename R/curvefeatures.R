## Features of fitted spline curves: extrema, maximum rate, and their
## locations, with standard errors.
##
## Every curve handled here is g(x) = a(x)^T theta where a(x) is a
## piecewise polynomial basis (B-splines, or the mixed model form
## [1, x, B(x) Delta] of a P-spline, or a combination of these).  On each
## piece between breakpoints g is a polynomial, so its turning points, and
## those of its derivatives, are found exactly from polynomial roots.

## Spline basis for curve features
##
##' Spline basis for curve features
##'
##' Forms a basis object for \code{\link{curvevalues}},
##' \code{\link{curveextrema}}, \code{\link{curvefeatures}} and
##' \code{\link{curvearea}} from one or more spline objects.  A
##' \code{\link{Pspline}} object (Eilers--Marx method) gives, by default,
##' the random regression basis \eqn{[1, x, Z(x)]} of \code{\link{rrbasis}};
##' with \code{type = "bspline"}, or for a \code{\link{Bspline}} object, the
##' B-spline basis itself is used.
##'
##' An \code{\link{ncss}} or \code{\link{QG}} object gives the natural
##' cubic spline with those knots, parametrised by its values at the knots:
##' the coefficients of a curve are its values at the knots, which
##' determine the spline everywhere (Green and Silverman, 1994, section
##' 2.1).  For a fitted NCSS (from \code{ncss} and \code{mbf}, or a
##' full-rank \code{spl()} term in \code{asreml}, whose knots are the
##' distinct values of the variable) the coefficients are therefore the
##' predicted values at the knots, for example from \code{\link{predcoef}}
##' with \code{basis} the identity.  See \code{\link{splcheck}} for the
##' limitations of \code{spl()}.
##'
##' When several objects are given the basis is the union of their bases,
##' for example the variety curves of a random regression model plus a
##' B-spline trend with different knots.  Columns that are linear
##' combinations of earlier columns (for example the constant and linear
##' functions, which every cubic B-spline basis contains) are dropped, so
##' the basis has full column rank; \code{keep} records which columns are
##' retained.  The breakpoints are the union of the knots of all the
##' objects.
##'
##' @title Spline basis for curve features
##' @param ... one or more \code{\link{Pspline}}, \code{\link{Bspline}},
##' \code{\link{ncss}} or \code{\link{QG}} objects
##' @param type \code{"auto"} (the random regression form for a
##' \code{Pspline} object, the B-spline basis for a \code{Bspline} object,
##' the natural cubic spline for an \code{ncss} or \code{QG} object),
##' \code{"rr"}, \code{"bspline"} or \code{"ncss"}; recycled over the
##' objects
##' @return An object of class \code{splinebasis}: a list with the basis
##' function \code{fun}, the breakpoints \code{breaks}, the polynomial
##' \code{degree}, the \code{range} over which the basis is defined, the
##' number of columns \code{ncol}, the retained columns \code{keep} and,
##' for internal use, the polynomial coefficients on each piece.
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @seealso \code{\link{curvefeatures}}
##' @examples
##' x <- seq(0, 1, length = 21)
##' Ps <- Pspline(x, 0, 1, nknots = 6, deg = 3, order = 2, xname = "x")
##' sb <- splinebasis(Ps)
##' sb$ncol      # 1, x and the 6 columns of Z(x)
##' @export
##'
splinebasis <- function(..., type = "auto") {
    objs <- list(...)
    if (length(objs) == 0) stop("no spline objects given.\n")
    type <- rep(type, length.out = length(objs))
    comps <- lapply(seq_along(objs), function(i) .sbcomponent(objs[[i]], type[i]))
    lo <- max(vapply(comps, function(cc) cc$range[1], numeric(1)))
    hi <- min(vapply(comps, function(cc) cc$range[2], numeric(1)))
    if (hi <= lo) stop("the spline objects do not overlap.\n")
    brk <- sort(unique(unlist(lapply(comps, function(cc) cc$breaks))))
    brk <- .uniqtol(c(lo, brk[brk > lo & brk < hi], hi), hi - lo)
    deg <- max(vapply(comps, function(cc) cc$degree, numeric(1)))
    fun0 <- function(x) do.call(cbind, lapply(comps, function(cc) cc$fun(x)))
    keep <- NULL
    if (length(comps) > 1) {
        ## drop linearly dependent columns (pivoted QR on enough points to
        ## determine every piece)
        xg <- unlist(lapply(seq_len(length(brk) - 1), function(j)
            seq(brk[j], brk[j + 1], length = deg + 3)))
        A <- fun0(xg)
        qa <- qr(A, tol = 1e-9)
        keep <- sort(qa$pivot[seq_len(qa$rank)])
    }
    fun <- if (is.null(keep)) fun0 else function(x) fun0(x)[, keep, drop = FALSE]
    sb <- list(fun = fun, breaks = brk, degree = deg, range = c(lo, hi),
               ncol = ncol(fun(lo)), keep = keep)
    sb$pp <- .ppform(sb)
    class(sb) <- "splinebasis"
    sb
}

##' @export
print.splinebasis <- function(x, ...) {
    cat("Spline basis: degree", x$degree, "with", x$ncol, "columns on [",
        x$range[1], ",", x$range[2], "] and", length(x$breaks) - 2,
        "interior breakpoints\n")
    if (!is.null(x$keep)) cat("Columns kept from the combined bases:",
                              paste(x$keep, collapse = " "), "\n")
    invisible(x)
}

## Internal: natural cubic spline basis in the value parametrisation.
## Column j of W(x) is the natural cubic spline with knots t that is 1 at
## t_j and 0 at the other knots, so g(x) = W(x) g, g the values at the
## knots.  Between knots (Green and Silverman, 1994, section 2.1)
##   g(x) = {(x - t_i) g_{i+1} + (t_{i+1} - x) g_i}/h_i
##          - (x - t_i)(t_{i+1} - x)/6 * {(1 + (x - t_i)/h_i) gamma_{i+1}
##                                        + (1 + (t_{i+1} - x)/h_i) gamma_i}
## with gamma = G^{-1} Q'g at the interior knots and 0 at the end knots.
.ncssW <- function(x, knots) {
    qg <- splinetools::QG(knots)
    t <- qg$knots; h <- qg$hi; nk <- length(t)
    Gam <- rbind(0, solve(qg$G, t(qg$Q)), 0)            # nk x nk: gamma = Gam g
    i <- findInterval(x, t, rightmost.closed = TRUE, all.inside = TRUE)
    W <- matrix(0, length(x), nk)
    a <- x - t[i]; b <- t[i + 1] - x; hh <- h[i]
    idx <- cbind(seq_along(x), i); idx1 <- cbind(seq_along(x), i + 1)
    W[idx] <- b / hh
    W[idx1] <- W[idx1] + a / hh
    ci <- -a * b * (1 + b / hh) / 6                     # multiplies gamma_i
    ci1 <- -a * b * (1 + a / hh) / 6                    # multiplies gamma_{i+1}
    W + ci * Gam[i, , drop = FALSE] + ci1 * Gam[i + 1, , drop = FALSE]
}

## Internal: one component of a basis
.sbcomponent <- function(obj, type) {
    is.ncss <- !is.null(obj$QGobj) || (!is.null(obj$Q) && !is.null(obj$G) && !is.null(obj$knots))
    if (is.ncss || type == "ncss") {
        if (!is.ncss) stop("type 'ncss' needs an ncss or QG object.\n")
        kn <- if (!is.null(obj$QGobj)) obj$QGobj$knots else obj$knots
        kn <- sort(unique(kn))
        return(list(fun = function(x) .ncssW(x, kn), breaks = kn, degree = 3,
                    range = range(kn)))
    }
    is.ps <- !is.null(obj$Delta)
    if (type == "auto") type <- if (is.ps) "rr" else "bspline"
    deg <- obj$degree
    if (is.null(deg) || is.null(obj$knots) || is.null(obj$nknots))
        stop("each object must be a Pspline or Bspline object.\n")
    xl <- obj$knots[deg + 1]
    xr <- obj$knots[deg + obj$nknots]
    brk <- obj$knots[(deg + 1):(deg + obj$nknots)]
    if (type == "rr") {
        if (!is.ps) stop("type 'rr' needs a Pspline object using the EilersMarx method.\n")
        fun <- function(x) .rrA(obj, x)
    } else if (type == "bspline") {
        nrm <- isTRUE(obj$normalise)
        fun <- function(x) as.matrix(splinetools::bbase(x, xl, xr, obj$nknots, deg,
                                                         integral = FALSE,
                                                         normalise = nrm)$Bs)
    } else stop("type must be 'auto', 'rr' or 'bspline'.\n")
    list(fun = fun, breaks = brk, degree = deg, range = c(xl, xr))
}

## Internal: unique values up to a tolerance relative to a scale
.uniqtol <- function(x, scale, tol = 1e-10) {
    x <- sort(x)
    if (length(x) < 2) return(x)
    x[c(TRUE, diff(x) > tol * scale)]
}

## Internal: polynomial coefficients of every basis column on each piece,
## in the local variable u = (x - m) / h, m and h the centre and half
## width of the piece.  Returns a list with centres, half widths and a list
## of (degree + 1) x ncol coefficient matrices.
.ppform <- function(sb) {
    d <- sb$degree
    brk <- sb$breaks
    u <- if (d == 0) 0 else cos(pi * (0:d) / d)
    Vu <- outer(u, 0:d, "^")
    a <- brk[-length(brk)]; b <- brk[-1]
    m <- (a + b) / 2; h <- (b - a) / 2
    C <- lapply(seq_along(m), function(j) solve(Vu, sb$fun(m[j] + h[j] * u)))
    list(m = m, h = h, C = C, degree = d)
}

## Internal: the r-th derivative (with respect to u) of sum c_k u^k, as a
## coefficient vector (or matrix, by rows) of lower degree
.pderiv <- function(C, r) {
    C <- as.matrix(C)
    d <- nrow(C) - 1
    if (r == 0) return(C)
    if (r > d) return(matrix(0, 1, ncol(C)))
    k <- r:d
    fac <- vapply(k, function(kk) prod((kk - r + 1):kk), numeric(1))
    C[k + 1, , drop = FALSE] * fac
}

## Internal: which piece each x lies in (side = "right" puts a breakpoint in
## the piece to its right, except at the upper end)
.piece <- function(pp, x, side = "right") {
    brk <- c(pp$m - pp$h, pp$m[length(pp$m)] + pp$h[length(pp$h)])
    np <- length(pp$m)
    j <- findInterval(x, brk, rightmost.closed = TRUE, left.open = (side == "left"))
    pmin(pmax(j, 1), np)
}

## Internal: basis derivatives of order r at x (rows) for all columns
.ppbasis <- function(sb, x, r = 0, side = "right") {
    pp <- sb$pp
    j <- .piece(pp, x, side)
    out <- matrix(0, length(x), sb$ncol)
    for (jj in unique(j)) {
        idx <- which(j == jj)
        D <- .pderiv(pp$C[[jj]], r)
        u <- (x[idx] - pp$m[jj]) / pp$h[jj]
        out[idx, ] <- outer(u, 0:(nrow(D) - 1), "^") %*% D / pp$h[jj]^r
    }
    out
}

## Internal: coerce the basis argument
.asbasis <- function(basis) {
    if (inherits(basis, "splinebasis")) basis else splinebasis(basis)
}

## Curves and derivatives from a spline basis
##
##' Curves and their derivatives from a spline basis
##'
##' Evaluates \eqn{g(x) = a(x)^T\theta}, or a derivative of it, for each row
##' of a matrix of coefficients.  Derivatives of any order are exact, since
##' the basis is piecewise polynomial.
##'
##' @title Curves and derivatives from a spline basis
##' @param coef a matrix of coefficients, one row per curve and one column
##' for each column of the basis
##' @param basis a \code{\link{splinebasis}} object, or a
##' \code{\link{Pspline}} or \code{\link{Bspline}} object (converted with
##' \code{splinebasis})
##' @param x the values at which to evaluate the curves
##' @param deriv the order of the derivative (0 for the curves)
##' @return A matrix with one row per curve and one column per value of
##' \code{x}.
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
curvevalues <- function(coef, basis, x, deriv = 0) {
    sb <- .asbasis(basis)
    coef <- .checkcoef(coef, sb)
    out <- coef %*% t(.ppbasis(sb, x, deriv))
    dimnames(out) <- list(rownames(coef), x)
    out
}

.checkcoef <- function(coef, sb) {
    coef <- as.matrix(coef)
    if (ncol(coef) != sb$ncol && nrow(coef) == sb$ncol && ncol(coef) == 1)
        coef <- t(coef)
    if (ncol(coef) != sb$ncol)
        stop("coef must have ", sb$ncol, " columns, one for each basis function.\n")
    if (is.null(rownames(coef))) rownames(coef) <- seq_len(nrow(coef))
    coef
}

## Internal: all local maxima and minima of g^(r) on [lower, upper] for one
## coefficient vector.  Returns a data frame (possibly with no rows).
.extrema1 <- function(theta, sb, r, lower, upper) {
    pp <- sb$pp
    np <- length(pp$m)
    a <- pp$m - pp$h; b <- pp$m + pp$h
    scale <- upper - lower
    cand <- c(lower, upper, sb$breaks[sb$breaks > lower & sb$breaks < upper])
    for (j in which(b > lower & a < upper)) {
        cj <- .pderiv(pp$C[[j]] %*% theta, r + 1)[, 1]   # g^(r+1) in u
        mx <- max(abs(cj))
        if (mx == 0) next
        cj[abs(cj) < 1e-12 * mx] <- 0
        nz <- which(cj != 0)
        dd <- max(nz) - 1                               # its degree
        if (dd < 1) next
        rt <- polyroot(cj[1:(dd + 1)])
        rt <- Re(rt[abs(Im(rt)) < 1e-7 * pmax(1, Mod(rt))])
        rt <- rt[rt >= -1 - 1e-9 & rt <= 1 + 1e-9]
        tt <- pp$m[j] + pp$h[j] * pmin(pmax(rt, -1), 1)
        cand <- c(cand, tt[tt > lower & tt < upper])
    }
    cand <- .uniqtol(cand, scale, 1e-9)
    n <- length(cand)
    ## g^(r+1) is of one sign between consecutive candidates
    mid <- (cand[-1] + cand[-n]) / 2
    dmid <- as.vector(.ppbasis(sb, mid, r + 1) %*% theta)
    tol <- 1e-10 * max(1, max(abs(dmid)))
    s <- sign(dmid) * (abs(dmid) > tol)
    before <- c(NA, s); after <- c(s, NA)
    type <- rep(NA_character_, n)
    type[1] <- if (after[1] < 0) "max" else if (after[1] > 0) "min" else NA
    type[n] <- if (before[n] > 0) "max" else if (before[n] < 0) "min" else NA
    if (n > 2) for (i in 2:(n - 1)) {
        if (before[i] > 0 && after[i] < 0) type[i] <- "max"
        if (before[i] < 0 && after[i] > 0) type[i] <- "min"
    }
    ok <- !is.na(type)
    tt <- cand[ok]
    if (!any(ok)) return(data.frame(type = character(0), x = numeric(0),
                                    value = numeric(0), boundary = logical(0),
                                    kink = logical(0)))
    val <- as.vector(.ppbasis(sb, tt, r) %*% theta)
    ## a kink: the derivative of g^(r) jumps at a breakpoint without passing
    ## through zero
    dl <- as.vector(.ppbasis(sb, tt, r + 1, side = "left") %*% theta)
    dr <- as.vector(.ppbasis(sb, tt, r + 1, side = "right") %*% theta)
    kink <- abs(dl - dr) > 1e-8 * max(1, abs(dl), abs(dr)) & pmin(abs(dl), abs(dr)) > tol
    bnd <- tt <= lower + 1e-12 * scale | tt >= upper - 1e-12 * scale
    data.frame(type = type[ok], x = tt, value = val, boundary = bnd,
               kink = kink & !bnd)
}

## All local extrema of curves
##
##' Local maxima and minima of spline curves or their derivatives
##'
##' Finds every local maximum and minimum of each curve
##' \eqn{g(x) = a(x)^T\theta} (\code{deriv = 0}), or of its derivative
##' (\code{deriv = 1}, giving the maximum and minimum rates of change),
##' between \code{lower} and \code{upper}.  On each piece between
##' breakpoints the derivative of \eqn{g} is a polynomial, so its roots, and
##' hence the turning points, are found exactly.  Curves with several modes
##' therefore give several maxima.  The end points are included when they
##' are local extrema (\code{boundary = TRUE}).
##'
##' @title Local extrema of spline curves
##' @inheritParams curvevalues
##' @param deriv 0 for extrema of the curves, 1 for extrema of their first
##' derivatives
##' @param lower,upper the range to search; by default the range of the
##' basis
##' @return A data frame with one row per extremum: \code{curve} (the row
##' name of \code{coef}), \code{type} (\code{"max"} or \code{"min"}),
##' \code{x}, \code{value} (of the curve, or of its derivative),
##' \code{boundary} (an end point of the range) and \code{kink} (at a
##' breakpoint where the next derivative jumps, so the extremum is a corner,
##' which can happen for derivatives of order \code{degree - 1} or more).
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @seealso \code{\link{curvefeatures}}
##' @examples
##' x <- seq(0, 1, length = 21)
##' Ps <- Pspline(x, 0, 1, nknots = 6, deg = 3, order = 2, xname = "x")
##' th <- rbind(a = c(0, 1, 2, -1, 3, 0, -2, 1), b = c(1, 0, -1, 2, 0, 1, 2, -3))
##' curveextrema(th, Ps)
##' curveextrema(th, Ps, deriv = 1)
##' @export
##'
curveextrema <- function(coef, basis, deriv = 0, lower = NULL, upper = NULL) {
    sb <- .asbasis(basis)
    coef <- .checkcoef(coef, sb)
    lims <- .limits(sb, lower, upper)
    if (deriv >= sb$degree) stop("deriv must be less than the degree of the basis.\n")
    out <- lapply(seq_len(nrow(coef)), function(i) {
        e <- .extrema1(coef[i, ], sb, deriv, lims[1], lims[2])
        if (nrow(e) == 0) return(NULL)
        cbind(curve = rownames(coef)[i], e)
    })
    out <- do.call(rbind, out)
    rownames(out) <- NULL
    out
}

.limits <- function(sb, lower, upper) {
    if (is.null(lower)) lower <- sb$range[1]
    if (is.null(upper)) upper <- sb$range[2]
    if (upper <= lower) stop("upper must be greater than lower.\n")
    if (lower < sb$range[1] - 1e-12 || upper > sb$range[2] + 1e-12)
        stop("lower and upper must lie within the range of the basis (",
             sb$range[1], ", ", sb$range[2], ").\n")
    c(lower, upper)
}

## Internal: inverted prediction interval (Verbyla et al., 1999, section
## 4.4).  The set of x at which g^(d)(x) is consistent with the value y0,
##   f(x) = (y0 - a^(d)(x)' theta)^2 - z^2 {var0 + a^(d)(x)' V a^(d)(x)} <= 0,
## where var0 is the variance of y0 (0 for a fixed target).  On each piece
## f is a polynomial, so the boundaries are exact roots.  Returns the
## connected component containing x0, the number of parts of the whole set,
## and whether the component reaches an end of the range.  The location of
## an extremum of g^(r) is the case d = r + 1, y0 = 0, var0 = 0 (a Fieller
## interval for cubic splines).
.invset <- function(theta, V, sb, d, y0, var0, x0, z, lower, upper) {
    pp <- sb$pp
    a <- pp$m - pp$h; b <- pp$m + pp$h
    scale <- upper - lower
    cand <- c(lower, upper, sb$breaks[sb$breaks > lower & sb$breaks < upper])
    pconv <- function(p, s) {          # product of two coefficient vectors
        out <- numeric(length(p) + length(s) - 1)
        for (i in seq_along(p)) out[i:(i + length(s) - 1)] <- out[i:(i + length(s) - 1)] + p[i] * s
        out
    }
    for (j in which(b > lower & a < upper)) {
        D <- .pderiv(pp$C[[j]], d) / pp$h[j]^d      # rows: powers of u
        p <- as.vector(D %*% theta)
        p[1] <- p[1] - y0
        M <- D %*% V %*% t(D)
        M[1, 1] <- M[1, 1] + var0
        k <- nrow(D)
        f <- pconv(p, p)
        for (i1 in 1:k) for (i2 in 1:k) f[i1 + i2 - 1] <- f[i1 + i2 - 1] - z^2 * M[i1, i2]
        mx <- max(abs(f))
        if (mx == 0) next
        f[abs(f) < 1e-12 * mx] <- 0
        nz <- which(f != 0)
        dd <- max(nz) - 1
        if (dd < 1) next
        rt <- polyroot(f[1:(dd + 1)])
        rt <- Re(rt[abs(Im(rt)) < 1e-7 * pmax(1, Mod(rt))])
        rt <- rt[rt >= -1 - 1e-9 & rt <= 1 + 1e-9]
        tt <- pp$m[j] + pp$h[j] * pmin(pmax(rt, -1), 1)
        cand <- c(cand, tt[tt > lower & tt < upper])
    }
    cand <- .uniqtol(c(cand, x0), scale, 1e-9)
    n <- length(cand)
    mid <- (cand[-1] + cand[-n]) / 2
    A1 <- .ppbasis(sb, mid, d)
    fm <- (as.vector(A1 %*% theta) - y0)^2 - z^2 * (var0 + rowSums((A1 %*% V) * A1))
    inside <- fm <= 0                                 # segment i is [cand[i], cand[i+1]]
    if (!any(inside)) return(c(lwr = NA, upr = NA, parts = 0, open = NA))
    ## segments touching x0
    i0 <- which(abs(cand - x0) <= 1e-9 * scale)[1]
    segs <- c(if (i0 > 1) i0 - 1, if (i0 < n) i0)
    segs <- segs[inside[segs]]
    if (length(segs) == 0) return(c(lwr = x0, upr = x0, parts = NA, open = FALSE))
    lo <- min(segs); hi <- max(segs)
    while (lo > 1 && inside[lo - 1]) lo <- lo - 1
    while (hi < n - 1 && inside[hi + 1]) hi <- hi + 1
    parts <- sum(diff(c(FALSE, inside)) == 1)
    lwr <- cand[lo]; upr <- cand[hi + 1]
    c(lwr = lwr, upr = upr, parts = parts,
      open = (lwr <= lower + 1e-9 * scale) || (upr >= upper - 1e-9 * scale))
}

## Internal: location of an extremum of g^(r) (Fieller-type interval)
.fieller1 <- function(theta, V, sb, r, x0, z, lower, upper)
    .invset(theta, V, sb, r + 1, 0, 0, x0, z, lower, upper)

## Internal: all x in [lower, upper] with g^(d)(x) = y0, exactly
.solve1 <- function(theta, sb, d, y0, lower, upper) {
    pp <- sb$pp
    a <- pp$m - pp$h; b <- pp$m + pp$h
    out <- numeric(0)
    for (j in which(b > lower & a < upper)) {
        p <- as.vector(.pderiv(pp$C[[j]], d) %*% theta) / pp$h[j]^d
        p[1] <- p[1] - y0
        mx <- max(abs(p))
        if (mx == 0) next                          # identically equal: skip
        p[abs(p) < 1e-12 * mx] <- 0
        nz <- which(p != 0)
        dd <- max(nz) - 1
        if (dd < 1) next
        rt <- polyroot(p[1:(dd + 1)])
        rt <- Re(rt[abs(Im(rt)) < 1e-7 * pmax(1, Mod(rt))])
        rt <- rt[rt >= -1 - 1e-9 & rt <= 1 + 1e-9]
        tt <- pp$m[j] + pp$h[j] * pmin(pmax(rt, -1), 1)
        out <- c(out, tt[tt >= lower & tt <= upper])
    }
    .uniqtol(out, upper - lower, 1e-9)
}

## Internal: global feature of one curve (value, location, and the rows of
## the extrema table it came from)
.global1 <- function(theta, sb, r, sense, lower, upper) {
    e <- .extrema1(theta, sb, r, lower, upper)
    e <- e[e$type == sense, , drop = FALSE]
    if (nrow(e) == 0) return(NULL)
    k <- if (sense == "max") which.max(e$value) else which.min(e$value)
    list(e = e, k = k)
}

## Features of curves with standard errors
##
##' Features of spline curves, with standard errors
##'
##' For each curve \eqn{g(x) = a(x)^T\theta} finds a feature and where it
##' occurs: the maximum or minimum of the curve, or the maximum or minimum
##' rate of change (the extrema of \eqn{g'}).  The global extremum over
##' \code{lower} to \code{upper} is reported; \code{\link{curveextrema}}
##' gives all the local ones.
##'
##' If the variance matrix of the coefficients is given, intervals and
##' standard errors are found by the delta method (with a Fieller interval
##' for the location) or by simulation.  Intervals are usually more useful
##' than standard errors here, because the uncertainty in the location is
##' often asymmetric.
##'
##' \emph{Fieller interval for the location.}  At an interior extremum of
##' \eqn{g^{(r)}}, \eqn{g^{(r+1)}(x^*) = 0}.  For each fixed \eqn{x},
##' \eqn{g^{(r+1)}(x) = a^{(r+1)}(x)^T\theta} is linear in \eqn{\theta}, so
##' the set of \eqn{x} at which \eqn{H_0: g^{(r+1)}(x) = 0} is not rejected,
##' \deqn{\{x : (a^{(r+1)}(x)^T\hat\theta)^2 \le z^2\,
##'   a^{(r+1)}(x)^T V a^{(r+1)}(x)\},}
##' is a confidence set for \eqn{x^*}, for a spline of any degree
##' \eqn{p}.  It is valid because \eqn{a^{(r+1)}(x)^T\hat\theta} is normal
##' for each fixed \eqn{x}, and on each interval between knots the
##' inequality is polynomial (of degree \eqn{2(p - r - 1)} in \eqn{x}), so
##' its end points are found exactly.  For the maximum rate of a cubic
##' spline (\eqn{p = 3}), \eqn{g''} is continuous and piecewise linear,
##' interpolating the second derivatives \eqn{\gamma_j = g''(\kappa_j)} at
##' the knots, which are linear in \eqn{\theta}; if \eqn{g''} changes sign
##' from positive to negative between \eqn{\kappa_j} and
##' \eqn{\kappa_{j+1}}, then
##' \eqn{x^* = \kappa_j + h_j\gamma_j/(\gamma_j - \gamma_{j+1})} with
##' \eqn{h_j = \kappa_{j+1} - \kappa_j}, a ratio of two linear functions of
##' \eqn{\theta}, and within that interval the set is Fieller's interval.
##' For higher degrees (for example quintic splines, often used when
##' derivatives are of interest) \eqn{x^*} is a root of a polynomial with
##' no closed form, and the set is a generalised Fieller interval.  It is
##' the inverted prediction interval used for calibration by Verbyla et
##' al. (1999, section 4.4), with target value 0 for \eqn{g^{(r+1)}};
##' \code{\link{curvecalibrate}} gives it for any target value and
##' derivative.
##' The interval can be asymmetric about \eqn{x^*}, and can reach an end of
##' the range (\code{x.open}).  The whole set also contains neighbourhoods
##' of the other turning points of \eqn{g^{(r)}} (where \eqn{g^{(r+1)}} is
##' also zero), so only the part containing \eqn{x^*} is reported; whether
##' another peak could be the highest is better judged by simulation
##' (\code{p.mode}).  Its
##' boundaries are found exactly, since the inequality is polynomial on
##' each piece.  The interval for the value is the Wald interval.
##'
##' \emph{Delta method.}  For an interior maximum of \eqn{g} at \eqn{x^*},
##' \eqn{g'(x^*) = 0}, so the value \eqn{g(x^*)} has gradient \eqn{a(x^*)}
##' with respect to \eqn{\theta} (the location does not contribute), and
##' implicit differentiation of \eqn{g'(x^*) = 0} gives the gradient of the
##' location, \eqn{-a'(x^*)/g''(x^*)}.  For rates the same holds one
##' derivative higher.  When the extremum is at an end point (for example
##' the maximum of an increasing curve) its location is fixed, and its
##' standard error is reported as \code{NA}; the same applies at a corner
##' (\code{kink}).  When \eqn{g''(x^*)} is near zero (a flat peak), the
##' location is poorly determined and its standard error is large.
##'
##' \emph{Simulation.}  Coefficients are drawn from
##' \eqn{N(\hat\theta, V)} for each curve, the feature is found for each
##' draw, and the standard deviations and quantiles of the draws are
##' reported.  This is more reliable than the delta method when a curve has
##' two or more peaks of similar height, so that which one is the highest
##' can change from draw to draw.  \code{p.mode} is the proportion of draws
##' in which the feature is nearest to the same local extremum as in the
##' fitted curve; the attribute \code{"modes"} gives this proportion for
##' every local extremum.
##'
##' For random effects (for example variety curves from \code{asreml}),
##' \code{vcov} should be the prediction error variance matrix from
##' \code{predict(..., vcov = TRUE)}, as for \code{\link{rrarea}}; the
##' intervals are then prediction intervals.
##'
##' @title Features of spline curves with standard errors
##' @inheritParams curvevalues
##' @param vcov an optional variance matrix of the coefficients, with rows
##' and columns in the order of the rows of \code{coef}, then the basis
##' functions within each row; a single \code{ncol(coef)} square matrix is
##' used for every curve
##' @param feature one of \code{"max"}, \code{"min"}, \code{"maxrate"},
##' \code{"minrate"}
##' @param lower,upper the range to search; by default the range of the
##' basis
##' @param method \code{"delta"} or \code{"simulate"}
##' @param nsim the number of draws for \code{method = "simulate"}
##' @param level the coverage of the intervals
##' @param seed an optional random number seed for the simulation
##' @return A data frame with one row per curve: \code{value} and
##' \code{x} (the feature and where it occurs), \code{boundary},
##' \code{kink}, and if \code{vcov} is given the intervals
##' \code{value.lwr}, \code{value.upr}, \code{x.lwr}, \code{x.upr} and the
##' standard errors \code{se.value} and \code{se.x}.  For the delta method
##' the location interval is the Fieller interval, with \code{x.open}
##' (the interval reaches an end of the range); location intervals and
##' standard errors are \code{NA} for extrema at an end point or corner.
##' For \code{method = "simulate"} the intervals are quantiles and the
##' standard errors standard deviations of the draws, and \code{p.mode} is
##' also given.
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @seealso \code{\link{curveextrema}}, \code{\link{curvecalibrate}},
##' \code{\link{splinebasis}}, \code{\link{rrarea}}
##' @examples
##' x <- seq(0, 1, length = 21)
##' Ps <- Pspline(x, 0, 1, nknots = 6, deg = 3, order = 2, xname = "x")
##' th <- rbind(a = c(0, 1, 2, -1, 3, 0, -2, 1), b = c(1, 0, -1, 2, 0, 1, 2, -3))
##' V <- diag(16) * 0.01
##' curvefeatures(th, Ps, V, feature = "max")
##' curvefeatures(th, Ps, V, feature = "maxrate", method = "simulate",
##'               nsim = 200, seed = 1)
##' @export
##'
curvefeatures <- function(coef, basis, vcov = NULL,
                          feature = c("max", "min", "maxrate", "minrate"),
                          lower = NULL, upper = NULL,
                          method = c("delta", "simulate"), nsim = 1000,
                          level = 0.95, seed = NULL) {
    feature <- match.arg(feature)
    method <- match.arg(method)
    sb <- .asbasis(basis)
    coef <- .checkcoef(coef, sb)
    lims <- .limits(sb, lower, upper)
    r <- if (feature %in% c("max", "min")) 0 else 1
    if (r >= sb$degree) stop("the basis degree is too low for this feature.\n")
    sense <- if (feature %in% c("max", "maxrate")) "max" else "min"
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
    } else if (method == "simulate") stop("method 'simulate' needs vcov.\n")
    if (!is.null(seed)) set.seed(seed)
    modes <- vector("list", n)
    res <- lapply(seq_len(n), function(i) {
        th <- coef[i, ]
        g <- .global1(th, sb, r, sense, lims[1], lims[2])
        if (is.null(g)) return(data.frame(value = NA, x = NA, boundary = NA, kink = NA))
        e <- g$e[g$k, ]
        out <- data.frame(value = e$value, x = e$x, boundary = e$boundary, kink = e$kink)
        if (is.null(Vi)) return(out)
        V <- Vi(i)
        if (method == "delta") {
            z <- stats::qnorm(1 - (1 - level) / 2)
            av <- .ppbasis(sb, e$x, r)
            out$se.value <- sqrt(max(0, as.numeric(av %*% V %*% t(av))))
            out$value.lwr <- e$value - z * out$se.value
            out$value.upr <- e$value + z * out$se.value
            if (e$boundary || e$kink) {
                out$se.x <- NA_real_
                out$x.lwr <- NA_real_; out$x.upr <- NA_real_
                out$x.open <- NA
            } else {
                a1 <- .ppbasis(sb, e$x, r + 1)
                g2 <- sum(.ppbasis(sb, e$x, r + 2) %*% th)
                out$se.x <- if (g2 == 0) Inf else
                    sqrt(max(0, as.numeric(a1 %*% V %*% t(a1)))) / abs(g2)
                fi <- .fieller1(th, V, sb, r, e$x, z, lims[1], lims[2])
                out$x.lwr <- fi[["lwr"]]; out$x.upr <- fi[["upr"]]
                out$x.open <- as.logical(fi[["open"]])
            }
            return(out)
        }
        ## simulation
        ev <- eigen((V + t(V)) / 2, symmetric = TRUE)
        L <- ev$vectors %*% diag(sqrt(pmax(ev$values, 0)), q)
        Z <- matrix(stats::rnorm(nsim * q), q, nsim)
        draws <- th + L %*% Z
        sim <- t(vapply(seq_len(nsim), function(s) {
            gs <- .global1(draws[, s], sb, r, sense, lims[1], lims[2])
            if (is.null(gs)) c(NA, NA) else c(gs$e$value[gs$k], gs$e$x[gs$k])
        }, numeric(2)))
        al <- (1 - level) / 2
        out$se.value <- stats::sd(sim[, 1], na.rm = TRUE)
        out$se.x <- stats::sd(sim[, 2], na.rm = TRUE)
        qv <- stats::quantile(sim[, 1], c(al, 1 - al), na.rm = TRUE, names = FALSE)
        qx <- stats::quantile(sim[, 2], c(al, 1 - al), na.rm = TRUE, names = FALSE)
        out$value.lwr <- qv[1]; out$value.upr <- qv[2]
        out$x.lwr <- qx[1]; out$x.upr <- qx[2]
        ## which local extremum of the fitted curve each draw is nearest to
        loc <- g$e$x
        near <- vapply(sim[, 2], function(s) if (is.na(s)) NA_integer_ else which.min(abs(loc - s)), integer(1))
        p <- tabulate(near, nbins = length(loc)) / sum(!is.na(near))
        out$p.mode <- p[g$k]
        modes[[i]] <<- data.frame(curve = rownames(coef)[i], x = loc, value = g$e$value,
                                  boundary = g$e$boundary, prob = p)
        out
    })
    res <- do.call(rbind, res)
    rownames(res) <- rownames(coef)
    if (method == "simulate") {
        md <- do.call(rbind, modes)
        rownames(md) <- NULL
        attr(res, "modes") <- md
    }
    res
}

## Area under curves for any spline basis
##
##' Area under spline curves
##'
##' Calculates the area under each curve \eqn{g(x) = a(x)^T\theta} between
##' \code{lower} and \code{upper}, exactly, by integrating the polynomial
##' pieces of the basis.  This works for any \code{\link{splinebasis}},
##' including natural cubic splines and combined bases (for example total
##' curves).  For random regression P-splines it agrees with
##' \code{\link{rrarea}}.
##'
##' @title Area under spline curves
##' @inheritParams curvefeatures
##' @return A vector of areas, or if \code{vcov} is given a data frame with
##' columns \code{Area} and \code{se}.
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @seealso \code{\link{rrarea}}, \code{\link{area.ncss}}
##' @export
##'
curvearea <- function(coef, basis, lower = NULL, upper = NULL, vcov = NULL) {
    sb <- .asbasis(basis)
    coef <- .checkcoef(coef, sb)
    lims <- .limits(sb, lower, upper)
    pp <- sb$pp
    w <- numeric(sb$ncol)
    for (j in seq_along(pp$m)) {
        a <- max(lims[1], pp$m[j] - pp$h[j]); b <- min(lims[2], pp$m[j] + pp$h[j])
        if (b <= a) next
        ua <- (a - pp$m[j]) / pp$h[j]; ub <- (b - pp$m[j]) / pp$h[j]
        k <- 0:(nrow(pp$C[[j]]) - 1)
        w <- w + pp$h[j] * colSums(pp$C[[j]] * ((ub^(k + 1) - ua^(k + 1)) / (k + 1)))
    }
    Area <- as.vector(coef %*% w)
    names(Area) <- rownames(coef)
    if (is.null(vcov)) return(Area)
    vcov <- as.matrix(vcov)
    q <- sb$ncol
    if (nrow(vcov) != q * nrow(coef))
        stop("vcov must have ", q * nrow(coef), " rows (rows of coef times basis functions).\n")
    se <- vapply(seq_len(nrow(coef)), function(i) {
        idx <- (i - 1) * q + seq_len(q)
        sqrt(as.numeric(t(w) %*% vcov[idx, idx] %*% w))
    }, numeric(1))
    data.frame(Area = Area, se = se, row.names = rownames(coef))
}

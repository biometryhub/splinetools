## Tools for random regression P-splines: the basis, fitted curves,
## derivatives and areas under curves for each level of a factor (genotype).

## Internal: the B-spline basis of a Pspline object (or its first
## derivative) evaluated at x.
.Pbasis <- function(Ps.obj, x, deriv = 0) {
    deg <- Ps.obj$degree
    nknots <- Ps.obj$nknots
    knots <- Ps.obj$knots
    xl <- knots[deg + 1]
    xr <- knots[deg + nknots]
    if (deriv == 0)
        return(splinetools::bbase(x, xl, xr, nknots, deg, integral = FALSE)$Bs)
    if (deriv == 1) {
        ## d/dx B_p(x) = B_{p-1}(x) D / h, D the first difference matrix
        q <- nknots + deg - 1
        B1 <- splinetools::bbase(x, xl, xr, nknots, deg - 1, integral = FALSE)$Bs
        return(B1 %*% diff(diag(q)) / Ps.obj$dx)
    }
    stop("deriv must be 0 or 1.\n")
}

## Internal: the random regression basis [1, x, Z(x)] (or its derivative),
## Z(x) = B(x) Delta as in Pspline.
.rrA <- function(Ps.obj, x, deriv = 0) {
    if (is.null(Ps.obj$Delta))
        stop("Ps.obj must be a Pspline object using the EilersMarx method.\n")
    Z <- .Pbasis(Ps.obj, x, deriv) %*% Ps.obj$Delta
    if (deriv == 0) cbind(1, x, Z) else cbind(0, 1, Z)
}

## Random regression P-spline basis
##
##' Random regression P-spline basis
##'
##' Forms the basis \eqn{[1, x, Z(x)]} of a P-spline in its mixed model form
##' (the intercept, linear term and the random effects design
##' \eqn{Z(x) = B(x)\Delta} of \code{\link{Pspline}}), as a data frame for use
##' with \code{mbf} in \code{asreml}.  Fitting \code{Gen:mbf()} with this basis
##' and an \code{own} variance model such as \code{\link{rrspline}} gives a
##' random regression P-spline, in which each genotype has its own curve.
##'
##' @title Random regression P-spline basis
##' @param Ps.obj a \code{\link{Pspline}} object (method \code{"EilersMarx"})
##' @param x the values at which to evaluate the basis; by default the
##' (sorted) values used to form \code{Ps.obj}
##' @param xname the name of the key variable for \code{mbf}
##' @return A data frame whose first column is \code{x} (named \code{xname})
##' followed by the basis columns \code{xname.1}, ..., \code{xname.q}.
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
rrbasis <- function(Ps.obj, x = Ps.obj$xx, xname = Ps.obj$xname) {
    A <- .rrA(Ps.obj, x)
    A <- cbind.data.frame(x, A)
    names(A) <- c(xname, paste(xname, 1:(ncol(A) - 1), sep = "."))
    A
}

## Curves (or derivatives) from random regression coefficients
##
##' Curves from random regression P-spline coefficients
##'
##' Evaluates the curve, or its first derivative, for each row of a matrix
##' of coefficients on the basis \eqn{[1, x, Z(x)]} of
##' \code{\link{rrbasis}}.  Rows are usually genotypes, for example from
##' \code{\link{gencoef}}.
##'
##' @title Random regression P-spline curves
##' @param coef a matrix of coefficients, one row per curve and one column
##' for each basis function (\code{2 +} the number of columns of
##' \code{Ps.obj$Delta})
##' @param Ps.obj the \code{\link{Pspline}} object used to form the basis
##' @param x the values at which to evaluate the curves
##' @param deriv 0 for the curves, 1 for their first derivatives
##' @return A matrix with one row per curve and one column per value of
##' \code{x}.
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
rrcurves <- function(coef, Ps.obj, x, deriv = 0) {
    coef <- as.matrix(coef)
    A <- .rrA(Ps.obj, x, deriv)
    if (ncol(coef) != ncol(A))
        stop("coef must have ", ncol(A), " columns, one for each basis function.\n")
    curves <- coef %*% t(A)
    dimnames(curves) <- list(rownames(coef), x)
    curves
}

## Area under random regression curves
##
##' Area under random regression P-spline curves
##'
##' Calculates the area under each curve between \code{lower} and
##' \code{upper}.  The integrals of the basis functions are calculated
##' exactly (by Gauss-Legendre quadrature between knots, which is exact
##' for the piecewise polynomials involved), so the area is a linear
##' function of the coefficients.  If the variance matrix of the
##' coefficients is supplied, standard errors are also returned.
##'
##' @title Area under random regression P-spline curves
##' @param coef a matrix of coefficients, one row per curve, as for
##' \code{\link{rrcurves}}
##' @param Ps.obj the \code{\link{Pspline}} object used to form the basis
##' @param lower,upper the limits of integration; by default the end knots
##' of \code{Ps.obj}
##' @param vcov an optional variance matrix of the coefficients, with rows
##' and columns in the order of the rows of \code{coef}, then the basis
##' functions within each row (as from \code{predict(..., vcov = TRUE)} for
##' a \code{Gen:mbf()} term)
##' @return A vector of areas, or if \code{vcov} is given a data frame with
##' columns \code{Area} and \code{se}.
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
rrarea <- function(coef, Ps.obj, lower = NULL, upper = NULL, vcov = NULL) {
    coef <- as.matrix(coef)
    deg <- Ps.obj$degree
    knots <- Ps.obj$knots
    if (is.null(lower)) lower <- knots[deg + 1]
    if (is.null(upper)) upper <- knots[deg + Ps.obj$nknots]
    if (upper <= lower) stop("upper must be greater than lower.\n")
    ## Gauss-Legendre (5 points, exact to degree 9) on each piece between knots
    gl.x <- c(-0.9061798459386640, -0.5384693101056831, 0, 0.5384693101056831,
              0.9061798459386640)
    gl.w <- c(0.2369268850561891, 0.4786286704993665, 0.5688888888888889,
              0.4786286704993665, 0.2369268850561891)
    br <- sort(unique(c(lower, upper, knots[knots > lower & knots < upper])))
    a <- br[-length(br)]
    b <- br[-1]
    xq <- as.vector(outer(gl.x, b - a) / 2 + rep((a + b) / 2, each = length(gl.x)))
    wq <- as.vector(outer(gl.w, (b - a) / 2))
    w <- colSums(wq * .rrA(Ps.obj, xq))       # integral of each basis function
    if (ncol(coef) != length(w))
        stop("coef must have ", length(w), " columns, one for each basis function.\n")
    Area <- as.vector(coef %*% w)
    names(Area) <- rownames(coef)
    if (is.null(vcov)) return(Area)
    vcov <- as.matrix(vcov)
    q <- length(w)
    if (nrow(vcov) != q * nrow(coef))
        stop("vcov must have ", q * nrow(coef), " rows (rows of coef times basis functions).\n")
    se <- vapply(seq_len(nrow(coef)), function(i) {
        idx <- (i - 1) * q + seq_len(q)
        sqrt(as.numeric(t(w) %*% vcov[idx, idx] %*% w))
    }, numeric(1))
    data.frame(Area = Area, se = se, row.names = rownames(coef))
}

## Coefficients for each level of a factor from a fitted asreml model
##
##' Random effect coefficients for each level of a factor
##'
##' Collects the random effects of the terms involving a factor (usually
##' genotype) from a fitted \code{asreml} model into a matrix with one row
##' per level of the factor.  For example, for a model with
##' \code{Gen + Gen:ds + Gen:mbf(zs)} the columns are the \code{Gen} effect,
##' the \code{Gen:ds} effect and one column for each \code{mbf(zs)} basis
##' function.
##'
##' @title Random effect coefficients for each level of a factor
##' @param asr a fitted \code{asreml} object
##' @param factor the name of the factor
##' @param terms the terms to collect, as they follow the level in the
##' coefficient names: \code{""} for the main effect of the factor,
##' \code{"ds"} for \code{factor:ds}, \code{"mbf(zs)"} for all the columns of
##' \code{factor:mbf(zs)}, and so on.  By default, all terms in which
##' \code{factor} comes first.
##' @return A matrix with one row per level of \code{factor} and one column
##' per coefficient, in the order of \code{terms}.
##' @note The random effects of a \code{str()} term (for example
##' \code{str(~ Gen + Gen:ds, ~ corh(2):id(Gen))}) are not stored by
##' \code{asreml} in an order that matches their names, so \code{gencoef}
##' stops if they are requested.  Use \code{\link{predcoef}} for such models.
##' @seealso \code{\link{predcoef}}
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
gencoef <- function(asr, factor = "Gen", terms = NULL) {
    ## The random effects of str() terms (named like "Gen+Gen:ds") are not
    ## stored in an order that matches their names, so they cannot be used.
    strterms <- grep(paste0("^", factor, "\\+"), names(asr$G.param), value = TRUE)
    if (length(strterms) > 0 && (is.null(terms) || any(terms %in% c("", sub(paste0("^", factor, "\\+", factor, ":"), "", strterms)))))
        stop("the model has a str() term (", paste(strterms, collapse = ", "),
             ") whose effects cannot be matched to the levels of ", factor,
             " by name; use predcoef() instead.\n")
    cf <- asr$coefficients$random
    nm <- rownames(cf)
    prefix <- paste0(factor, "_")
    keep <- startsWith(nm, prefix)
    rest <- substring(nm[keep], nchar(prefix) + 1)
    level <- sub(":.*$", "", rest)
    label <- ifelse(grepl(":", rest), sub("^[^:]*:", "", rest), "")
    value <- as.vector(cf[keep, 1])
    labels <- unique(label)
    if (!is.null(terms)) {
        labels <- unlist(lapply(terms, function(tm) {
            hit <- labels[labels == tm | startsWith(labels, paste0(tm, "_"))]
            if (length(hit) == 0) stop("no coefficients found for term '", tm, "'.\n")
            hit
        }))
    }
    levels <- unique(level)
    out <- matrix(NA_real_, length(levels), length(labels),
                  dimnames = list(levels, ifelse(labels == "", factor, labels)))
    sel <- label %in% labels
    out[cbind(match(level[sel], levels), match(label[sel], labels))] <- value[sel]
    out
}

## Coefficients for each level of a factor, from predictions
##
##' Random regression coefficients for each level of a factor, from predictions
##'
##' Finds the coefficients of each level's curve (usually each genotype's
##' genetic curve) on a given basis, from \code{predict}.  The genetic
##' curves are predicted at the values \code{x}, keeping every random term
##' whose name starts with \code{factor} (except those in \code{drop}) and
##' ignoring all other random terms; the fixed effects part, which is
##' common to all levels, is then subtracted.  Because each curve lies in
##' the space spanned by the basis, the coefficients are recovered exactly
##' by least squares.  This works for any variance structure, including
##' \code{str()} terms, for which \code{\link{gencoef}} cannot be used.
##'
##' @title Random regression coefficients from predictions
##' @param asr a fitted \code{asreml} object
##' @param factor the name of the factor (for example \code{"Gen"})
##' @param xname the name of the continuous variable (for example \code{"ds"})
##' @param x the values of \code{xname} at which to predict; at least as many
##' distinct values as basis functions
##' @param basis the matrix of basis functions evaluated at \code{x}, for
##' example \code{as.matrix(rrbasis(Ps.obj, x)[, -1])}
##' @param drop random terms involving \code{factor} that are not part of
##' the curves (for example \code{"Gen:dfac"})
##' @param ... further arguments for \code{predict}, such as \code{pworkspace}
##' @return A matrix with one row per level of \code{factor} and one column
##' per basis function.
##' @seealso \code{\link{gencoef}}, \code{\link{rrarea}}, \code{\link{rrcurves}}
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
predcoef <- function(asr, factor = "Gen", xname, x, basis, drop = NULL, ...) {
    basis <- as.matrix(basis)
    if (nrow(basis) != length(x)) stop("basis must have one row for each value of x.\n")
    if (qr(basis)$rank < ncol(basis)) stop("basis does not have full column rank at x.\n")
    tm <- names(asr$G.param)
    gen <- tm[startsWith(tm, factor) & !(tm %in% drop)]
    lev <- stats::setNames(list(x), xname)
    pg <- stats::predict(asr, classify = paste0(factor, ":", xname), ignore = setdiff(tm, gen),
                  levels = lev, maxit = 1, ...)$pvals
    pf <- stats::predict(asr, classify = xname, ignore = tm, levels = lev, maxit = 1, ...)$pvals
    levs <- unique(as.character(pg[[factor]]))
    G <- matrix(pg$predicted.value, nrow = length(levs), byrow = TRUE, dimnames = list(levs, x))
    G <- sweep(G, 2, pf$predicted.value)               # remove the fixed effects part
    theta <- G %*% basis %*% solve(crossprod(basis))
    resid <- max(abs(theta %*% t(basis) - G))
    if (resid > 1e-6 * max(1, max(abs(G))))
        warning("the predicted curves are not exactly in the span of the basis (max residual ",
                signif(resid, 3), "); check the basis.\n")
    theta
}

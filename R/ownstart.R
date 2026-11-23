## Starting values for basis-linear own() variance functions
##
##' Starting values for an adaptive or heterogeneous variance function
##'
##' The starting values that \code{asreml} uses for the parameters of an
##' \code{own()} variance function take no account of the scale of the data,
##' and for adaptive splines (\code{\link{adapBs}}) and heterogeneous
##' variances (\code{\link{varhet}}) they are often far from the estimates,
##' so that the fit aborts or stops with every parameter on the boundary.
##'
##' Both models contain a simpler one: \code{adapBs} with
##' \eqn{\mathbf{G}^{-1} = \mathrm{diag}(\mathbf{C}\boldsymbol{\kappa})}
##' contains the ordinary spline with one variance \eqn{\sigma_u^2}, and
##' \code{varhet} with variances \eqn{\mathbf{B}\boldsymbol{\kappa}}
##' contains the homogeneous residual \eqn{\sigma^2}.  \code{ownstart}
##' returns the \eqn{\boldsymbol{\kappa}} at which the variance function
##' equals the simpler model, found as the least squares solution of
##' \eqn{\mathbf{C}\boldsymbol{\kappa} = 1/\sigma_u^2} (\code{adapBs}) or
##' \eqn{\mathbf{B}\boldsymbol{\kappa} = \sigma^2} (\code{varhet}).  For a
##' B-spline basis, whose rows sum to a constant (a partition of unity, or a
##' multiple of one), the solution is exact: the richer model starts at the
##' fit of the simpler one, at its REML log-likelihood.  Fit the simpler
##' model first and pass it (or its variance) as \code{value}; models can
##' be built up in stages in this way, for example an ordinary B-spline,
##' then an adaptive one, then an adaptive one with a heterogeneous
##' residual.
##'
##' \code{ownstart} gives the parameters of the \code{own()} term only.
##' Start the other variance parameters at the simpler fit too, with
##' \code{R.param = value} (and \code{G.param = value} if it has other
##' random terms); otherwise \code{asreml} starts them at its defaults and
##' the first iteration is not at the simpler model (for the example below,
##' -612.6 instead of -501.7).
##'
##' A good start does not guarantee the maximum: the first average
##' information updates can take parameters to the boundary, where
##' \code{asreml} fixes them and does not free them again, including ones
##' that should be positive.  Follow the fit with \code{\link{asrrefit}},
##' which releases them, and then \code{\link{asrreduce}}.  For the
##' motorcycle data, the structured adaptive B-spline of the adaptive
##' vignette started in this way stops at a REML log-likelihood of -492.4
##' or, depending on the step size and the start, at -495.8 with the last
##' smoothing parameter on the boundary.  The latter is not a maximum: the
##' log-likelihood increases as that parameter moves away from zero, and
##' \code{asrrefit} reaches -492.4 from it.  Both are well above the
##' ordinary B-spline (-501.7).
##'
##' The fitted variance of the simpler model may also be a vector, one
##' value for each row of the basis (each basis function for
##' \code{adapBs}, each observation for \code{varhet}), for example the
##' fitted variances of a previous heterogeneous fit; the least squares
##' solution is then only approximate (see the attribute \code{"maxdev"}).
##'
##' In \code{summary(fit)$varcomp} the column \code{component} is on the
##' scale of the data whether or not the model has a \code{residual}
##' formula.  If the model to be started is fitted without a
##' \code{residual} formula (the default gamma parameterisation, in which
##' the parameters of \code{G} are relative to the residual variance), use
##' \code{relative = TRUE}: the variance is then divided by the residual
##' variance of \code{value}.  With \code{residual = ~ idv(units)} (needed,
##' for example, by \code{remlAIC}), use \code{relative = FALSE}.
##' @title Starting values for adaptive and heterogeneous variance functions
##' @param fun a variance function made by \code{\link{ownfun}} from
##' \code{adapBs} or \code{varhet} (or its name), or a basis matrix, in
##' which case \code{scale} must be given
##' @param value the variance of the simpler model: a number, a vector with
##' one value for each row of the basis, or an \code{asreml} fit of the
##' simpler model, in which case \code{component} names the variance
##' @param component when \code{value} is an \code{asreml} fit, the name of
##' its variance component, a row name of \code{summary(value)$varcomp}
##' such as \code{"mbf(Bs)"} or \code{"units!units"} (a term label such as
##' \code{"mbf(Bs)"} also matches a single row \code{"mbf(Bs)!..."})
##' @param scale \code{"precision"} if the basis models the inverse of the
##' variance (as in \code{adapBs}) or \code{"variance"} (as in
##' \code{varhet}); taken from \code{fun} when it is made by \code{ownfun}
##' @param relative if \code{TRUE}, divide the variance by the residual
##' variance of the fit \code{value} (for a model fitted without a
##' \code{residual} formula)
##' @return The vector of starting values, for the \code{init} argument of
##' \code{own()}, with attribute \code{"maxdev"}, the largest relative
##' difference between the variance function at these values and the
##' target (zero, to rounding, for a B-spline basis and a single value).
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @seealso \code{\link{ownfun}}, \code{\link{adapBs}}, \code{\link{varhet}},
##' \code{\link{asrrefit}}, \code{\link{asrreduce}}
##' @examples
##' ## smoothing parameter basis over 22 B-spline coefficients
##' Bl <- as.matrix(Bspline(1:22, 1, 22, nknots = 3, deg = 3,
##'                         xname = "nbasis")$Bs[, -1]) * 100
##' adap7 <- ownfun(adapBs, C = Bl)
##' k0 <- ownstart(adap7, 250)          # sigma_u^2 = 250 from an ordinary fit
##' range(diag(adap7(22, k0)[[1]]))     # G = 250 I exactly
##' \dontrun{
##' ## an ordinary B-spline, then the adaptive one started at its fit
##' fm0 <- asreml(accel ~ 1, random = ~ mbf(bs), residual = ~ idv(units),
##'               mbf = list(bs = list(key = c("times", "times"), cov = "Bs20.df")),
##'               data = mcycle)
##' k0 <- ownstart(adap7, fm0, "mbf(bs)")
##' fm7 <- asreml(accel ~ 1, random = ~ own(mbf(bs), "adap7", k0,
##'                                         rep("V", 7), rep("P", 7)),
##'               residual = ~ idv(units), R.param = fm0,
##'               mbf = list(bs = list(key = c("times", "times"), cov = "Bs20.df")),
##'               data = mcycle)
##' fm7 <- asrrefit(fm7)   # free parameters asreml has fixed on the boundary
##' ## then a heterogeneous residual, started at the homogeneous variance
##' vh <- ownfun(varhet, Bs = Bv)
##' v0 <- ownstart(vh, fm7, "units!units")
##' }
##' @export
ownstart <- function(fun, value, component = NULL, scale = NULL, relative = FALSE) {
    if (is.matrix(fun) || is.data.frame(fun)) {
        B <- as.matrix(fun)
        if (is.null(scale)) stop("give scale (\"precision\" or \"variance\") with a basis matrix.\n")
    } else {
        if (is.character(fun)) fun <- get(fun, envir = parent.frame())
        if (!is.function(fun)) stop("fun must be a function made by ownfun() or a basis matrix.\n")
        fe <- environment(fun)
        if (is.null(fe$fun) || is.null(fe$args))
            stop("fun must be made by ownfun(), for example ownfun(adapBs, C = Bl).\n")
        if (identical(fe$fun, adapBs)) {
            B <- fe$args$C; s0 <- "precision"
        } else if (identical(fe$fun, varhet)) {
            B <- fe$args$Bs; s0 <- "variance"
        } else stop("ownstart() supports variance functions made from adapBs or varhet;",
                    " for others give the basis matrix and scale.\n")
        if (is.null(B)) stop("the basis argument is not bound in fun.\n")
        B <- as.matrix(B)
        if (is.null(scale)) scale <- s0
    }
    scale <- match.arg(scale, c("precision", "variance"))
    if (inherits(value, "asreml")) {
        if (is.null(component)) stop("give the component of the fit to start from.\n")
        v <- .asrvarcomp(value)
        rn <- rownames(v)
        i <- which(rn == component)
        if (length(i) == 0)
            i <- which(startsWith(rn, paste0(component, "!")))
        if (length(i) != 1)
            stop("component \"", component, "\" matches ", length(i),
                 " rows of summary(value)$varcomp; give one of: ",
                 paste(rn, collapse = ", "), ".\n")
        val <- v$component[i]
        if (relative) {
            ir <- which(rn == "units!R" & v$bound != "F")
            if (length(ir) == 0) ir <- which(rn == "units!units")
            if (length(ir) != 1) stop("cannot find the residual variance of the fit.\n")
            val <- val / v$component[ir]
        }
    } else {
        if (!is.numeric(value)) stop("value must be numeric or an asreml fit.\n")
        if (relative) stop("relative = TRUE needs an asreml fit as value.\n")
        val <- value
    }
    if (any(!is.finite(val)) || any(val <= 0)) stop("the variance must be positive.\n")
    if (length(val) != 1 && length(val) != nrow(B))
        stop("value must be a single variance or one for each row of the basis (",
             nrow(B), ").\n")
    target <- rep(if (scale == "precision") 1 / val else val, length.out = nrow(B))
    kappa <- qr.coef(qr(B), target)
    if (any(is.na(kappa)) || any(kappa <= 0)) {
        ## rank deficient basis, or a negative least squares solution: use a
        ## common value with the right average
        kappa <- rep(mean(target) / mean(rowSums(B)), ncol(B))
        warning("least squares starting values were not all positive; a common value is used.",
                call. = FALSE)
    }
    kappa <- as.vector(kappa)
    attr(kappa, "maxdev") <- max(abs(as.vector(B %*% kappa) - target) / abs(target))
    kappa
}

## Predicted curves with standard errors on any grid
##
##' Predicted spline curves, with standard errors, on any grid
##'
##' Evaluates a curve \eqn{g(x) = a(x)^T\theta}, or a derivative of it, at
##' the values \code{x}, with standard errors from the variance matrix of
##' the coefficients.  The result has the form of the \code{pvals}
##' component of \code{predict.asreml}, so it can be used wherever those
##' predictions are, for example to plot a smooth curve with prediction
##' interval bands on a fine grid.
##'
##' This is the way to obtain smooth predicted curves from an \code{spl()}
##' term in \code{asreml}: predict at the data values (the knots) with
##' \code{vcov = TRUE}, and use those predictions as \code{coef} with
##' \code{basis = QG(knots)}.  Predicting with \code{asreml} directly on a
##' fine grid gives the linear interpolation between the data values, not
##' the cubic spline (see \code{\link{splcheck}}).
##'
##' @title Predicted spline curves with standard errors
##' @param coef the coefficients of one curve (a vector, or a one-row
##' matrix)
##' @param basis a \code{\link{splinebasis}} object, or an object that
##' \code{splinebasis} accepts (for example \code{QG(knots)} for a natural
##' cubic spline whose coefficients are its values at the knots)
##' @param x the values at which to predict
##' @param vcov an optional variance matrix of the coefficients
##' @param deriv the order of the derivative (0 for the curve)
##' @param xname the name of the column holding \code{x}
##' @return A data frame with columns \code{xname}, \code{predicted.value}
##' and, if \code{vcov} is given, \code{std.error}.
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @seealso \code{\link{curvevalues}}, \code{\link{curvefeatures}}
##' @examples
##' kn <- c(0, 1, 2.5, 4, 5)
##' g <- c(0, 2, 1, 3, 2)                 # values at the knots
##' p <- curvepredict(g, QG(kn), seq(0, 5, by = 0.5), vcov = diag(5) * 0.1)
##' head(p)
##' @export
##'
curvepredict <- function(coef, basis, x, vcov = NULL, deriv = 0, xname = "x") {
    if (is.list(coef) && !is.null(coef$coef)) {        # output of pvalscoef
        if (is.null(vcov)) vcov <- coef$vcov
        coef <- coef$coef
    }
    sb <- .asbasis(basis)
    coef <- .checkcoef(coef, sb)
    if (nrow(coef) != 1) stop("coef must be a single curve.\n")
    A <- .ppbasis(sb, x, deriv)
    out <- data.frame(x = x, predicted.value = as.vector(A %*% coef[1, ]))
    if (!is.null(vcov)) {
        vcov <- as.matrix(vcov)
        if (any(dim(vcov) != sb$ncol)) stop("vcov must be ", sb$ncol, " x ", sb$ncol, ".\n")
        out$std.error <- sqrt(pmax(0, rowSums((A %*% vcov) * A)))
    }
    names(out)[1] <- xname
    out
}

## Coefficients of a fitted curve from its predictions
##
##' Coefficients of a fitted curve from its predictions
##'
##' Converts the predictions of a single curve at a set of values (for
##' example the \code{pvals} of \code{predict.asreml} at the data values,
##' with \code{vcov = TRUE}) into its coefficients on a spline basis, with
##' their variance matrix.  Because the fitted curve lies in the space
##' spanned by the basis, the coefficients are recovered exactly by least
##' squares, \eqn{\theta = (A^TA)^{-1}A^Tp}, with variance
##' \eqn{(A^TA)^{-1}A^T V A (A^TA)^{-1}}, where \eqn{A} is the basis at the
##' prediction values.  \code{\link{curvepredict}} then gives the curve and
##' its standard errors on any grid, and \code{\link{curvefeatures}} its
##' features.
##'
##' Predictions from \code{mbf} terms are only possible at the data values,
##' so for a B-spline or P-spline fitted with \code{mbf} this is the way to
##' draw the fitted curve, with bands, on a fine grid.
##'
##' @title Coefficients of a fitted curve from its predictions
##' @param pred the result of \code{predict} (or \code{\link{asrpredict}})
##' for one curve, with \code{vcov = TRUE}; or a data frame of predictions
##' with the values in column \code{xname} and \code{predicted.value}
##' @param basis a \code{\link{splinebasis}} object, or an object that
##' \code{splinebasis} accepts, whose span contains the fitted curve
##' @param xname the name of the variable the curve is a function of
##' @param vcov the variance matrix of the predictions, if \code{pred} is a
##' data frame
##' @return A list with the coefficients \code{coef} (a one-row matrix) and
##' their variance matrix \code{vcov} (\code{NULL} if none was given).
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @seealso \code{\link{curvepredict}}, \code{\link{predcoef}}
##' @export
##'
pvalscoef <- function(pred, basis, xname, vcov = NULL) {
    if (!is.data.frame(pred)) {
        if (is.null(vcov) && !is.null(pred$vcov)) vcov <- pred$vcov
        pred <- pred$pvals
    }
    if (!xname %in% names(pred)) stop("pred has no column ", xname, ".\n")
    x <- as.numeric(as.character(pred[[xname]]))
    p <- pred$predicted.value
    sb <- .asbasis(basis)
    A <- sb$fun(x)
    if (qr(A)$rank < ncol(A))
        stop("the basis does not have full column rank at the prediction values.\n")
    P <- solve(crossprod(A), t(A))
    theta <- matrix(as.vector(P %*% p), nrow = 1)
    resid <- max(abs(as.vector(A %*% theta[1, ]) - p))
    if (resid > 1e-6 * max(1, abs(p)))
        warning("the predictions are not exactly in the span of the basis (max residual ",
                signif(resid, 3), "); check the basis.", call. = FALSE)
    V <- NULL
    if (!is.null(vcov)) {
        V <- P %*% as.matrix(vcov) %*% t(P)
        V <- (V + t(V)) / 2
    }
    list(coef = theta, vcov = V)
}

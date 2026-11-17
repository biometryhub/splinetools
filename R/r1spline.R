##  P-spline random regression variance matrix with a single linear component
##
##' P-spline random regression variance matrix with a single linear component
##'
##' This function provides the variance matrix and its derivatives for a
##' random regression P-spline in which only one of the linear components
##' (the intercept or the slope) is random, for use with \code{own} in
##' \code{asreml}.  It is needed when the variance of the intercept or of
##' the slope is estimated as zero in an initial fit (for example with
##' \code{\link{r2spline}}), so that the two linear components cannot both
##' be kept.  The basis for each level of the factor then has
##' \code{order} columns: the retained linear component (\eqn{1} or
##' \eqn{t}) first, then the \eqn{m = } \code{order - 1} columns of the
##' P-spline \eqn{Z} matrix: \code{rrbasis(Ps.obj)[, -2]} drops the
##' intercept column (zero intercept variance) and
##' \code{rrbasis(Ps.obj)[, -3]} the slope column (zero slope variance); the
##' first column of \code{rrbasis} is the key.  More generally the first
##' column can be \eqn{\cos\phi + t\sin\phi} for a fixed \eqn{\phi}, the
##' reduced rank model of \code{\link{r4spline}} with the direction of the
##' linear loadings fixed; maximising the REML log-likelihood over
##' \eqn{\phi} fits that model exactly.
##'
##' The coefficients are \eqn{(a_l, \mathbf{a}_s^T)^T} with a single
##' common component and independent spline deviations,
##' \deqn{a_l = \lambda_0 f, \quad \mathbf{a}_s = \boldsymbol{\lambda}_s f +
##'   \mathbf{e}, \quad f \sim N(0, 1), \quad \mathbf{e} \sim
##'   N(\mathbf{0}, \sigma^2_s\mathbf{I}_m),}
##' so that, with \eqn{\boldsymbol\lambda = (\lambda_0,
##' \boldsymbol\lambda_s^T)^T},
##' \deqn{\mathbf{G} = \boldsymbol\lambda\boldsymbol\lambda^T +
##'   \sigma^2_s \left[\begin{array}{cc} 0 & \mathbf{0}^T \ \mathbf{0} &
##'   \mathbf{I}_m \end{array}\right].}
##' This is the model in which the spline coefficients are regressed on the
##' linear component, \eqn{\mathbf{a}_s = \boldsymbol\beta a_l +
##' \mathbf{e}} with \eqn{\mathrm{var}(a_l) = \sigma^2_l}, written with free
##' loadings: \eqn{\lambda_0 = \sigma_l} and \eqn{\boldsymbol\lambda_s =
##' \sigma_l\boldsymbol\beta}.  The loadings form has no singularity when
##' the common component hardly involves the linear term
##' (\eqn{\lambda_0 \to 0}), where \eqn{\sigma^2_l \to 0} and
##' \eqn{\boldsymbol\beta} diverges.  The sign of \eqn{\boldsymbol\lambda}
##' is not identified (\eqn{\boldsymbol\lambda} and
##' \eqn{-\boldsymbol\lambda} give the same \eqn{\mathbf{G}}); report it
##' with, say, \eqn{\lambda_0 \ge 0}.  \eqn{\mathbf{G}} is positive definite
##' when \eqn{\lambda_0 \ne 0} and \eqn{\sigma^2_s > 0}.
##'
##' In \code{own}, the loadings are of type \code{"C"} with constraint
##' \code{"U"} and \eqn{\sigma^2_s} of type \code{"V"} with constraint
##' \code{"P"}.  Start the loadings away from zero, for example at
##' \eqn{\sigma_l (1, \hat{\boldsymbol\beta}^T)}, with \eqn{\sigma^2_l} the
##' variance of the retained linear term and \eqn{\hat{\boldsymbol\beta}}
##' from regressing predicted spline coefficients on it in an initial fit.
##'
##' @title P-spline random regression variance matrix, one linear component
##' @param order the number of basis functions for each level: one linear
##' component plus the \eqn{m} spline columns.
##' @param kappa the vector of \code{order + 1} parameters: the loadings
##' \eqn{\boldsymbol\lambda} (\code{order} of them, the linear component
##' first) and the spline variance \eqn{\sigma^2_s}.
##' @return a list with the variance matrix, \code{G}, and the derivatives
##' of \code{G} with respect to the parameters, in the order of
##' \code{kappa}.
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @seealso \code{\link{r2spline}}, \code{\link{r4spline}},
##' \code{\link{rrbasis}}
##' @examples
##' G <- r1spline(4, c(1.2, 0.5, -0.2, 0.1, 0.3))
##' G[[1]]
##' @export
##'
r1spline <- function(order, kappa) {
    m <- order - 1
    if (m < 1) stop("order must be at least 2.\n")
    if (length(kappa) != order + 1)
        stop("kappa must have order + 1 = ", order + 1, " elements.\n")
    lam <- kappa[seq_len(order)]
    S <- diag(c(0, rep(1, m)), order)
    G <- tcrossprod(lam) + kappa[order + 1] * S
    ## lambda_i: e lambda' + lambda e', e the unit vector for lambda_i
    dG <- lapply(seq_len(order), function(i) {
        e <- numeric(order)
        e[i] <- 1
        tcrossprod(e, lam) + tcrossprod(lam, e)
    })
    c(list(G), dG, list(S))
}

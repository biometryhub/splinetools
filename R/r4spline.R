##  reduced rank P-spline random regression variance matrix
##
##' Reduced rank P-spline random regression variance matrix
##'
##' This function provides the variance matrix and derivatives for a
##' random regression P-spline in which the intercept and slope are
##' perfectly correlated, so that one common component drives both linear
##' terms and the spline coefficients, for use with \code{own} in
##' \code{asreml}.  The basis for each level of the factor is the full
##' basis \eqn{(1, t, Z)} of \code{\link{rrbasis}}, with \code{order}
##' columns.
##'
##' In the notation of the paper, \eqn{\mathbf{G}_{rr} = g_{11}
##' \mathbf{k}_b\mathbf{k}_b^T} with \eqn{\mathbf{k}_b = (k, 1)^T},
##' \eqn{\mathbf{G}_{rs} = \mathbf{k}_b\boldsymbol\sigma_{1s}^T} and the
##' spline coefficients have conditional variance \eqn{\lambda^{-1}}.
##' Taking \eqn{g_{11}^{1/2}} into the loadings gives
##' \deqn{\mathbf{G} = \boldsymbol\ell\boldsymbol\ell^T + \sigma^2_s
##'   \mathrm{diag}(0, 0, \mathbf{I}_{m}), \quad \boldsymbol\ell =
##'   (\ell_0, \ell_1, \boldsymbol\ell_s^T)^T = (k g_{11}^{1/2},
##'   g_{11}^{1/2}, \boldsymbol\sigma_{1s}^T / g_{11}^{1/2})^T,}
##' with \eqn{\sigma^2_s = \lambda^{-1}} and \eqn{m =} \code{order - 2}.
##' The original parameters are \eqn{g_{11} = \ell_1^2}, \eqn{k =
##' \ell_0/\ell_1}, \eqn{\boldsymbol\sigma_{1s} = \ell_1\boldsymbol\ell_s}
##' and \eqn{\boldsymbol\beta_{1s} = \boldsymbol\ell_s/\ell_1}.  With free
##' loadings, a zero intercept variance (\eqn{\ell_0 = 0}) and a zero slope
##' variance (\eqn{\ell_1 = 0}) are ordinary points, whereas in terms of
##' \eqn{k} and \eqn{g_{11}} the second needs \eqn{k \to \infty}.  The sign
##' of \eqn{\boldsymbol\ell} is not identified.
##'
##' The \eqn{2 \times 2} block for the intercept and slope has rank one, so
##' \eqn{\mathbf{G}} is singular whatever the parameters, and \code{asreml}
##' requires a positive definite matrix.  A ridge proportional to the size
##' of that block, \eqn{\delta\,(\ell_0^2 + \ell_1^2)\,
##' \mathrm{diag}(1, 1, \mathbf{0})}, is therefore added, with
##' \eqn{\delta} = \code{ridge}.  It is part of the model, so its
##' derivatives are included.  Check that the fit does not change when
##' \code{ridge} is reduced (pass it with \code{\link{ownfun}}, for example
##' \code{ownfun(rrspline, ridge = 1e-8)}).  For an exact fit without a
##' ridge, fit \code{\link{r1spline}} on the basis with the linear columns
##' combined, \eqn{\cos\phi + t\sin\phi}, and maximise the REML
##' log-likelihood over \eqn{\phi}; \eqn{\phi = 0} and \eqn{\pi/2} are the
##' zero slope and zero intercept variance cases.
##'
##' @title Reduced rank P-spline random regression variance matrix
##' @param order the size of the full matrix of basis functions.
##' @param kappa the vector of \code{order + 1} parameters: the loadings
##' \eqn{\boldsymbol\ell} (intercept, slope, then the \code{order - 2}
##' spline loadings) and the spline variance \eqn{\sigma^2_s}.
##' @param ridge the relative ridge \eqn{\delta} on the intercept and slope
##' block; \code{0} gives the exact (singular) matrix.
##' @return a list with the variance matrix, \code{G}, and the derivatives
##' of \code{G} with respect to the parameters, in the order of
##' \code{kappa}.
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @seealso \code{\link{rrspline}}, \code{\link{r1spline}},
##' \code{\link{r2spline}}
##' @examples
##' G <- r4spline(5, c(0.2, 1.1, 0.5, -0.3, 0.1, 0.4))
##' round(G[[1]], 4)
##' @export
##'
r4spline <- function(order, kappa, ridge = 1e-6) {
    if (order < 3) stop("order must be at least 3.\n")
    if (length(kappa) != order + 1)
        stop("kappa must have order + 1 = ", order + 1, " elements.\n")
    lam <- kappa[seq_len(order)]
    S <- diag(c(0, 0, rep(1, order - 2)), order)
    R <- diag(c(1, 1, rep(0, order - 2)), order)
    G <- tcrossprod(lam) + kappa[order + 1] * S +
        ridge * (lam[1]^2 + lam[2]^2) * R
    dG <- lapply(seq_len(order), function(i) {
        e <- numeric(order)
        e[i] <- 1
        d <- tcrossprod(e, lam) + tcrossprod(lam, e)
        if (i <= 2) d <- d + 2 * ridge * lam[i] * R
        d
    })
    c(list(G), dG, list(S))
}

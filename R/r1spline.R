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
##' P-spline \eqn{Z} matrix.
##'
##' The coefficients are \eqn{(a_l, \mathbf{a}_s^T)^T}, with
##' \eqn{a_l \sim N(0, \sigma^2_l)} and, as in \code{\link{r2spline}}, the
##' spline coefficients modelled by their regression on the linear
##' component, \eqn{\mathbf{a}_s = \boldsymbol{\beta} a_l + \mathbf{e}},
##' \eqn{\mathbf{e} \sim N(\mathbf{0}, \sigma^2_s\mathbf{I}_m)}.  Hence
##' \deqn{\mathbf{G} = \left[\begin{array}{cc} \sigma^2_l &
##'   \sigma^2_l\boldsymbol{\beta}^T \\ \sigma^2_l\boldsymbol{\beta} &
##'   \sigma^2_l\boldsymbol{\beta}\boldsymbol{\beta}^T +
##'   \sigma^2_s\mathbf{I}_m \end{array}\right],}
##' which is positive definite when \eqn{\sigma^2_l > 0} and
##' \eqn{\sigma^2_s > 0}.
##'
##' @title P-spline random regression variance matrix, one linear component
##' @param order the number of basis functions for each level: one linear
##' component plus the \eqn{m} spline columns.
##' @param kappa the vector of \code{order + 1} parameters: the \eqn{m =}
##' \code{order - 1} regression parameters \eqn{\boldsymbol\beta}, the
##' variance \eqn{\sigma^2_l} of the linear component, and the spline
##' variance \eqn{\sigma^2_s}.
##' @return a list with the variance matrix, \code{G}, and the derivatives
##' of \code{G} with respect to the parameters, in the order of
##' \code{kappa}.
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @seealso \code{\link{r2spline}}, \code{\link{r4spline}}
##' @examples
##' G <- r1spline(4, c(0.5, -0.2, 0.1, 2, 0.3))
##' G[[1]]
##' @export
##'
r1spline <- function(order, kappa) {
    m <- order - 1
    if (m < 1) stop("order must be at least 2.\n")
    if (length(kappa) != order + 1)
        stop("kappa must have order + 1 = ", order + 1, " elements.\n")
    beta <- kappa[seq_len(m)]
    sigl <- kappa[order]
    sigs <- kappa[order + 1]
    v <- c(1, beta)                       # G = sigl v v' + sigs diag(0, I_m)
    S <- diag(c(0, rep(1, m)), order)
    G <- sigl * tcrossprod(v) + sigs * S
    dG <- vector("list", order + 1)
    ## beta_i: sigl (e v' + v e'), e the unit vector for beta_i
    for (ii in seq_len(m)) {
        e <- numeric(order)
        e[ii + 1] <- 1
        dG[[ii]] <- sigl * (tcrossprod(e, v) + tcrossprod(v, e))
    }
    ## sigma^2_l and sigma^2_s
    dG[[order]] <- tcrossprod(v)
    dG[[order + 1]] <- S
    c(list(G), dG)
}

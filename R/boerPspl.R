##  P-spline Penalty of Martin Boer 2023
##
##' P-spline Penalty own function for Boer formulation
##'
##' This function calculates the inverse penalty to be used as a variance matrix and also
##' the derivative of the variance matrix
##'
##' @title A function to calculate the P-spline penelty and its derivative
##' of Martin Boer (2023) Statistical Modelling 23, 465-479.
##' @param order the column size of the underlying B-spline matrix of basis functions
##' @param kappa The inverse smoothing parameter as a variance component (hence non-negative)
##' @param Jg the penalty matrix.  \emph{IT IS ASSIGNED TO \code{Penalty} WHICH
##' MUST BE DEFINED OUTSIDE OF THIS FUNCTION}.  The splinetools \code{Pspline}
##' function has an argument \code{method} that can be set to obtain the
##' penalty matrix.  The object \code{Penalty} must then be assigned to the
##' \code{Penalty} component of the \code{Pspline} object.
##' @return Both the variance matrix and its derivative to be used with \code{own} for model fitting
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @seealso \code{\link{ownfun}} to bind the extra argument(s) instead of
##' using a fixed global name
##' @export
##'
boerPspl <- function(order, kappa, Jg = Penalty) {
    Gi  <- kappa * Jg
    G  <- MASS::ginv(Gi)
    dGi <- Jg
    dG  <- -G %*% dGi %*% G
    list(G, dG)
}

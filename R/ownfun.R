## Bind extra arguments to an own() variance function
##
##' Bind extra arguments to a variance function for \code{own}
##'
##' The variance model functions in \code{splinetools} that are used with
##' \code{own} in \code{asreml} (\code{adapBs}, \code{adapncss},
##' \code{varhet}, \code{boerPspl}, \code{betadiag}, \code{betacorgh},
##' \code{betacorgv}, \code{betafa}) need more than the two arguments
##' (\code{order}, \code{kappa}) that \code{asreml} passes.  By default
##' these extra arguments are taken from objects with fixed names
##' (\code{Bs}, \code{myQG}, \code{Bs.vh}, \code{Penalty}, \code{mynsites},
##' \code{n.fac}), which must be overwritten between models.
##'
##' \code{ownfun} instead returns a function of \code{(order, kappa)} with
##' the extra arguments stored inside it.  Each model can then have its own
##' variance function, several models can be fitted in one session without
##' overwriting anything, and \code{update} and \code{predict} on an
##' earlier fit still use that fit's arguments.
##'
##' The extra arguments are evaluated when \code{ownfun} is called, so
##' later changes to the objects used to create them do not affect the
##' returned function.
##'
##' \code{asreml} finds the \code{own} function by name in the global
##' environment, so assign the result there (that is, at the top level of
##' a script or session, not inside another function) and pass its name,
##' as a character string, to \code{own}.  The object must still exist
##' when \code{update} or \code{predict} is used on the fit.
##' @title Bind extra arguments to an own() variance function
##' @param fun the variance function, or its name, for example
##' \code{adapBs}
##' @param ... the extra arguments of \code{fun}, which must be named, for
##' example \code{C = Bl} for \code{adapBs}
##' @return A function with arguments \code{order} and \code{kappa}
##' suitable for use with \code{own}
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @examples
##' ## a 3-parameter variance basis for a 6 x 6 diagonal variance matrix
##' Bl <- cbind(1, seq(0, 1, length = 6), seq(0, 1, length = 6)^2)
##' adap1 <- ownfun(adapBs, C = Bl)
##' str(adap1(6, c(1, 0.5, 0.5)), max.level = 1)
##' \dontrun{
##' ## use it in asreml, where Bs20.df is an mbf data frame
##' fm <- asreml(y ~ 1,
##'              random = ~ own(mbf(bsp), "adap1", rep(0.1, 3),
##'                             rep("V", 3), rep("P", 3)),
##'              mbf = list(bsp = list(key = c("x", "x"), cov = "Bs20.df")),
##'              data = dat)
##' }
##' @export
##'
ownfun <- function(fun, ...) {
  fun.name <- if (is.character(fun)) fun else deparse(substitute(fun))
  fun <- match.fun(fun)
  args <- list(...)
  if (length(args) == 0)
    stop("no extra arguments given; use the function itself in own().")
  if (is.null(names(args)) || any(names(args) == ""))
    stop("all extra arguments must be named, for example C = Bl.")
  bad <- setdiff(names(args), names(formals(fun)))
  if (length(bad) > 0)
    stop(paste0(fun.name, " has no argument(s) ", paste(bad, collapse = ", "), "."))
  if (any(names(args) %in% c("order", "kappa")))
    stop("order and kappa are supplied by asreml and cannot be bound.")
  function(order, kappa) do.call(fun, c(list(order, kappa), args))
}

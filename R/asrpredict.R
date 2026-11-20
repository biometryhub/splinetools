## predict for asreml fits using the fit's own options
##
##' Predict from an asreml fit using the options it was fitted with
##'
##' \code{predict} for an \code{asreml} fit refits the model (for
##' \code{maxit} iterations) using the \emph{current} session options of
##' \code{asreml.options()}, not those in force when the model was fitted,
##' although the fitted object records them in its \code{options}
##' component.  If an option that affects the model has been changed in
##' between, for example \code{knots}, which determines whether an
##' \code{spl()} term is of full rank, the predictions silently come from a
##' different model.
##'
##' \code{asrpredict} sets the options to those stored in the fit, calls
##' \code{predict}, and restores the session options afterwards (also on
##' error).  \code{\link{predcoef}} uses it.
##'
##' @title Predict from an asreml fit with its own options
##' @param object a fitted \code{asreml} object
##' @param ... arguments for \code{predict}, such as \code{classify},
##' \code{levels}, \code{vcov} and \code{maxit}
##' @return The result of \code{predict(object, ...)}.
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @seealso \code{\link{splcheck}}, \code{\link{predcoef}}
##' @examples
##' \dontrun{
##' asreml.options(knots = 100)
##' fm <- asreml(accel ~ 1 + times, random = ~ spl(times), data = mcycle)
##' asreml.options(knots = 50)
##' ## predict(fm, ...) would now refit spl() with 50 knots
##' p <- asrpredict(fm, classify = "times", maxit = 1)
##' }
##' @export
##'
asrpredict <- function(object, ...) {
    opts <- object$options
    if (is.list(opts) && length(opts) > 0 && "asreml" %in% loadedNamespaces()) {
        aso <- utils::getFromNamespace("asreml.options", "asreml")
        old <- aso()
        on.exit(try(do.call(aso, old), silent = TRUE), add = TRUE)
        ## asreml 4.3 stores options in the fit (denDF, wald, ...) that
        ## asreml.options() does not accept; set only the ones it knows
        opts <- opts[names(opts) %in% names(old)]
        ok <- try(do.call(aso, opts), silent = TRUE)
        if (inherits(ok, "try-error"))
            warning("could not restore the options of the fit; using the current options.",
                    call. = FALSE)
    }
    stats::predict(object, ...)
}

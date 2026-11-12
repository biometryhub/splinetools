## Checks for spl() terms in asreml models
##
## Internal: the spl() terms of an asreml fit, with their variable and k
.splterms <- function(asr) {
    f <- asr$formulae
    txt <- paste(vapply(f[intersect(c("fixed", "random", "residual"), names(f))],
                        function(z) paste(deparse(z, width.cutoff = 500L), collapse = " "),
                        character(1)), collapse = " ")
    m <- gregexpr("spl\\(\\s*[A-Za-z.][A-Za-z0-9._]*\\s*(,[^)]*)?\\)", txt)
    terms <- unique(regmatches(txt, m)[[1]])
    if (length(terms) == 0) return(NULL)
    var <- sub("^spl\\(\\s*([A-Za-z.][A-Za-z0-9._]*).*$", "\\1", terms)
    k <- vapply(terms, function(tt) {
        a <- sub("^spl\\(\\s*[A-Za-z.][A-Za-z0-9._]*\\s*,?", "", sub("\\)$", "", tt))
        a <- trimws(sub("^k\\s*=", "", trimws(a)))
        if (nzchar(a) && grepl("^[0-9]+$", a)) as.numeric(a) else NA_real_
    }, numeric(1))
    data.frame(term = terms, variable = var, k = unname(k), stringsAsFactors = FALSE)
}

## Internal: the data of an asreml fit
.asrdata <- function(asr, data = NULL) {
    if (!is.null(data)) return(data)
    d <- try(eval(asr$call$data, envir = globalenv()), silent = TRUE)
    if (inherits(d, "try-error") || !is.data.frame(d)) NULL else d
}

##' Check spl() terms in an asreml model
##'
##' Reports each \code{spl()} term of a fitted \code{asreml} model and
##' warns about two limitations that matter when the fitted curves, or
##' their derivatives, are used.
##'
##' \enumerate{
##' \item \emph{Predictions between the data values are linear.}  The
##' fitted curve of an \code{spl()} term is a natural cubic spline with
##' knots at the distinct values of the variable, but \code{predict} at
##' other values interpolates linearly between the values at the knots.
##' Curves predicted on a fine grid are therefore piecewise linear, and
##' their rates of change, maxima and the times at which these occur are
##' wrong.  Predict at the data values instead, and use
##' \code{\link{splinebasis}} with \code{QG(knots)} (or an
##' \code{\link{ncss}} object) to obtain the spline between them:
##' \code{\link{curvevalues}}, \code{\link{curvefeatures}} and
##' \code{\link{curvearea}} are then exact.
##' \item \emph{Full rank only by default.}  \code{spl(x)} has knots at the
##' distinct values of \code{x}, and is then exactly the natural cubic
##' smoothing spline (the same fit as \code{\link{ncss}} with \code{mbf}),
##' only when \code{k} is not given and \code{x} has at most
##' \code{asreml.options()$knots} distinct values (default 50).  With more
##' distinct values, or any explicit \code{k} (even one equal to the number
##' of distinct values), \code{asreml} uses equally spaced knots, and the
##' fitted curve is neither the NCSS through its values at the data nor a
##' natural cubic spline with those knots, so it cannot be reconstructed.
##' Set \code{asreml.options(knots = )} to at least the number of distinct
##' values for a full rank \code{spl()}, or use \code{\link{ncss}} (with
##' \code{nknots} for reduced rank) and \code{mbf}, whose form is known.
##' \item \emph{Options at prediction.}  \code{predict} refits the model
##' with the current \code{asreml.options()}, not the options stored in
##' the fit, so changing \code{knots} after fitting changes the
##' predictions.  \code{splcheck} warns if the current \code{knots} differs
##' from the fit's; \code{\link{asrpredict}} predicts with the fit's own
##' options.
##' }
##'
##' @title Check spl() terms in an asreml model
##' @param asr a fitted \code{asreml} object
##' @param data the data frame used for the fit; by default it is found
##' from the call
##' @param warn if \code{TRUE}, issue a warning when there are \code{spl()}
##' terms
##' @return Invisibly, a data frame with one row per \code{spl()} term: the
##' term, the variable, \code{k} as given, the number of distinct values,
##' the number of knots and whether the term is of full rank (knots at the
##' distinct values); \code{NULL} if there are none.
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @seealso \code{\link{splinebasis}}, \code{\link{predcoef}}
##' @export
##'
splcheck <- function(asr, data = NULL, warn = TRUE) {
    st <- .splinfo(asr, data)
    if (is.null(st)) {
        message("No spl() terms.")
        return(invisible(NULL))
    }
    if (warn && "asreml" %in% loadedNamespaces() && is.numeric(asr$options$knots)) {
        ko <- try(utils::getFromNamespace("asreml.options", "asreml")()$knots, silent = TRUE)
        if (!inherits(ko, "try-error") && is.numeric(ko) && ko != asr$options$knots)
            warning("the fit used asreml.options(knots = ", asr$options$knots,
                    ") but the current option is ", ko, "; predict() would refit with ", ko,
                    " knots.  Use asrpredict(), which uses the fit's own options.", call. = FALSE)
    }
    if (warn) {
        msg <- paste0("spl() term(s): ", paste(st$term, collapse = ", "), ".  ",
                      "predict() interpolates spl() curves linearly between the data values, ",
                      "so curves, rates and maxima predicted on a finer grid are wrong; ",
                      "predict at the data values and use splinebasis(QG(knots)) instead.")
        bad <- !st$full.rank
        if (any(bad, na.rm = TRUE))
            msg <- paste0(msg, "  Not full rank (", paste0(st$term[which(bad)], ": ",
                          st$knots[which(bad)], " equally spaced knots", collapse = "; "),
                          "): the curve is not the NCSS through its values at the data and ",
                          "cannot be reconstructed.  Omit k and set asreml.options(knots = ) to ",
                          "at least the number of distinct values, or use ncss() with mbf.")
        warning(msg, call. = FALSE)
    }
    invisible(st)
}

## Internal: spl() terms with their rank.  asreml uses knots at the distinct
## values of the variable only when k is not given and there are at most
## asreml.options()$knots (default 50) of them; otherwise (including any
## explicit k) it uses equally spaced knots.
.splinfo <- function(asr, data = NULL) {
    st <- .splterms(asr)
    if (is.null(st)) return(NULL)
    d <- .asrdata(asr, data)
    ## the knots option the model was fitted with (stored in the fit), else
    ## the current session option, else the asreml default
    kdef <- 50
    if (is.numeric(asr$options$knots)) {
        kdef <- asr$options$knots
    } else if ("asreml" %in% loadedNamespaces()) {
        ko <- try(utils::getFromNamespace("asreml.options", "asreml")()$knots, silent = TRUE)
        if (!inherits(ko, "try-error") && is.numeric(ko)) kdef <- ko
    }
    st$n.unique <- vapply(st$variable, function(v)
        if (!is.null(d) && v %in% names(d)) length(unique(stats::na.omit(d[[v]]))) else NA_real_,
        numeric(1))
    given <- !is.na(st$k) & st$k > 0
    st$knots <- ifelse(given, st$k, pmin(st$n.unique, kdef))
    st$full.rank <- !given & st$n.unique <= kdef
    rownames(st) <- NULL
    st
}

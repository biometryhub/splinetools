##  Variance components on the boundary in asreml fits
##
##' Release, or remove, variance components on the boundary of an asreml fit
##'
##' \code{asreml} fixes a variance parameter once an update takes it to its
##' boundary (reported with bound \code{"B"} in \code{summary(fit)$varcomp}),
##' or when the average information matrix is singular for it (\code{"S"}),
##' and does not free it again.  Such parameters are held at whatever value
##' they had, which is small but not always negligible, and they still enter
##' the variance matrices, and so the predictions, their standard errors and
##' the log-likelihood.  A fit can also stop on the wrong face of the
##' boundary: two fits of the same model that end with different
##' components on the boundary give different REML log-likelihoods.
##'
##' \code{asrrefit} releases the parameters on the boundary (value
##' \code{free}, constraint \code{"P"}), keeps every other parameter at its
##' estimate and refits, and repeats this until the REML log-likelihood
##' improves by less than \code{tol}.  A worse refit is never accepted.
##'
##' \code{asrreduce} then removes the components that remain on the boundary
##' (or singular): a term \code{at(f):g} keeps only the levels of \code{f}
##' with a positive variance, as \code{at(f, c(...)):g}, and other terms
##' with a single variance parameter are dropped.  Terms with structured
##' variance models (\code{str}, \code{own}, \code{fa}, ...) and the
##' residual are not changed, with one exception: an \code{own()} variance
##' function made by \code{\link{ownfun}} whose parameters are the
##' coefficients of a basis bound to it, such as \code{\link{varhet}},
##' named in \code{own}, or a variance function with the basis as the
##' default of an argument, such as \code{varhet(order, kappa, Bs = Bs.vh)}.
##' For these, the basis functions whose coefficients
##' are on the boundary are dropped, the reduced basis is bound to a new
##' function \code{<name>.r} (or \code{<name>.r2}, ... if that exists;
##' assigned in \code{envir}, so that the fits
##' using the original function are not affected), and the \code{own()}
##' term is changed to use it, with the remaining estimates as initial
##' values.  For other structured terms with parameters on the boundary, the
##' model may need simplifying by hand.  The reduced model is
##' refitted from the estimates of the full one, followed by
##' \code{asrrefit} in case a further component reaches the boundary; a
##' warning is given if its REML log-likelihood is still below that of the
##' full fit.  Components that are zero
##' contribute nothing to the log-likelihood, and parameters on the boundary
##' are not counted in information criteria such as those of
##' \code{lmmtools::icREML}, so the reduced fit is the same model without
##' the arbitrary fixed values.  Check that its log-likelihood is at least
##' that of the full fit; \code{asrrefit} can be applied to it again.
##'
##' Both functions refit by evaluating the call of \code{object} with new
##' starting values, in \code{envir}; the data and any \code{mbf} or
##' \code{own} objects must be found there (for \code{asreml}, in the
##' global environment).  The fit must have been made with \code{asreml} in
##' the current session's version of \code{asreml-R}.
##'
##' @title Release or remove variance components on the boundary
##' @param object a fitted \code{asreml} object
##' @param free the value at which parameters on the boundary are restarted
##' @param tol the improvement in the REML log-likelihood below which
##' \code{asrrefit} stops
##' @param maxpass the maximum number of refits
##' @param trace if \code{TRUE}, report each refit
##' @param codes the bound codes treated as removable by \code{asrreduce}
##' @param own for \code{asrreduce}, a named character vector: the names
##' of \code{own()} variance functions made by \code{\link{ownfun}} whose
##' parameters are coefficients of a basis, each with the name of the
##' argument holding the basis, for example \code{c(vh = "Bs")}
##' @param envir the environment in which the model is refitted
##' @return The refitted \code{asreml} object.  For \code{asrrefit} the
##' attribute \code{"refit"} is a data frame of the REML log-likelihood and
##' the number of parameters on the boundary after each refit; for
##' \code{asrreduce} the attribute \code{"removed"} lists the components
##' removed and the component \code{call} the reduced model.
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @seealso \code{\link{asrpredict}}
##' @examples
##' \dontrun{
##' fm <- asreml(...)
##' fm <- asrrefit(fm)       # release components on the boundary
##' fm <- asrreduce(fm)      # and remove those that stay there
##' ## with a varhet residual bound by vh <- ownfun(varhet, Bs = Bs.vh):
##' fm <- asrreduce(fm, own = c(vh = "Bs"))
##' attr(fm, "removed")
##' }
##' @export
asrrefit <- function(object, free = 0.02, tol = 1e-3, maxpass = 5, trace = TRUE,
                     envir = parent.frame()) {
    nb <- function(f) sum(.asrvarcomp(f)$bound %in% c("B", "S"))
    path <- data.frame(pass = 0, loglik = object$loglik, bound = nb(object))
    for (pass in seq_len(maxpass)) {
        sv <- .asrstart(object, envir)
        b <- sv$Constraint == "B"
        if (!any(b)) break
        sv$Value[b] <- free
        sv$Constraint[b] <- "P"
        new <- .asrfit(object, sv, envir)
        gain <- new$loglik - object$loglik
        path <- rbind(path, data.frame(pass = pass, loglik = new$loglik, bound = nb(new)))
        if (trace)
            message(sprintf("refit %d: REML log-likelihood %.4f (%+.4f), %d on the boundary",
                            pass, new$loglik, gain, nb(new)))
        if (gain > 0) object <- new
        if (gain < tol) break
    }
    attr(object, "refit") <- path
    object
}

##' @rdname asrrefit
##' @export
asrreduce <- function(object, codes = c("B", "S"), own = NULL, free = 0.02,
                      envir = parent.frame()) {
    v <- .asrvarcomp(object)
    rand <- object$formulae$random
    if (is.null(rand)) rand <- object$call$random
    labels <- attr(stats::terms(stats::as.formula(rand)), "term.labels")
    red <- .reducedterms(labels, rownames(v), v$bound, codes)
    cl <- as.list(object$call)
    removed <- red$removed
    if (length(red$removed) > 0)
        cl$random <- stats::as.formula(paste("~", paste(red$labels, collapse = " + ")),
                                       env = envir)
    ## own() variance functions whose parameters are coefficients of a basis
    ownobj <- character(0)
    for (fname in names(own)) {
        r <- .reduceown(cl, fname, own[[fname]], v, codes, envir)
        if (is.null(r)) next
        cl <- r$call
        removed <- c(removed, r$removed)
        ownobj <- c(ownobj, r$obj)
    }
    if (length(removed) == 0) return(object)
    ## starting values: the estimates of the full fit, matched by name,
    ## except for the parameters of reduced own() terms (set by their init)
    cl$G.param <- NULL
    cl$R.param <- NULL
    cl$start.values <- TRUE
    sv <- eval(as.call(cl), envir)$vparameters.table
    old <- .asrstart(object, envir)
    m <- match(sv$Component, old$Component)
    use <- !is.na(m) & !.ownrows(sv$Component, ownobj)
    sv$Value[use] <- old$Value[m[use]]
    sv$Constraint[use] <- old$Constraint[m[use]]
    sv$Value[sv$Constraint == "B"] <- free
    sv$Constraint[sv$Constraint == "B"] <- "P"
    cl$start.values <- NULL
    cl$G.param <- sv
    cl$R.param <- sv
    fit <- eval(as.call(cl), envir)
    k <- 0
    while (!isTRUE(fit$converge) && k < 3) {
        fit <- .asrfit(fit, .asrstart(fit, envir), envir)
        k <- k + 1
    }
    ## a component may reach the boundary in the reduced fit: release it
    fit <- asrrefit(fit, free = free, trace = FALSE, envir = envir)
    if (fit$loglik < object$loglik - 1e-3)
        warning(sprintf(paste("the reduced fit has a lower REML log-likelihood (%.4f)",
                              "than the full fit (%.4f)"), fit$loglik, object$loglik),
                call. = FALSE)
    attr(fit, "removed") <- removed
    fit
}

## rows of a parameter table belonging to own(obj, ...) terms: names ending
## in "!<obj>.<k>"
.ownrows <- function(comp, objs) {
    if (length(objs) == 0) return(rep(FALSE, length(comp)))
    suf <- sub("^.*!", "", comp)
    Reduce(`|`, lapply(objs, function(o) {
        startsWith(suf, paste0(o, ".")) & grepl("!", comp, fixed = TRUE) &
            grepl("^[0-9]+$", substring(suf, nchar(o) + 2))
    }))
}

## first own(..., "fname", ...) call in an expression
.findown <- function(e, fname) {
    if (!is.call(e)) return(NULL)
    if (identical(e[[1]], as.name("own")) && length(e) >= 3 && identical(e[[3]], fname))
        return(e)
    for (i in seq_along(e)[-1]) {
        if (identical(e[[i]], quote(expr = ))) next
        r <- .findown(e[[i]], fname)
        if (!is.null(r)) return(r)
    }
    NULL
}

## replace own(..., "fname", ...) in an expression by 'new'
.replaceown <- function(e, fname, new) {
    if (!is.call(e)) return(e)
    if (identical(e[[1]], as.name("own")) && length(e) >= 3 && identical(e[[3]], fname))
        return(new)
    for (i in seq_along(e)[-1]) {
        if (identical(e[[i]], quote(expr = ))) next
        e[[i]] <- .replaceown(e[[i]], fname, new)
    }
    e
}

## Reduce an own() term whose variance function 'fname' was made by ownfun()
## with a basis argument 'barg' (one column per parameter): drop the columns
## whose parameters are on the boundary, bind the reduced basis to a new
## function "<fname>.r" (assigned in envir) and change the own() call.
.reduceown <- function(cl, fname, barg, v, codes, envir) {
    where <- NULL
    for (part in c("random", "residual")) {
        if (!is.null(cl[[part]]) && !is.null(.findown(cl[[part]], fname))) {
            where <- part
            break
        }
    }
    if (is.null(where)) stop("no own(..., \"", fname, "\", ...) term in the model.\n")
    oc <- .findown(cl[[where]], fname)
    obj <- paste(deparse(oc[[2]]), collapse = "")
    comp <- rownames(v)
    sel <- .ownrows(comp, obj)
    k <- as.integer(sub("^.*\\.", "", comp[sel]))
    est <- v$component[sel][order(k)]
    bnd <- v$bound[sel][order(k)] %in% codes
    if (!any(bnd)) return(NULL)
    if (all(bnd)) stop("all parameters of own(..., \"", fname, "\") are on the boundary.\n")
    fn <- get(fname, envir = envir)
    fe <- environment(fn)
    if (!is.null(fe$fun) && !is.null(fe$args) && !is.null(fe$args[[barg]])) {
        f0 <- fe$fun                                   # made by ownfun()
        args <- fe$args
    } else if (barg %in% names(formals(fn)) &&
               !identical(formals(fn)[[barg]], quote(expr = ))) {
        f0 <- fn                                       # basis as a default argument
        args <- stats::setNames(list(eval(formals(fn)[[barg]], envir)), barg)
    } else stop(fname, " must be made by ownfun() with the basis bound to argument ",
                barg, ", or have a default for ", barg, ".\n")
    Bs <- as.matrix(args[[barg]])
    if (ncol(Bs) != length(est))
        stop("the basis of ", fname, " has ", ncol(Bs), " columns but the term has ",
             length(est), " parameters.\n")
    keep <- which(!bnd)
    args[[barg]] <- Bs[, keep, drop = FALSE]
    ## a new name, so that other fits using an earlier reduction are unaffected
    newname <- paste0(fname, ".r")
    i <- 1
    while (exists(newname, envir = envir, inherits = FALSE)) {
        i <- i + 1
        newname <- paste0(fname, ".r", i)
    }
    assign(newname, do.call(ownfun, c(list(f0), args)), envir = envir)
    ## own(obj, name, init, type, con): reduced init (the estimates), type, con
    a <- as.list(oc)
    nm <- names(a)
    if (is.null(nm)) nm <- rep("", length(a))
    pos <- function(arg, p) if (arg %in% nm) which(nm == arg) else p
    new <- oc
    new[[3]] <- newname
    new[[pos("init", 4)]] <- est[keep]
    for (arg in c("type", "con")) {
        p <- pos(arg, if (arg == "type") 5 else 6)
        if (p <= length(a)) new[[p]] <- eval(a[[p]], envir)[keep]
    }
    cl[[where]] <- stats::as.formula(.replaceown(cl[[where]], fname, new), env = envir)
    list(call = cl, obj = obj,
         removed = paste0("own(", fname, ") parameter ", which(bnd)))
}

## varcomp table of a fit
.asrvarcomp <- function(object) {
    v <- summary(object)$varcomp
    if (is.null(v$bound)) stop("summary(object)$varcomp has no 'bound' column.\n")
    v
}

## starting-value table at the current estimates
.asrstart <- function(object, envir) {
    cl <- as.list(object$call)
    cl$G.param <- object$G.param
    cl$R.param <- object$R.param
    cl$start.values <- TRUE
    eval(as.call(cl), envir)$vparameters.table
}

## refit with a starting-value table (a fresh call: update() does not apply
## a modified table)
.asrfit <- function(object, sv, envir) {
    cl <- as.list(object$call)
    cl$G.param <- sv
    cl$R.param <- sv
    cl$start.values <- NULL
    eval(as.call(cl), envir)
}

## The random terms without the components on the boundary.  labels: term
## labels of the random formula; comp, bound: varcomp names and bound codes.
.reducedterms <- function(labels, comp, bound, codes = c("B", "S")) {
    out <- removed <- character(0)
    gone <- comp[bound %in% codes]
    for (t in labels) {
        m <- regmatches(t, regexec("^at\\(([A-Za-z.][A-Za-z0-9._]*)\\)(:.+)$", t))[[1]]
        if (length(m) == 3) {                       # at(f):g with all levels
            fac <- m[2]; rest <- m[3]
            pre <- paste0("at(", fac, ", '")
            cc <- comp[startsWith(comp, pre) & endsWith(comp, paste0("')", rest))]
            keep <- setdiff(cc, gone)
            removed <- c(removed, intersect(cc, gone))
            if (length(keep) == 0) next
            lev <- substring(keep, nchar(pre) + 1, nchar(keep) - nchar(rest) - 2)
            out <- c(out, paste0("at(", fac, ", c(", paste0("'", lev, "'", collapse = ", "),
                                 "))", rest))
        } else if (t %in% gone) {
            removed <- c(removed, t)
        } else out <- c(out, t)
    }
    list(labels = out, removed = removed)
}

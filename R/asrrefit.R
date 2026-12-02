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
##' When releasing all of them together does not improve the fit (for
##' example when some are truly zero and \code{free} is large on the
##' scale of the other parameters of their term, so that the refit is thrown
##' far from the estimates), each is released alone in turn and the best
##' refit is kept.  For the adaptive B-spline of \code{\link{ownstart}}
##' this frees the one smoothing parameter that should be positive and
##' raises the REML log-likelihood from -495.8 to -492.4.  This costs one
##' refit for each parameter on the boundary, so it is done only when there
##' are at most \code{maxalone} of them; in large models with many
##' components that are truly zero it can take ten or more times as long
##' as the rest of \code{asrrefit} for a negligible gain.  Use
##' \code{maxalone = Inf} to always do it, or \code{maxalone = 0} never.
##'
##' \code{asrreduce} then removes the components that remain on the boundary
##' (or singular): a term \code{at(f):g}, or \code{at(f, levels):g} from an
##' earlier reduction, keeps only the levels of \code{f} with a positive
##' variance, as \code{at(f, c(...)):g}, and other terms with a single
##' variance parameter are dropped, whatever the order of the factors in
##' their name (\code{terms()} writes \code{Gen:mbf(zs)} as
##' \code{mbf(zs):Gen}).  Terms with structured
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
##' values.  Terms \code{diag(mbf(X))} (also \code{idh}, \code{ds}), an
##' adaptive basis with one variance for each basis function, are also
##' reduced: the columns of the \code{mbf} data frame of \code{X} whose
##' variances are on the boundary are dropped, the reduced data frame is
##' assigned in \code{envir} as \code{<cov>.r} (or \code{<cov>.r2}, ...),
##' the \code{mbf} list of the call is changed to use it, and an
##' \code{init} argument of the term is replaced by the remaining
##' estimates.  The \code{mbf} list must be written in the call (as
##' \code{asreml} requires).  For other structured terms with parameters on
##' the boundary, the model may need simplifying by hand.  The reduced model is
##' refitted once from the estimates of the full one (with up to three
##' further refits from its own estimates if it has not converged).
##' Parameters on the boundary that are not removed keep their values and
##' stay fixed, as in the full fit; nothing is released, so apply
##' \code{asrrefit} first.  \code{asrreduce} does not call \code{asrrefit}:
##' releasing parameters refits the model once for each of them, which
##' can take hours in large models.  If a component reaches the boundary
##' in the reduced fit that was not there in the full fit, a message says
##' so (with \code{trace = TRUE}), and \code{asrrefit} and
##' \code{asrreduce} can be applied again.  A warning is given if the
##' REML log-likelihood of the reduced fit is below that of the full fit.
##' asreml can leave a variance that is effectively zero constrained
##' positive rather than on the boundary (for example a variance of 6.7
##' among others of order \eqn{10^4}, with z-ratio 0.03); in a conditional
##' AIC it then counts as an estimated parameter.  By default
##' (\code{zero = 0.1}) such variances, those with z-ratio below
##' \code{zero}, are removed too, as long as this leaves the REML
##' log-likelihood unchanged (within \code{ztol}); otherwise they are
##' kept, with a warning.
##' Components that are zero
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
##' @param free the value at which \code{asrrefit} restarts parameters on
##' the boundary
##' @param tol the improvement in the REML log-likelihood below which
##' \code{asrrefit} stops
##' @param maxpass the maximum number of refits
##' @param maxalone the largest number of parameters on the boundary for
##' which each is released alone when releasing them together fails to
##' improve the fit
##' @param trace if \code{TRUE}, \code{asrrefit} reports each refit, and
##' \code{asrreduce} reports components that reach the boundary in the
##' reduced fit
##' @param codes the bound codes treated as removable by \code{asrreduce}
##' @param own for \code{asrreduce}, a named character vector: the names
##' of \code{own()} variance functions made by \code{\link{ownfun}} whose
##' parameters are coefficients of a basis, each with the name of the
##' argument holding the basis, for example \code{c(vh = "Bs")}
##' @param envir the environment in which the model is refitted
##' @param zero for \code{asrreduce}, variances constrained positive
##' (bound code \code{"P"}) with a z-ratio below \code{zero} are treated as
##' on the boundary and removed with them, provided the REML log-likelihood
##' of the reduced fit is within \code{ztol} of that of the full fit;
##' \code{NULL} or \code{0} turns this off
##' @param ztol the largest fall in the REML log-likelihood accepted when
##' near-zero variances are removed
##' @return The refitted \code{asreml} object.  For \code{asrrefit} the
##' attribute \code{"refit"} is a data frame of the REML log-likelihood and
##' the number of parameters on the boundary after each refit; for
##' \code{asrreduce} the attribute \code{"removed"} lists the components
##' removed, \code{"near.zero"} those of them removed as near-zero
##' variances rather than boundary components, and the component
##' \code{call} the reduced model.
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
##' ## an adaptive B-spline, random = ~ diag(mbf(Bs)) with
##' ## mbf = list(Bs = list(key = c("x", "x"), cov = "Bs.df")): the columns
##' ## of Bs.df with variances on the boundary are dropped (into Bs.df.r)
##' fm <- asrreduce(asrrefit(fm))
##' }
##' @export
asrrefit <- function(object, free = 0.02, tol = 1e-3, maxpass = 5, maxalone = 10,
                     trace = TRUE, envir = parent.frame()) {
    nb <- function(f) sum(.asrvarcomp(f)$bound %in% c("B", "S"))
    path <- data.frame(pass = 0, loglik = object$loglik, bound = nb(object))
    for (pass in seq_len(maxpass)) {
        sv <- .asrstart(object, envir)
        b <- which(sv$Constraint == "B")
        if (length(b) == 0) break
        ## refit with the parameters 'idx' released; asreml can abort from
        ## the released values ("too many exceptions"): an error is returned
        ## and treated as a refit that is not accepted
        release <- function(idx) {
            s <- sv
            s$Value[idx] <- free
            s$Constraint[idx] <- "P"
            tryCatch(.asrfit(object, s, envir), error = function(e) e)
        }
        gainof <- function(f) if (inherits(f, "error")) -Inf else f$loglik - object$loglik
        new <- release(b)
        if (gainof(new) < tol && length(b) > maxalone) {
            if (trace) message(sprintf(paste("refit %d: releasing the %d parameters together %s;",
                                             "more than maxalone = %d, so they are not released alone"),
                                       pass, length(b),
                                       if (inherits(new, "error")) "failed" else
                                           sprintf("gave %+.4f", gainof(new)), maxalone))
        } else if (gainof(new) < tol && length(b) > 1) {
            ## releasing all together failed or did not help: release each
            ## alone and keep the best
            if (trace) message(sprintf("refit %d: releasing the %d parameters together %s; releasing each alone",
                                       pass, length(b),
                                       if (inherits(new, "error")) "failed" else
                                           sprintf("gave %+.4f", gainof(new))))
            for (i in b) {
                cand <- release(i)
                if (gainof(cand) > gainof(new)) new <- cand
            }
        }
        if (inherits(new, "error")) {
            path <- rbind(path, data.frame(pass = pass, loglik = NA, bound = NA))
            if (trace) message(sprintf("refit %d failed (%s); the previous fit is kept",
                                       pass, conditionMessage(new)))
            break
        }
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
asrreduce <- function(object, codes = c("B", "S"), own = NULL, trace = TRUE,
                      envir = parent.frame(), zero = 0.1, ztol = 1e-3) {
    v <- .asrvarcomp(object)
    ## near-zero variances: asreml can leave a variance that is effectively
    ## zero constrained positive ("P") rather than on the boundary ("B");
    ## it then counts as an estimated parameter (about 2 in the plug-in term
    ## D of a conditional AIC).  Remove them with the boundary components,
    ## but only if the REML log-likelihood is unchanged (within ztol).
    if (!is.null(zero) && zero > 0 && !is.null(v$z.ratio)) {
        nz <- v$bound == "P" & is.finite(v$z.ratio) & v$z.ratio < zero
        if (any(nz)) {
            vz <- v
            vz$bound[nz] <- "Z"
            fit <- .asrreduce(object, vz, c(codes, "Z"), own, trace, envir, warn = FALSE)
            rz <- intersect(attr(fit, "removed"), rownames(v)[nz])
            if (length(rz) == 0 || fit$loglik >= object$loglik - ztol) {
                attr(fit, "near.zero") <- rz
                return(fit)
            }
            warning(sprintf(paste("removing the near-zero component(s) %s lowers the REML",
                                  "log-likelihood by %.4f; they are kept"),
                            paste(rz, collapse = ", "), object$loglik - fit$loglik),
                    call. = FALSE)
        }
    }
    fit <- .asrreduce(object, v, codes, own, trace, envir)
    attr(fit, "near.zero") <- character(0)
    fit
}

.asrreduce <- function(object, v, codes, own, trace, envir, warn = TRUE) {
    rand <- object$formulae$random
    if (is.null(rand)) rand <- object$call$random
    labels <- attr(stats::terms(stats::as.formula(rand)), "term.labels")
    red <- .reducedterms(labels, rownames(v), v$bound, codes)
    cl <- as.list(object$call)
    removed <- red$removed
    if (length(red$removed) > 0) {
        ## every random term removed: a model without random terms
        cl$random <- if (length(red$labels) == 0) NULL else
            stats::as.formula(paste("~", paste(red$labels, collapse = " + ")), env = envir)
    }
    ## own() variance functions whose parameters are coefficients of a basis
    ownobj <- character(0)
    for (fname in names(own)) {
        r <- .reduceown(cl, fname, own[[fname]], v, codes, envir)
        if (is.null(r)) next
        cl <- r$call
        removed <- c(removed, r$removed)
        ownobj <- c(ownobj, r$obj)
    }
    ## diag(mbf(X)) terms: drop the basis columns whose variances are on
    ## the boundary from the mbf data frame
    r <- .reducembf(cl, v, codes, envir)
    if (!is.null(r)) {
        cl <- r$call
        removed <- c(removed, r$removed)
    }
    if (length(removed) == 0) {
        attr(object, "removed") <- character(0)
        return(object)
    }
    ## starting values: the estimates of the full fit, matched by name,
    ## except for the parameters of reduced own() terms (set by their init).
    ## Their constraints are kept too, so parameters on the boundary that
    ## are not removed (in structured terms) stay fixed there, as in the
    ## full fit: the reduced fit is the full model without the removed
    ## components.  Nothing is released here: that is asrrefit's job, and
    ## releasing (refitting once per parameter) can take hours in large
    ## models.
    cl$G.param <- NULL
    cl$R.param <- NULL
    cl$start.values <- TRUE
    sv <- eval(as.call(cl), envir)$vparameters.table
    old <- .asrstart(object, envir)
    m <- match(sv$Component, old$Component)
    use <- !is.na(m) & !.ownrows(sv$Component, ownobj)
    sv$Value[use] <- old$Value[m[use]]
    sv$Constraint[use] <- old$Constraint[m[use]]
    cl$start.values <- NULL
    cl$G.param <- sv
    cl$R.param <- sv
    fit <- eval(as.call(cl), envir)
    k <- 0
    while (!isTRUE(fit$converge) && k < 3) {
        fit <- .asrfit(fit, .asrstart(fit, envir), envir)
        k <- k + 1
    }
    if (trace) {
        vr <- .asrvarcomp(fit)
        new <- setdiff(rownames(vr)[vr$bound %in% codes],
                       rownames(v)[v$bound %in% codes])
        if (length(new))
            message("on the boundary in the reduced fit, not in the full fit: ",
                    paste(new, collapse = ", "),
                    "; use asrrefit() and asrreduce() again if needed")
    }
    if (warn && fit$loglik < object$loglik - 1e-3)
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

## all diag(mbf(X), ...) (or idh(), ds()) calls in an expression
.finddiagmbf <- function(e, acc = list()) {
    if (!is.call(e)) return(acc)
    f <- e[[1]]
    if (is.name(f) && as.character(f) %in% c("diag", "idh", "ds") && length(e) >= 2 &&
        is.call(e[[2]]) && identical(e[[2]][[1]], as.name("mbf")))
        return(c(acc, list(e)))
    for (i in seq_along(e)[-1]) {
        if (identical(e[[i]], quote(expr = ))) next
        acc <- .finddiagmbf(e[[i]], acc)
    }
    acc
}

## replace the call 'old' in an expression by 'new'
.replacecall <- function(e, old, new) {
    if (identical(e, old)) return(new)
    if (!is.call(e)) return(e)
    for (i in seq_along(e)[-1]) {
        if (identical(e[[i]], quote(expr = ))) next
        e[[i]] <- .replacecall(e[[i]], old, new)
    }
    e
}

## a name not yet used in envir: "<name>.r", "<name>.r2", ...
.newname <- function(name, envir) {
    new <- paste0(name, ".r")
    i <- 1
    while (exists(new, envir = envir, inherits = FALSE)) {
        i <- i + 1
        new <- paste0(name, ".r", i)
    }
    new
}

## Reduce diag(mbf(X)) terms (an adaptive basis: one variance per basis
## function).  The variance of column 'col' of the mbf data frame of X is
## the component "mbf(X)!mbf(X)_col".  Columns whose variances are on the
## boundary are dropped: the reduced data frame is assigned in envir as
## "<cov>.r" (so fits using the original are unaffected), the mbf list of
## the call is changed to use it, and an init= argument of the term is
## replaced by the remaining estimates.
.reducembf <- function(cl, v, codes, envir) {
    if (is.null(cl$random) || is.null(cl$mbf)) return(NULL)
    tms <- .finddiagmbf(cl$random)
    if (length(tms) == 0) return(NULL)
    comp <- rownames(v)
    removed <- character(0)
    rnd <- cl$random
    for (tm in tms) {
        X <- paste(deparse(tm[[2]][[2]]), collapse = "")
        mb <- cl$mbf
        j <- which(names(mb) == X)
        if (length(j) != 1) next
        spec <- eval(mb[[j]], envir)
        df <- get(spec$cov, envir = envir)
        pre <- paste0("mbf(", X, ")!mbf(", X, ")_")
        sel <- startsWith(comp, pre)
        cols <- substring(comp[sel], nchar(pre) + 1)
        if (!all(cols %in% names(df)))
            stop("the components of diag(mbf(", X, ")) do not match the columns of ",
                 spec$cov, ".\n")
        bnd <- v$bound[sel] %in% codes
        if (!any(bnd)) next
        if (all(bnd))
            stop("all variances of diag(mbf(", X, ")) are on the boundary.\n")
        newname <- .newname(spec$cov, envir)
        assign(newname, df[, !(names(df) %in% cols[bnd]), drop = FALSE], envir = envir)
        sp <- mb[[j]]
        k <- which(names(sp) == "cov")
        sp[[k]] <- newname
        mb[[j]] <- sp
        cl$mbf <- mb
        if ("init" %in% names(tm)) {
            new <- tm
            new[["init"]] <- v$component[sel][!bnd]
            rnd <- .replacecall(rnd, tm, new)
        }
        removed <- c(removed, comp[sel][bnd])
    }
    if (length(removed) == 0) return(NULL)
    cl$random <- stats::as.formula(rnd, env = envir)
    list(call = cl, removed = removed)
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
## An at() term, at(f):g or at(f, levels):g (levels by name or number), is
## rebuilt from the levels of its components that are not on the boundary;
## asreml names those components at(f, 'level'):g in both cases.  Other
## terms are matched to components whatever the order of their factors:
## terms() writes Gen:mbf(zs) as mbf(zs):Gen, asreml keeps Gen:mbf(zs).
.reducedterms <- function(labels, comp, bound, codes = c("B", "S")) {
    out <- removed <- character(0)
    gone <- comp[bound %in% codes]
    for (t in labels) {
        a <- .atterm(t)
        if (!is.null(a)) {
            pre <- paste0("at(", a$fac, ", '")
            cc <- comp[startsWith(comp, pre) & endsWith(comp, paste0("')", a$rest))]
            if (length(cc) == 0) { out <- c(out, t); next }
            keep <- setdiff(cc, gone)
            removed <- c(removed, intersect(cc, gone))
            if (length(keep) == 0) next
            if (length(keep) == length(cc)) { out <- c(out, t); next }
            lev <- substring(keep, nchar(pre) + 1, nchar(keep) - nchar(a$rest) - 2)
            out <- c(out, paste0("at(", a$fac, ", c(", paste0("'", lev, "'", collapse = ", "),
                                 "))", a$rest))
        } else {
            g <- gone[.normterm(gone) == .normterm(t)]
            if (length(g)) removed <- c(removed, g[1]) else out <- c(out, t)
        }
    }
    list(labels = out, removed = removed)
}

## at(f):g or at(f, ...):g split into the factor f and the rest ":g"; NULL
## for other terms.  The closing parenthesis of at() is found by counting.
.atterm <- function(t) {
    if (!startsWith(t, "at(")) return(NULL)
    ch <- strsplit(t, "", fixed = TRUE)[[1]]
    depth <- 0
    for (i in seq_along(ch)) {
        if (ch[i] == "(") depth <- depth + 1
        else if (ch[i] == ")") { depth <- depth - 1; if (depth == 0) break }
    }
    if (depth != 0 || i == length(ch) || ch[i + 1] != ":") return(NULL)
    inner <- substring(t, 4, i - 1)
    fac <- trimws(strsplit(inner, ",", fixed = TRUE)[[1]][1])
    list(fac = fac, rest = substring(t, i + 1))
}

## A term name with its factors in a fixed order (only for terms without
## parentheses that hold ":", which is every term .reducedterms compares).
.normterm <- function(x) vapply(strsplit(x, ":", fixed = TRUE),
                                function(p) paste(sort(p), collapse = ":"), "")

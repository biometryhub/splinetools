## Joint prediction error variance of effects, from the coefficient matrix
## of the mixed model equations (asreml 4.3 or later, Cmatrix = TRUE)
##
##' Joint prediction error variance of effects from the coefficient matrix
##'
##' Finds the estimated effects of any set of model terms, fixed or random,
##' and their joint prediction error variance (PEV) matrix, from the
##' coefficient matrix \eqn{C} of the mixed model equations.  \code{asreml}
##' (version 4.3 or later) returns \eqn{C} in full with
##' \code{asreml.options(Cmatrix = TRUE)}, whereas the parts of \eqn{C^{-1}}
##' it returns (\code{Cfixed}, \code{Csparse}, \code{Cinv}) lack the blocks
##' between terms.  The required columns of \eqn{C^{-1}} are found by a
##' sparse Cholesky factorisation of \eqn{C}; the PEV matrix is
##' \code{sigma2} times that block.
##'
##' Without \code{design}, the effects of \code{terms} are returned.
##'
##' With \code{design}, the curves of each level of \code{factor} (usually
##' genotype) are formed, at the values \eqn{x} at which the matrices in
##' \code{design} are evaluated: \code{design} is a named list with an
##' element for each model term in the curves, the matrix of that term's
##' basis functions at \eqn{x} (one row per value, one column per effect;
##' for a term involving \code{factor}, one column per effect of a level).
##' For example, for total curves from a model with fixed \code{1 + ds},
##' random \code{mbf(zs) + Gen:mbf(as)}:
##' \code{list("(Intercept)" = 1, ds = x, "mbf(zs)" = Z, "Gen:mbf(as)" = A)},
##' where \code{Z} and \code{A} are the \code{mbf} covariates at \eqn{x}
##' (scalars and vectors are recycled to columns).  Terms involving
##' \code{factor} give each level its own curve; the other terms are common
##' to all levels.  Leave out the terms that are not part of the curves.
##' This is the same as \code{\link{predcoef}} but without \code{predict}:
##' the values of \eqn{x} need not be in the data, and there is no limit on
##' the dimension of the basis.
##'
##' @title Joint prediction error variance of effects from the coefficient matrix
##' @param asr a fitted \code{asreml} object, fitted with
##' \code{asreml.options(Cmatrix = TRUE)}
##' @param terms the model terms whose effects are wanted, as in
##' \code{names(asr$noeff)}, for example \code{c("(Intercept)", "ds",
##' "mbf(zs)", "Gen:mbf(as)")}; not used with \code{design}
##' @param factor the factor whose levels have separate curves (with
##' \code{design})
##' @param design \code{NULL}, or a named list of basis matrices, one for
##' each term in the curves (see Details)
##' @param basis with \code{design}: \code{NULL} for the curves' values at
##' \eqn{x}, or a matrix of basis functions at \eqn{x} (one row per value)
##' for the curves' coefficients on that basis, as from
##' \code{\link{predcoef}}, for example \code{tb$fun(x)} for a
##' \code{\link{splinebasis}} \code{tb}
##' @param envir the environment in which to find the data and the
##' \code{mbf} covariate data frames named in the call (used only when the
##' fit has a design matrix)
##' @return Without \code{design}, a list with \code{coef}, the named vector
##' of effects, \code{vcov}, their PEV matrix, and \code{term}, the term of
##' each effect.  With \code{design}, a list with \code{coef}, a matrix with
##' one row per level of \code{factor} and one column per value of \eqn{x}
##' (or per basis function), and \code{vcov}, its PEV matrix, whose rows and
##' columns are the levels in turn, with the values (or basis functions)
##' within each, as from \code{\link{predcoef}}.
##' @note The effects are matched to terms through \code{asr$noeff}.  A model
##' with a singular relationship matrix (\code{singG = "PSD"}) has extra
##' constraint equations in \eqn{C} and is not handled.
##'
##' In some models with a \code{str()} term, asreml (4.2 and 4.3) labels
##' the effects wrongly: the values in \code{coefficients$random}, the rows
##' of \code{Cmatrix} and the columns of the design matrix are consistent
##' with each other, but their labels are displaced (see
##' \code{\link{gencoef}}).  A model with a \code{str()} term must therefore
##' be fitted with \code{asreml.options(design = TRUE)} as well: the effects
##' of the terms wanted are then identified from the content of their
##' design matrix columns (factor and \code{at()} indicators, \code{mbf()}
##' covariates, numeric covariates and their products), not from their
##' labels, and a message reports any labels corrected.  The components of a
##' \code{str()} term are given as separate terms, for example \code{Gen}
##' and \code{Gen:ds} for \code{str(~ Gen + Gen:ds, ...)}.  This needs the
##' data and the \code{mbf} covariate data frames, found from the call in
##' \code{envir}.
##' @seealso \code{\link{predcoef}}, \code{\link{curvefeatures}}, \code{\link{rrarea}}
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
asrpev <- function(asr, terms = NULL, factor = "Gen", design = NULL, basis = NULL,
                   envir = parent.frame()) {
    C <- asr$Cmatrix
    if (is.null(C))
        stop("the fit has no Cmatrix; refit with asreml.options(Cmatrix = TRUE) ",
             "(asreml 4.3 or later).\n")
    want <- if (is.null(design)) terms else names(design)
    if (is.null(asr$design) && any(grepl("+", names(asr$noeff), fixed = TRUE)))
        stop("the model has a str() term, and asreml may then label the effects wrongly: ",
             "refit with asreml.options(design = TRUE), so that the effects can be ",
             "identified from the design matrix.\n")
    if (!is.null(asr$design)) {
        eff <- .contenteffects(asr, C, want, envir)
    } else eff <- .asreffects(asr, C)
    if (is.null(design)) {
        if (is.null(terms)) stop("give terms, or design.\n")
        bad <- setdiff(terms, eff$term)
        if (length(bad) > 0)
            stop("terms not in the model: ", paste(bad, collapse = ", "),
                 "; the terms are ", paste(unique(eff$term), collapse = ", "), ".\n")
        S <- which(eff$term %in% terms)
        V <- .Cinvblock(C, S) * asr$sigma2
        dimnames(V) <- list(eff$label[S], eff$label[S])
        return(list(coef = stats::setNames(eff$value[S], eff$label[S]), vcov = V,
                    term = eff$term[S]))
    }
    if (is.null(names(design)) || any(names(design) == ""))
        stop("design must be a named list, one element for each term.\n")
    bad <- setdiff(names(design), eff$term)
    if (length(bad) > 0)
        stop("terms in design not in the model: ", paste(bad, collapse = ", "),
             "; the terms are ", paste(unique(eff$term), collapse = ", "), ".\n")
    m <- max(vapply(design, NROW, numeric(1)))
    design <- lapply(design, function(d) {
        d <- as.matrix(d)
        if (nrow(d) == 1 && m > 1) d <- d[rep(1, m), , drop = FALSE]
        if (nrow(d) != m) stop("the matrices in design must have the same number of rows.\n")
        d
    })
    ftm <- names(design)[.hasfactor(names(design), factor)]
    if (length(ftm) == 0) stop("no term in design involves ", factor, ".\n")
    if (any(grepl("+", ftm, fixed = TRUE)))
        stop("str() terms (", paste(ftm[grepl("+", ftm, fixed = TRUE)], collapse = ", "),
             ") cannot be used as a whole: give their component terms ",
             "(fitted with asreml.options(design = TRUE)).\n")

    ## the columns of L (rows: level x value) for each term
    rows <- cols <- vals <- list(); S <- integer(0); levs <- NULL
    parts <- list()
    for (tm in names(design)) {
        idx <- which(eff$term == tm)
        d <- design[[tm]]
        if (tm %in% ftm) {
            pl <- .levelsplit(eff$label[idx], tm, factor)
            if (is.null(levs)) levs <- unique(pl$level)
            if (!setequal(unique(pl$level), levs))
                stop("the terms in design involving ", factor, " have different levels.\n")
            keys <- unique(pl$key)
            if (length(keys) != ncol(d))
                stop("term ", tm, " has ", length(keys), " effects for each level of ", factor,
                     " but its design matrix has ", ncol(d), " columns.\n")
            parts[[tm]] <- list(idx = idx, level = match(pl$level, levs), col = match(pl$key, keys))
        } else {
            if (length(idx) != ncol(d))
                stop("term ", tm, " has ", length(idx), " effects but its design matrix has ",
                     ncol(d), " columns.\n")
            parts[[tm]] <- list(idx = idx)
        }
        S <- c(S, idx)
    }
    G <- length(levs); pos <- match(seq_along(eff$label), S)
    trip <- lapply(names(design), function(tm) {
        p <- parts[[tm]]; d <- design[[tm]]
        if (is.null(p$level)) {                       # common to all levels
            r <- rep(seq_len(G * m), times = ncol(d))
            cc <- rep(pos[p$idx], each = G * m)
            v <- as.vector(d[rep(seq_len(m), G), , drop = FALSE])
        } else {                                      # each level its own effects
            k <- length(p$idx)
            r <- (rep(p$level, each = m) - 1) * m + rep(seq_len(m), k)
            cc <- rep(pos[p$idx], each = m)
            v <- d[cbind(rep(seq_len(m), k), rep(p$col, each = m))]
        }
        cbind(r, cc, v)
    })
    trip <- do.call(rbind, trip)
    L <- Matrix::sparseMatrix(i = trip[, 1], j = trip[, 2], x = trip[, 3], dims = c(G * m, length(S)))
    if (!is.null(basis)) {
        basis <- as.matrix(basis)
        if (nrow(basis) != m) stop("basis must have one row for each row of the design matrices.\n")
        if (qr(basis)$rank < ncol(basis)) stop("basis does not have full column rank at x.\n")
        P <- solve(crossprod(basis), t(basis))       # q x m: values -> coefficients
        M <- kronecker(Matrix::Diagonal(G), P) %*% L
    } else M <- L
    M <- as.matrix(M)
    VS <- .Cinvblock(C, S) * asr$sigma2
    fit <- drop(M %*% eff$value[S])
    V <- M %*% VS %*% t(M)
    q <- if (is.null(basis)) m else ncol(basis)
    nm <- if (!is.null(basis) && !is.null(colnames(basis))) colnames(basis) else
        if (is.null(basis)) rownames(design[[1]]) else NULL
    coef <- matrix(fit, nrow = G, byrow = TRUE, dimnames = list(levs, nm))
    if (!is.null(basis)) {
        vals <- drop(L %*% eff$value[S])
        resid <- max(abs(as.vector(t(coef %*% t(basis))) - vals))
        if (resid > 1e-6 * max(1, max(abs(vals))))
            warning("the curves are not exactly in the span of the basis (max residual ",
                    signif(resid, 3), "); check the basis.\n")
    }
    list(coef = coef, vcov = (V + t(V)) / 2)
}

## The effects in the order of C, with their terms and values
.asreffects <- function(asr, C) {
    lab <- rownames(C)
    ne <- asr$noeff
    if (is.null(lab) || sum(ne) != length(lab))
        stop("cannot match the rows of Cmatrix to the model terms (", length(lab),
             " rows, ", sum(ne), " effects); constraint equations (singG) are not handled.\n")
    term <- rep(names(ne), ne)
    val <- c(stats::setNames(asr$coefficients$fixed[, 1], rownames(asr$coefficients$fixed)),
             stats::setNames(asr$coefficients$random[, 1], rownames(asr$coefficients$random)))
    if (!is.null(asr$coefficients$sparse))
        val <- c(val, stats::setNames(asr$coefficients$sparse[, 1], rownames(asr$coefficients$sparse)))
    if (length(val) == length(lab) && identical(names(val), lab)) value <- unname(val) else {
        i <- match(lab, names(val))
        if (anyNA(i) || anyDuplicated(names(val)))
            stop("cannot match the rows of Cmatrix to the coefficients.\n")
        value <- unname(val[i])
    }
    ## the term of each effect should name it: check a token of each term
    ok <- mapply(function(t, l) {
        tok <- strsplit(gsub("[\"']", "", t), "[^A-Za-z0-9._]+")[[1]]
        tok <- tok[nzchar(tok) & !tok %in% c("at", "mbf", "own", "Intercept")]
        length(tok) == 0 || any(vapply(tok, grepl, logical(1), x = l, fixed = TRUE))
    }, term, lab)
    if (!all(ok))
        stop("the rows of Cmatrix do not follow the order of noeff (for example ",
             lab[which(!ok)[1]], " in term ", term[which(!ok)[1]], ").\n")
    list(label = lab, term = term, value = value)
}

## The effects in the order of C, identified from the design matrix
## (asreml.options(design = TRUE)) rather than from asreml's labels, which are
## wrong for some models with a str() term (asreml 4.2 and 4.3). The design
## matrix and C carry the same labels, so a design column maps to a row of C
## by its label even when that label is wrong; the column's content then gives
## the effect's true identity. Each label of the wanted terms is turned into
## the column it implies (factor indicators, at() indicators, mbf() covariate
## columns, numeric covariates and their products) and found in the design
## matrix. Values are taken by position, as they are stored with C.
.contenteffects <- function(asr, C, terms, envir) {
    W <- asr$design
    lab <- rownames(C)
    p <- match(colnames(W), lab)
    if (is.null(lab) || anyNA(p) || anyDuplicated(p) || ncol(W) != length(lab))
        stop("the columns of the design matrix do not match the rows of Cmatrix.\n")
    data <- eval(asr$call$data, envir)
    if (nrow(W) != nrow(data))
        stop("the design matrix has ", nrow(W), " rows but the data have ", nrow(data), ".\n")
    mbf <- if (is.null(asr$call$mbf)) list() else eval(asr$call$mbf, envir)
    val <- c(stats::setNames(asr$coefficients$fixed[, 1], rownames(asr$coefficients$fixed)),
             stats::setNames(asr$coefficients$random[, 1], rownames(asr$coefficients$random)))
    if (!is.null(asr$coefficients$sparse))
        val <- c(val, stats::setNames(asr$coefficients$sparse[, 1], rownames(asr$coefficients$sparse)))
    i <- match(lab, names(val))
    if (anyNA(i) || anyDuplicated(names(val)))
        stop("cannot match the rows of Cmatrix to the coefficients.\n")
    value <- unname(val[i])
    term <- vapply(lab, .labterm, character(1), USE.NAMES = FALSE)
    todo <- which(term %in% terms)
    if (length(todo) == 0) return(list(label = lab, term = term, value = value))
    r <- 1 + cos(sqrt(2) * seq_len(nrow(W)))               # fingerprint weights (no RNG)
    fW <- as.vector(Matrix::crossprod(W, r))
    newlab <- lab; used <- logical(ncol(W)); nfail <- character(0)
    for (k in todo) {
        e <- .labcolumn(lab[k], data, mbf, envir)
        if (is.null(e)) { nfail <- c(nfail, lab[k]); next }
        fe <- sum(e * r); tol <- 1e-8 * max(1, abs(fe))
        cand <- which(abs(fW - fe) < tol & !used)
        cand <- cand[vapply(cand, function(j) max(abs(W[, j] - e)) < 1e-8 * max(1, max(abs(e))),
                            logical(1))]
        if (length(cand) == 0) { nfail <- c(nfail, lab[k]); next }
        j <- if (any(colnames(W)[cand] == lab[k])) cand[colnames(W)[cand] == lab[k]][1] else cand[1]
        used[j] <- TRUE
        newlab[p[j]] <- lab[k]
    }
    if (length(nfail))
        stop("cannot identify the effects ", paste(utils::head(nfail, 3), collapse = ", "),
             if (length(nfail) > 3) ", ..." else "", " from the design matrix.\n")
    ## positions that lost a wanted label without receiving one
    moved <- setdiff(which(lab %in% lab[todo]), p[used])
    newlab[moved] <- paste0("?", lab[moved])
    nwrong <- sum(newlab != lab)
    if (nwrong > 0)
        message("asrpev: asreml's labels were wrong for ", nwrong,
                " effects; the effects were identified from the design matrix.")
    list(label = newlab, term = vapply(newlab, .labterm, character(1), USE.NAMES = FALSE),
         value = value)
}

## The term of an effect label: "Gen_2878:mbf(as)_ds.1" -> "Gen:mbf(as)"
.labterm <- function(l) {
    comp <- strsplit(l, ":", fixed = TRUE)[[1]]
    paste(ifelse(startsWith(comp, "at("), comp, sub("_.*$", "", comp)), collapse = ":")
}

## The design column implied by an effect label, or NULL if it cannot be built
.labcolumn <- function(l, data, mbf, envir) {
    v <- rep(1, nrow(data))
    for (cc in strsplit(l, ":", fixed = TRUE)[[1]]) {
        if (cc == "(Intercept)") next
        if (startsWith(cc, "mbf(")) {
            nm <- sub("^mbf[(]([^)]*)[)].*$", "\\1", cc)
            col <- sub("^mbf[(][^)]*[)]_", "", cc)
            sp <- mbf[[nm]]
            if (is.null(sp)) return(NULL)
            B <- if (is.character(sp$cov)) get(sp$cov, envir = envir) else sp$cov
            if (!col %in% names(B)) return(NULL)
            rr <- match(data[[sp$key[1]]], B[[sp$key[2]]])
            x <- B[[col]][rr]; x[is.na(x)] <- 0
            v <- v * x
        } else if (startsWith(cc, "at(")) {
            f <- sub("^at[(] *([^, ]+) *,.*$", "\\1", cc)
            lev <- sub("^at[(][^,]+, *['\"]?([^'\"]*)['\"]? *[)]$", "\\1", cc)
            if (!f %in% names(data)) return(NULL)
            v <- v * (as.character(data[[f]]) == lev)
        } else {
            nms <- names(data)
            hit <- nms[cc == nms | startsWith(cc, paste0(nms, "_"))]
            if (length(hit) == 0) return(NULL)
            nm <- hit[which.max(nchar(hit))]
            if (cc == nm) {
                if (!is.numeric(data[[nm]])) return(NULL)
                v <- v * data[[nm]]
            } else v <- v * (as.character(data[[nm]]) == substring(cc, nchar(nm) + 2))
        }
    }
    v
}

## The level of factor and the rest of the label, for the effects of a term
## such as "Gen:mbf(as)" (labels "Gen_2878:mbf(as)_ds.1"); the level is
## taken literally, so it may contain any characters except ':'
.levelsplit <- function(labels, term, factor) {
    comp <- strsplit(term, ":", fixed = TRUE)[[1]]
    k <- which(comp == factor)
    if (length(k) != 1) stop("cannot find ", factor, " in term ", term, ".\n")
    sp <- strsplit(labels, ":", fixed = TRUE)
    if (any(lengths(sp) != length(comp)))
        stop("cannot split the effects of ", term, " into levels (a level containing ':'?).\n")
    pre <- paste0(factor, "_")
    fk <- vapply(sp, `[`, character(1), k)
    if (!all(startsWith(fk, pre))) stop("unexpected effect names in ", term, ".\n")
    list(level = substring(fk, nchar(pre) + 1),
         key = vapply(sp, function(s) paste(s[-k], collapse = ":"), character(1)))
}

## Columns S of the inverse of the sparse symmetric matrix C, rows S
.Cinvblock <- function(C, S) {
    ch <- tryCatch(Matrix::Cholesky(C), error = function(e)
        stop("Cmatrix is not positive definite (", conditionMessage(e), ").\n", call. = FALSE))
    E <- Matrix::sparseMatrix(i = S, j = seq_along(S), x = 1, dims = c(nrow(C), length(S)))
    V <- as.matrix(Matrix::solve(ch, E))[S, , drop = FALSE]
    V <- (V + t(V)) / 2
    dimnames(V) <- list(rownames(C)[S], rownames(C)[S])
    V
}

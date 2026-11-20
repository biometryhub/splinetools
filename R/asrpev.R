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
##' @return Without \code{design}, a list with \code{coef}, the named vector
##' of effects, \code{vcov}, their PEV matrix, and \code{term}, the term of
##' each effect.  With \code{design}, a list with \code{coef}, a matrix with
##' one row per level of \code{factor} and one column per value of \eqn{x}
##' (or per basis function), and \code{vcov}, its PEV matrix, whose rows and
##' columns are the levels in turn, with the values (or basis functions)
##' within each, as from \code{\link{predcoef}}.
##' @note The effects are matched to terms through \code{asr$noeff}.  A model
##' with a singular relationship matrix (\code{singG = "PSD"}) has extra
##' constraint equations in \eqn{C} and is not handled.  The effects of a
##' \code{str()} term are not stored in an order that matches their names
##' (see \code{\link{gencoef}}), so \code{str()} terms are not allowed with
##' \code{design}.
##' @seealso \code{\link{predcoef}}, \code{\link{curvefeatures}}, \code{\link{rrarea}}
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
asrpev <- function(asr, terms = NULL, factor = "Gen", design = NULL, basis = NULL) {
    C <- asr$Cmatrix
    if (is.null(C))
        stop("the fit has no Cmatrix; refit with asreml.options(Cmatrix = TRUE) ",
             "(asreml 4.3 or later).\n")
    eff <- .asreffects(asr, C)
    if (is.null(design)) {
        if (is.null(terms)) stop("give terms, or design.\n")
        bad <- setdiff(terms, eff$term)
        if (length(bad) > 0)
            stop("terms not in the model: ", paste(bad, collapse = ", "),
                 "; the terms are ", paste(unique(eff$term), collapse = ", "), ".\n")
        S <- which(eff$term %in% terms)
        V <- .Cinvblock(C, S) * asr$sigma2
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
             ") cannot be used: their effects do not match their names.\n")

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

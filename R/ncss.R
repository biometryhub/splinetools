## Construct a mixed model natural cubic smoothing spline random component
## object
##
##' Construct a mixed model NCSS random component object
##'
##' This function constructs a NCSS object for the
##' random component of the mixed model formulation of a NCSS
##' @title NCSS random component object
##' @param x the values for forming the NCSS
##' @param xl left hand knot point
##' @param xr right hand knot point
##' @param knots a vector of knot points, by default the length of unique values
##' in x.  Can be used to define a reduced rank cubic spline
##' @param nknots  This argument also allows for reduced rank cubic spline.
##' The default is the length of knots.
##' @param xname the name of the indexing variable for the mbf key
##' @return A list consisting of
##' \enumerate{
##' \item the name of the indexing variable, \code{xname}
##' \item the number of knots \code{nknots}
##' \item a \code{QG} object, with the \code{knots}, separations \code{hi},
##' and matrices \code{Q} and \code{G}
##' \item \code{Zsa} a data frame for adaptive NCSS fitting to be used with
##' mbf
##' \item \code{Zs} a data frame for NCSS fitting to be used with mbf
##' \item \code{maxZs} the scaling (divisor) used for \code{Zs}
##' \item matrices \code{A} and \code{V} used to construct a reduced rank
##' NCSS design matrix (these are 0 if a full rank NCSS is constructed)}
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
ncss <- function(x, xl=min(x), xr=max(x), knots=sort(unique(x)), nknots = length(knots), xname) {
    ## Generate a data frame with x and NCS-spline Z matrix
    ##
    ## Q and G for splines
    ##
    ## Silverman and Green (1993), chapter 2
    ##
    xs <- sort(unique(x))
    xx <- knots
    if(nknots != length(knots)) {
        knots <- seq(xl, xr, length.out = nknots)
        xx <- sort(unique(knots))
    }
    QG.obj <- splinetools::QG(xx)
    G <- QG.obj$G
    attr(G, "INVERSE") <- TRUE
    Q  <- QG.obj$Q
    Delta <- Q %*% solve(t(Q) %*% Q)
    hi <- QG.obj$hi
    svdG <- svd(G)
    Gh <- svdG$u %*% (sqrt(svdG$d) * t(svdG$v))
    Zs <- Delta %*% Gh
    Zsa <- Delta
    A <- V <- numeric(0)
    nk <- length(xx)
    if (!isTRUE(all.equal(xs, xx))) {
        ## Reduced rank: the values at the data points follow from the values g
        ## and second derivatives gamma at the knots (Green and Silverman,
        ## 1994, section 2.1), g(x) = A g + V gamma, with gamma = G^{-1} Q'g.
        ## In the mixed model Q'g = v = G^{1/2} u, so gamma = G^{-1/2} u.
        if (min(xs) < min(xx) || max(xs) > max(xx))
            stop("the knots must cover the range of x.\n")
        A <- V <- matrix(0, length(xs), nk)
        for (ii in 1:length(xs)) {
            jj <- (1:length(xx))[xx - xs[ii] > 0][1] - 1
            if (!any(xx - xs[ii] > 0))
                jj <- length(xx) - 1
            A[ii, jj] <- (xx[jj + 1] - xs[ii])/hi[jj]
            A[ii, jj + 1] <- (xs[ii] - xx[jj])/hi[jj]
            ## gamma_j has factor 1 + (t_{j+1} - x)/h_j, gamma_{j+1} has
            ## 1 + (x - t_j)/h_j
            V[ii, jj] <- -(xx[jj + 1] - xs[ii]) * (xs[ii] - xx[jj]) *
                (1 + (xx[jj + 1] - xs[ii])/hi[jj])/6
            V[ii, jj + 1] <- -(xx[jj + 1] - xs[ii]) * (xs[ii] -
                xx[jj]) * (1 + (xs[ii] - xx[jj])/hi[jj])/6
        }
        V <- V[, -c(1, nk)]
        Ghi <- svdG$u %*% (t(svdG$v) / sqrt(svdG$d))     # G^{-1/2}
        Zs <- A %*% Zs + V %*% Ghi
        Zsa <- A %*% Delta + V %*% solve(G)
    }
    maxZs <- max(Zs)
    Zs <- as.data.frame(Zs/maxZs)  #### scale for numerics
    Zs <- cbind.data.frame(xs, Zs)
    Zsa <- as.data.frame(Zsa)
    Zsa <- cbind.data.frame(xs, Zsa)
    names(Zs) <- c(xname, paste(xname, 1:(dim(Zs)[2]-1), sep="."))
    names(Zsa) <- c(xname, paste(xname, 1:(dim(Zsa)[2]-1), sep="."))
    invisible(list(xname=xname, nknots = nknots, QGobj = QG.obj, Zs.adap = Zsa, Zs=Zs, maxZs = maxZs, A=A, V=V))
}

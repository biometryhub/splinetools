##  Form the coefficients for the B-spline in a P-spline fit
##
##' Construct the coefficients for the underlying B-spline of a P-spline fit
##'
##' This function uses the mixed model form of the P-spline to reconstruct the coefficients
##' from the starting B-spline with a penalty on the coefficients
##' @title B-spline coefficients from a P-spline
##' @param asr asreml model that has the required fixed and random components for a P-spline
##' @param mbfObj an object found using mbf.Pspline
##' @return The B-spline coefficients
##' @export
BsCoef <- function(asr, mbfObj) {
    Xs <- cbind(1, mbfObj$x)
    vname <- mbfObj$xname
    tau <- c(asr$coefficients$fixed[lmmtools::lgrep(list("(Intercept)", vname), dimnames(asr$coefficients$fixed)[[1]])])
    fv <- Xs %*% rev(tau)
    which.mbf <- grep(paste0("mbf\\(", vname, "\\)"), dimnames(asr$coefficients$random)[[1]])
    us <- asr$coefficients$random[which.mbf,]
    ints <- grep(":", dimnames(us)[[1]])
    us <- us[!(which.mbf %in% ints)]
    Bs <- mbfObj$Bs
    Delta <- mbfObj$Delta
    fixed <- t(Bs) %*% solve(Bs %*% t(Bs)) %*% fv
    random <- Delta %*% us
    beta <- fixed + random
    beta
}

## Adaptive B-spline function
##
##' Adaptive B-spline function
##'
##' This function is used in own for constructing the required components
##' for adaptive B-spline models in asreml
##' @title Adaptive B-spline
##' @param order the number of levels for an mbf object in asreml
##' @param kappa the parameter vector for the adaptive B-spline
##' @param C the B-spline matrix required for modelling the adaptive
##' diagonal matrix Lambda.  MUST BE CALLED Bs in the calling environment.
##' @return A list of the variance matrix and the derivative of the
##' variance matrix with respect to kappa
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @seealso \code{\link{ownfun}} to bind the extra argument(s) instead of
##' using a fixed global name
##' @export
##'
adapBs <- function(order, kappa, C=Bs){
  n<-dim(C)[1]
  p<-dim(C)[2]
  Ginv<-matrix(0,n,n)
  dGinv<-vector(length=p, "list")
  for (ll in 1:p){
    Ginv<-Ginv+diag(C[,ll])*kappa[ll]
    dGinv[[ll]]<- diag(C[,ll])
  }
  G<-solve(Ginv)
  dG<-lapply(dGinv, function(el,G)
    -G%*%el%*%G, G=G)
  c(list(G),dG)
}

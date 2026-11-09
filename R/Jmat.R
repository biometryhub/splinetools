##  Function for integration of B-spline product
##
##'  Integration of B-spline products
##'
##' This function calculates the integral of products of B-spline
##' basis functions
##' @title Integral of the product of two B-spline basis functions
##' @param BiBj a function that calculates the product of two B-spline
##' basis functions
##' @param lower the lower limit of integration (default is 0)
##' @param upper the upper limit of integration (default is 1)
##' @param method the cubature method to be used for integration
##' @param deg1 degree of the first B-spline function
##' @param deg2 degree of the second B-spline function
##' @param knots1 the knots for the first B-spline function
##' @param knots2 the knots for the second B-spline function
##' @param check Logical.  If TRUE diagnostics are printed.
##' @return A matrix of integrals of products of B-spline basis functions
##' @author Ari Verbyla (averbyla at avdataanalytics.com.au)
##' @export
##'
Jmat <-  function(BiBj, lower=0, upper=1, method = "pcubature", deg1, deg2, knots1, knots2, check=FALSE) {
    k1 <- length(knots1)-deg1-1
    k2 <- length(knots2)-deg2-1
    if(check) print(c(k1,k2))
    J <- matrix(0, k1, k2)
    for (ii in 1:k1) {
##        print(ii)
        min1 <- knots1[ii]
        max1 <- knots1[ii+deg1+1]
        for (jj in 1:k2) {
            if(check) print(c(ii,jj))
            min2 <- knots2[jj]
            max2 <- knots2[jj+deg2+1]
            if(max1 < min2 | max2 < min1) {
                J[ii,jj] <- 0
            } else {
                low <- max(lower, min1, min2)
                high <- min(max1, max2, upper)
                if(check) print(c(low,high))
                tmp <- try(cubature::cubintegrate(f=BiBj, lower=low, upper=high, method=method, deg1=deg1, deg2=deg2, i=ii, j=jj, knots1=knots1, knots2=knots2))
                J[ii,jj] <- tmp$integral
            }
        }
    }
    J
}

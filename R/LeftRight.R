## Utility function for finding the derivative and or prediction of a NCSS
## for specific times
##' Finding the left and right boundaries and indexes in a NCSS
##'
##' @title Left and Right endpoints and indicess for a specified time
##' @param tt time
##' @param tknots the knots for a NCSS
##' @return indices and times for the interval conatining \code{tt}
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
LeftRight <- function(tt, tknots) {
    lapply(tt, function(el, tknots) {
        nknots <- length(tknots)
        which.int <- tknots <= el
        tR <- tknots[!which.int][1]
        tL <- tknots[which.int][sum(which.int)]
        iR <- (1:nknots)[!which.int][1]
        iL <- (1:nknots)[sum(which.int)]
        val <- c(iL, iR, tL, tR)
        names(val) <- c("iL", "iR", "tL", "tR")
        val
    }, tknots)
}

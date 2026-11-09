##
## Calculate Area under a NCSS curve
##
##' Calculate Area under a NCSS curve
##'
##' This function calculates the area under the NCSS
##'
##' @title Area under a NCSS
##' @param QGobject An object found using the \code{QGobj} function
##' @return The area under the NCSS
##' @author Ari Verbyla (arunas.verbyla at adelaide.edu.au)
##' @export
##'
area.ncss <- function(QGobject) {
    nknots <- length(QGobject$hi)+1
    hi <- QGobject$hi
    aT<-matrix(0,1,nknots)
    bT <- matrix(0,1,nknots)
    aT[,1]<-hi[1]
    aT[,nknots]<-hi[nknots-1]
    bT[,1]<-hi[1]^3
    bT[,nknots]<-hi[nknots-1]^3
    for (ii in 2:(nknots-2)) {
        aT[ii] <- hi[ii-1]+hi[ii]
        bT[ii] <- hi[ii-1]^3+hi[ii]^3
    }
    ghat <- QGobject$ghat
    Ginv <- solve(QGobject$G)
    QT <- t(QGobject$Q)
##    ghat2 <- QGobject$ghat2
    Area <- sum(aT * ghat)/2 - sum(bT * c(0, Ginv %*% QT %*% ghat,0))/18
    Tmat <- aT/2 - bT %*% rbind(0, Ginv %*% QT, 0)/18
    Area <- sum(Tmat * ghat)
    results <- Area
    if(!is.null(QGobject$varcov)) {
        SE.Area <- sqrt(sum((Tmat * QGobject$varcov) * t(Tmat)))
        results <- list(Area = Area, se = SE.Area)
    }
    results
}

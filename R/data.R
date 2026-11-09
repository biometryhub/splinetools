##' Grain fill of wheat varieties over thermal time
##'
##' An experiment to examine the genetic basis of grain filling in wheat as
##' a function of degree days.  The field trial had 28 runs and 6 ranges
##' (168 plots) and 128 varieties, 40 with 2 replicates and 88 with 1, laid
##' out in a partially replicated design.  At each of 11 times a random
##' sample of plants was taken from each plot and the grain fill (ear
##' weight) determined; the times are recorded as degree days
##' (\eqn{^\circ}Cd).  The data are used in the random regression splines
##' vignette.
##'
##' @format A data frame with 1848 rows (168 plots by 11 times) and 11
##' variables:
##' \describe{
##'   \item{Gen}{variety (genotype), a factor with 128 levels}
##'   \item{Rep}{replicate block of the partially replicated design, a
##'   factor with 2 levels}
##'   \item{Run}{run (field row), a factor with 28 levels}
##'   \item{Range}{range (field column), a factor with 6 levels}
##'   \item{Plot}{plot, a factor with 168 levels}
##'   \item{run}{run as a number, 1 to 28, for spatial smoothing}
##'   \item{range}{range as a number, 1 to 6, for spatial smoothing}
##'   \item{dfac}{measurement time as a factor (degree days), 11 levels}
##'   \item{dc}{measurement time in degree days, 0 to 1207}
##'   \item{ds}{measurement time scaled to lie between 0 and 1, \code{dc/1207}}
##'   \item{gf}{grain fill (ear weight)}
##' }
##' @source De Faveri, J., Verbyla, A. P. and Rebetzke, G. (2023). Random
##' regression models for multi-environment, multi-time data from crop
##' breeding selection trials. \emph{Crop and Pasture Science} \bold{74},
##' 1142--1155. \doi{10.1071/CP21732}
"grainfill"

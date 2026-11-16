#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom utils globalVariables
## usethis namespace: end
NULL

## Variables that asreml `own()` variance functions take from the calling
## environment (e.g. `C = Bs`), so they are intentionally global.
utils::globalVariables(c("Bs", "Bs.vh", "myQG", "Penalty"))

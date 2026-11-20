test_that("asrpev reproduces Cfixed and predict(), and evaluates curves anywhere", {
  skip_if_not_installed("asreml")
  skip_if(utils::packageVersion("asreml") < "4.3", "Cmatrix needs asreml 4.3 or later")
  suppressWarnings(suppressMessages(library(asreml)))
  set.seed(2)
  xs <- 0:10
  d <- expand.grid(x = xs, rep = 1:3, Gen = factor(paste0("G", 1:8)))
  gi <- as.integer(d$Gen)
  d$y <- sin(d$x / 2) + 0.3 * rnorm(8)[gi] + 0.05 * rnorm(8)[gi] * d$x + rnorm(nrow(d), sd = 0.2)
  kn <- c(rep(0, 4), 3, 7, rep(10, 4))
  Bfun <- function(x) splines::splineDesign(kn, x, ord = 4)
  ge <- globalenv()
  had <- exists("bcov.test", envir = ge)
  bcov <- data.frame(x = xs, Bfun(xs)); names(bcov)[-1] <- paste0("b", 1:6)
  assign("bcov.test", bcov, envir = ge)
  old <- asreml::asreml.options()
  on.exit({
    do.call(asreml::asreml.options, old)
    if (!had) rm("bcov.test", envir = ge)
  })
  asreml::asreml.options(trace = FALSE, Cmatrix = TRUE, Cfixed = TRUE)
  fm <- suppressWarnings(asreml::asreml(y ~ 1 + x, random = ~ mbf(B) + Gen + Gen:x, data = d,
                                        mbf = list(B = list(key = c("x", "x"), cov = "bcov.test"))))
  expect_error(asrpev(list(), "x"), "Cmatrix")

  ## effects mode: the fixed block is Cfixed (which already includes sigma2)
  pf <- asrpev(fm, c("(Intercept)", "x"))
  expect_equal(unname(pf$vcov), unname(as.matrix(fm$Cfixed)), tolerance = 1e-8)
  expect_error(asrpev(fm, "nonsense"), "not in the model")

  ## curves mode at the data values: as predict()
  des <- list("(Intercept)" = 1, x = xs, "mbf(B)" = Bfun(xs), Gen = 1, "Gen:x" = xs)
  cv <- asrpev(fm, factor = "Gen", design = des)
  pr <- suppressWarnings(predict(fm, classify = "Gen:x", levels = list(x = xs),
                                 vcov = TRUE, maxit = 1))
  pv <- pr$pvals
  expect_identical(as.character(pv$Gen), rep(rownames(cv$coef), each = length(xs)))
  expect_equal(as.vector(t(cv$coef)), pv$predicted.value, tolerance = 1e-4)
  expect_equal(unname(cv$vcov), unname(as.matrix(pr$vcov)), tolerance = 1e-4)

  ## on a basis: coefficients and vcov map back to the values
  tb <- Bfun(xs)                            # cubic B-splines span 1 and x too
  cb <- asrpev(fm, factor = "Gen", design = des, basis = tb)
  expect_equal(cb$coef %*% t(tb), cv$coef, tolerance = 1e-8, ignore_attr = TRUE)
  K <- kronecker(diag(8), tb)
  expect_equal(K %*% cb$vcov %*% t(K), cv$vcov, tolerance = 1e-8, ignore_attr = TRUE)

  ## between the data values: the curves are the bases times the effects
  xg <- seq(0, 10, by = 0.25)
  cg <- asrpev(fm, factor = "Gen", design = list("(Intercept)" = 1, x = xg, "mbf(B)" = Bfun(xg),
                                                  Gen = 1, "Gen:x" = xg))
  th <- c(fm$coefficients$fixed[, 1], fm$coefficients$random[, 1])
  g3 <- th["(Intercept)"] + th["x"] * xg + drop(Bfun(xg) %*% th[startsWith(names(th), "mbf(B)")]) +
    th["Gen_G3"] + th["Gen_G3:x"] * xg
  expect_equal(unname(cg$coef["G3", ]), unname(g3), tolerance = 1e-8)
  expect_true(all(diag(cg$vcov) > 0))

  ## wrong design dimensions are caught
  expect_error(asrpev(fm, factor = "Gen", design = list("mbf(B)" = Bfun(xs)[, 1:5], Gen = 1)),
               "columns")
})

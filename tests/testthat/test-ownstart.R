lam_basis <- function(nb, k = 3)
  as.matrix(Bspline(seq_len(nb), 1, nb, nknots = k, deg = 3, xname = "nbasis")$Bs[, -1]) * 100

test_that("ownstart for adapBs reproduces the ordinary spline variance exactly", {
  Bl <- lam_basis(22)
  f <- ownfun(adapBs, C = Bl)
  k0 <- ownstart(f, 250)
  expect_length(k0, ncol(Bl))
  expect_true(all(k0 > 0))
  expect_lt(attr(k0, "maxdev"), 1e-10)
  expect_equal(diag(f(22, as.vector(k0))[[1]]), rep(250, 22))
  ## the name of the function also works
  adapX <- f
  expect_equal(as.vector(ownstart("adapX", 250)), as.vector(k0))
})

test_that("ownstart for varhet reproduces the homogeneous variance exactly", {
  x <- seq(0, 10, length = 40)
  Bv <- as.matrix(Bspline(x, 0, 10, nknots = 6, deg = 3, xname = "x")$Bs[, -1])
  f <- ownfun(varhet, Bs = Bv)
  v0 <- ownstart(f, 3.5)
  expect_lt(attr(v0, "maxdev"), 1e-10)
  expect_equal(diag(f(40, as.vector(v0))[[1]]), rep(3.5, 40))
})

test_that("ownstart with a basis matrix needs the scale", {
  Bl <- lam_basis(10)
  expect_error(ownstart(Bl, 2), "give scale")
  expect_equal(as.vector(ownstart(Bl, 2, scale = "precision")),
               as.vector(ownstart(ownfun(adapBs, C = Bl), 2)))
  expect_equal(as.vector(Bl %*% ownstart(Bl, 2, scale = "variance")), rep(2, 10))
})

test_that("ownstart takes a vector of variances (approximate fit)", {
  Bl <- lam_basis(22)
  tv <- seq(100, 300, length = 22)
  k <- ownstart(ownfun(adapBs, C = Bl), tv)
  expect_true(all(k > 0))
  expect_lt(attr(k, "maxdev"), 0.2)
  expect_error(ownstart(ownfun(adapBs, C = Bl), 1:5), "one for each row")
})

test_that("ownstart checks its arguments", {
  Bl <- lam_basis(10)
  expect_error(ownstart(function(order, kappa) NULL, 1), "made by ownfun")
  expect_error(ownstart(ownfun(boerPspl, Jg = diag(3)), 1), "supports variance functions")
  expect_error(ownstart(Bl, -1, scale = "variance"), "positive")
  expect_error(ownstart(Bl, 1, scale = "variance", relative = TRUE), "needs an asreml fit")
  expect_error(ownstart(ownfun(adapBs, C = Bl), list(1)), "numeric or an asreml fit")
})

test_that("ownstart starts an adaptive fit at the ordinary fit (asreml)", {
  skip_if_not_installed("asreml")
  skip_on_cran()
  suppressMessages(library(asreml))
  asreml.options(trace = FALSE, ai.sing = TRUE)
  data(mcycle, package = "MASS")
  xx <- sort(unique(mcycle$times))
  Bs20.df <<- Bspline(xx, min(xx), max(xx), nknots = 20, deg = 3, xname = "times")$Bs
  st.adap <<- ownfun(adapBs, C = lam_basis(ncol(Bs20.df) - 1))
  on.exit(rm(Bs20.df, st.adap, st.k0, st.t, st.c, envir = globalenv()), add = TRUE)
  fm0 <- asreml(accel ~ 1, random = ~ mbf(bs), residual = ~ idv(units), data = mcycle,
                mbf = list(bs = list(key = c("times", "times"), cov = "Bs20.df")))
  st.k0 <<- ownstart(st.adap, fm0, "mbf(bs)")
  st.t <<- rep("V", length(st.k0)); st.c <<- rep("P", length(st.k0))
  fit <- suppressWarnings(asreml(accel ~ 1,
                                 random = ~ own(mbf(bs), "st.adap", st.k0, st.t, st.c),
                                 residual = ~ idv(units), data = mcycle, maxit = 50,
                                 R.param = fm0,
                                 mbf = list(bs = list(key = c("times", "times"), cov = "Bs20.df"))))
  expect_gt(fit$loglik, fm0$loglik)
  fit <- suppressWarnings(asrrefit(fit, trace = FALSE, envir = globalenv()))
  ## the fit can stop at -495.8 with a smoothing parameter wrongly on the
  ## boundary; asrrefit frees it and reaches -492.4 (ordinary fit -501.7)
  expect_gt(fit$loglik, -492.5)
  ## gamma parameterisation: relative = TRUE
  expect_equal(as.vector(ownstart(st.adap, fm0, "mbf(bs)", relative = TRUE)),
               as.vector(st.k0) * summary(fm0)$varcomp["units!units", "component"])
  expect_error(ownstart(st.adap, fm0, "nothere"), "matches 0 rows")
})

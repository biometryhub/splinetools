test_that("curvepredict gives the natural cubic spline and its standard errors", {
  kn <- c(0, 1, 2.5, 4, 5, 7)
  g <- c(0, 2, 1, 3, 2, 4)
  V <- crossprod(matrix(seq(0.1, 3.6, by = 0.1), 6)) / 10
  x <- seq(0, 7, by = 0.25)
  p <- curvepredict(g, QG(kn), x, vcov = V, xname = "t")
  expect_named(p, c("t", "predicted.value", "std.error"))
  expect_equal(p$predicted.value, stats::splinefun(kn, g, method = "natural")(x), tolerance = 1e-10)
  W <- splinetools:::.ppbasis(splinebasis(QG(kn)), x, 0)
  expect_equal(p$std.error, sqrt(diag(W %*% V %*% t(W))), tolerance = 1e-10)
  ## at the knots the standard errors are those of the coefficients
  expect_equal(curvepredict(g, QG(kn), kn, vcov = V)$std.error, sqrt(diag(V)), tolerance = 1e-10)
  d1 <- curvepredict(g, QG(kn), x, deriv = 1)
  expect_equal(d1$predicted.value, stats::splinefun(kn, g, method = "natural")(x, 1), tolerance = 1e-9)
})

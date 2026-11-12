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

test_that("pvalscoef recovers the coefficients and their variance from predictions", {
  x <- seq(0, 1, length = 31)
  Bo <- Bspline(x, 0, 1, nknots = 6, deg = 3, xname = "t")
  sb <- splinebasis(Bo)
  set.seed(5)
  th <- rnorm(sb$ncol)
  A <- sb$fun(x)
  Vth <- crossprod(matrix(rnorm(sb$ncol^2), sb$ncol)) / 10
  pv <- data.frame(t = x, predicted.value = as.vector(A %*% th))
  cc <- pvalscoef(list(pvals = pv, vcov = A %*% Vth %*% t(A)), Bo, "t")
  expect_equal(as.vector(cc$coef), th, tolerance = 1e-10)
  expect_equal(cc$vcov, Vth, tolerance = 1e-8)
  ## curvepredict accepts the list directly
  p <- curvepredict(cc, Bo, x, xname = "t")
  expect_equal(p$predicted.value, pv$predicted.value, tolerance = 1e-10)
  expect_warning(pvalscoef(transform(pv, predicted.value = predicted.value + rnorm(31)), Bo, "t"),
                 "not exactly in the span")
})

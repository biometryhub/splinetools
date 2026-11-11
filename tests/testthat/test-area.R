## Areas and curves are checked against R's own natural cubic spline and
## against numerical integration and differentiation.

test_that("area.ncss is the exact area under the natural cubic spline", {
  set.seed(1)
  t1 <- sort(c(0, runif(9), 1)); g1 <- sin(4 * t1) + rnorm(11, 0, 0.1)
  t2 <- c(0, 70, 189, 310, 428, 512, 610, 740, 895, 1012, 1207) / 1207
  g2 <- c(6, 7, 9, 12, 16, 18, 23, 28, 29.5, 27.5, 27)
  for (d in list(list(t1, g1), list(t2, g2))) {
    f <- stats::splinefun(d[[1]], d[[2]], method = "natural")
    exact <- integrate(f, min(d[[1]]), max(d[[1]]), rel.tol = 1e-12)$value
    expect_equal(area.ncss(QGobj(d[[1]], d[[2]])), exact, tolerance = 1e-9)
  }
})

test_that("area.ncss standard error is that of a linear function of ghat", {
  ti <- c(0, 0.1, 0.3, 0.45, 0.7, 1)
  w <- sapply(seq_along(ti), function(i) area.ncss(QGobj(ti, diag(length(ti))[, i])))
  V <- crossprod(matrix(c(2, 1, 0, 0, 1, 0, 0, 3, 1, 1, 0, 2), length(ti), length(ti)))
  g <- c(1, 2, 2.5, 2, 1.5, 1)
  res <- area.ncss(QGobj(ti, g, varcov = V))
  expect_equal(res$Area, sum(w * g))
  expect_equal(res$se, sqrt(as.numeric(t(w) %*% V %*% w)))
})

test_that("QGobj second derivatives match stats::splinefun", {
  ti <- c(0, 0.2, 0.35, 0.6, 0.8, 1); g <- c(0, 1, 3, 2, 2.5, 4)
  expect_equal(QGobj(ti, g)$ghat2,
               stats::splinefun(ti, g, method = "natural")(ti, deriv = 2), tolerance = 1e-8)
})

Ps <- Pspline(c(0, 0.058, 0.157, 0.257, 0.355, 0.424, 0.505, 0.613, 0.742, 0.838, 1),
              0, 1, nknots = 6, 3, 2, xname = "ds")
set.seed(2)
cf <- matrix(rnorm(3 * 8), 3, 8, dimnames = list(c("a", "b", "c"), NULL))

test_that("rrbasis reproduces the Pspline Z matrix at the data", {
  A <- rrbasis(Ps)
  expect_equal(names(A), c("ds", paste0("ds.", 1:8)))
  expect_equal(unname(as.matrix(A[, 4:9])), unname(as.matrix(Ps$Zs[, -1])))
  expect_equal(A$ds.2, Ps$xx)
})

test_that("rrcurves derivative matches a numerical derivative", {
  x <- seq(0.02, 0.98, by = 0.04); h <- 1e-6
  num <- (rrcurves(cf, Ps, x + h) - rrcurves(cf, Ps, x - h)) / (2 * h)
  expect_equal(unname(rrcurves(cf, Ps, x, deriv = 1)), unname(num), tolerance = 1e-6)
})

test_that("rrarea matches numerical integration, over sub-intervals too", {
  for (lim in list(c(0, 1), c(0.13, 0.71))) {
    num <- sapply(1:3, function(i) integrate(function(x) as.vector(rrcurves(cf[i, , drop = FALSE], Ps, x)),
                                              lim[1], lim[2], rel.tol = 1e-12)$value)
    expect_equal(unname(rrarea(cf, Ps, lim[1], lim[2])), num, tolerance = 1e-9)
  }
})

test_that("BsplineArea matches numerical integration of each basis function", {
  for (deg in 2:3) for (lim in list(c(0, 1), c(0.13, 0.71), c(0.4, 0.45))) {
    ba <- BsplineArea(NULL, 0, 1, nknots = 6, deg = deg, lower = lim[1], upper = lim[2])
    num <- sapply(seq_along(ba), function(j)
      integrate(function(x) bbase(x, 0, 1, 6, deg, integral = FALSE)$Bs[, j],
                lim[1], lim[2], rel.tol = 1e-12)$value)
    expect_equal(ba, num, tolerance = 1e-9)
  }
})

test_that("rrarea standard errors use the block of vcov for each row", {
  V <- diag(24) * 0.5
  res <- rrarea(cf, Ps, vcov = V)
  w <- rrarea(diag(8), Ps)
  expect_equal(res$se, rep(sqrt(0.5 * sum(w^2)), 3))
})

test_that("gencoef collects coefficients by level and term", {
  nm <- c("Gen_A", "Gen_DH_1", "Gen_A:ds", "Gen_DH_1:ds",
          "Gen_A:mbf(zs)_ds.1", "Gen_A:mbf(zs)_ds.2", "Gen_DH_1:mbf(zs)_ds.1",
          "Gen_DH_1:mbf(zs)_ds.2", "Gen_A:dfac_0", "Plot_1")
  fake <- list(coefficients = list(random = matrix(1:10, dimnames = list(nm, "effect"))))
  out <- gencoef(fake, "Gen", c("", "ds", "mbf(zs)"))
  expect_equal(rownames(out), c("A", "DH_1"))
  expect_equal(colnames(out), c("Gen", "ds", "mbf(zs)_ds.1", "mbf(zs)_ds.2"))
  expect_equal(unname(out["DH_1", ]), c(2, 4, 7, 8))
})

test_that("gencoef refuses str() terms", {
  fake <- list(coefficients = list(random = matrix(1:4, dimnames = list(c("Gen_A", "Gen_B", "Gen_A:ds", "Gen_B:ds"), "e"))),
               G.param = list(`Gen+Gen:ds` = 1, `Gen:mbf(zs)` = 1))
  expect_error(gencoef(fake, "Gen", c("", "ds")), "predcoef")
})

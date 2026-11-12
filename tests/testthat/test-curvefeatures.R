x <- seq(0, 1, length = 21)
Ps <- Pspline(x, 0, 1, nknots = 6, deg = 3, order = 2, xname = "x")
sb <- splinebasis(Ps)
set.seed(2)
th <- matrix(rnorm(5 * 8), 5, 8, dimnames = list(letters[1:5], NULL))
tg <- seq(0, 1, length = 20001)

test_that("splinebasis reproduces rrcurves and its derivative", {
  expect_equal(curvevalues(th, sb, tg), rrcurves(th, Ps, tg), tolerance = 1e-10)
  expect_equal(curvevalues(th, Ps, tg, deriv = 1), rrcurves(th, Ps, tg, deriv = 1),
               tolerance = 1e-9)
})

test_that("second derivative matches a numerical derivative", {
  xx <- seq(0.03, 0.97, by = 0.05); h <- 1e-5
  num <- (curvevalues(th, sb, xx + h, 1) - curvevalues(th, sb, xx - h, 1)) / (2 * h)
  expect_equal(unname(curvevalues(th, sb, xx, 2)), unname(num), tolerance = 1e-6)
})

test_that("a Bspline object gives the B-spline basis", {
  B <- Bspline(x, 0, 1, 5, 3, xname = "x")
  al <- matrix(rnorm(7), 1)
  ref <- as.vector(al %*% t(as.matrix(bbase(tg, 0, 1, 5, 3, integral = FALSE)$Bs)))
  expect_equal(as.vector(curvevalues(al, B, tg)), ref, tolerance = 1e-10)
})

test_that("global extrema agree with a fine grid", {
  G <- curvevalues(th, sb, tg); R1 <- curvevalues(th, sb, tg, 1)
  for (f in c("max", "min", "maxrate", "minrate")) {
    cf <- curvefeatures(th, sb, feature = f)
    M <- if (f %in% c("max", "min")) G else R1
    ref <- if (f %in% c("max", "maxrate")) apply(M, 1, max) else apply(M, 1, min)
    loc <- tg[if (f %in% c("max", "maxrate")) apply(M, 1, which.max) else apply(M, 1, which.min)]
    expect_equal(cf$value, unname(ref), tolerance = 1e-6)
    expect_equal(cf$x, loc, tolerance = 1e-3)
  }
})

test_that("curveextrema finds every local extremum and alternates max and min", {
  ex <- curveextrema(th, sb)
  for (cv in rownames(th)) {
    e <- ex[ex$curve == cv, ]
    g <- curvevalues(th[cv, , drop = FALSE], sb, tg)[1, ]
    nturn <- sum(diff(sign(diff(g))) != 0)
    expect_equal(sum(!e$boundary), nturn)
    expect_true(all(e$type[-1] != e$type[-nrow(e)]))
  }
})

test_that("an increasing curve has its maximum at the boundary, with NA location interval", {
  th1 <- matrix(c(0, 1, rep(0, 6)), 1)        # g(x) = x
  cf <- curvefeatures(th1, sb, diag(8) * 0.01, feature = "max")
  expect_true(cf$boundary)
  expect_equal(cf$x, 1)
  expect_true(is.na(cf$x.lwr) && is.na(cf$se.x))
})

test_that("delta method value variance is a(x*)' V a(x*)", {
  V <- crossprod(matrix(rnorm(64), 8)) / 50
  cf <- curvefeatures(th[1, , drop = FALSE], sb, V, feature = "max")
  a <- splinetools:::.ppbasis(sb, cf$x, 0)
  expect_equal(cf$se.value, sqrt(as.numeric(a %*% V %*% t(a))))
})

test_that("Fieller interval matches the textbook ratio formula within a piece", {
  V <- diag(8) * 0.02
  cf <- curvefeatures(th[4, , drop = FALSE], sb, V, feature = "maxrate")
  pp <- sb$pp; j <- splinetools:::.piece(pp, cf$x)
  D <- splinetools:::.pderiv(pp$C[[j]], 2)
  b <- as.vector(D %*% th[4, ]); S <- D %*% V %*% t(D); z <- qnorm(0.975)
  u <- sort(Re(polyroot(c(b[1]^2 - z^2 * S[1, 1], 2 * (b[1] * b[2] - z^2 * S[1, 2]),
                          b[2]^2 - z^2 * S[2, 2]))))
  expect_equal(c(cf$x.lwr, cf$x.upr), pp$m[j] + pp$h[j] * u, tolerance = 1e-8)
  expect_true(cf$x.lwr < cf$x && cf$x < cf$x.upr)
})

test_that("delta and simulation agree when the feature is well determined", {
  V <- diag(8) * 1e-4
  d <- curvefeatures(th[3:4, ], sb, V, feature = "maxrate")
  s <- curvefeatures(th[3:4, ], sb, V, feature = "maxrate", method = "simulate",
                     nsim = 2000, seed = 1)
  expect_equal(s$se.value, d$se.value, tolerance = 0.1)
  expect_equal(s$se.x, d$se.x, tolerance = 0.15)
  expect_true(all(s$p.mode > 0.99))
  expect_true(!is.null(attr(s, "modes")))
})

test_that("combined bases drop dependent columns and keep the curves", {
  B5 <- Bspline(x, 0, 1, 5, 3, xname = "x")
  sb2 <- splinebasis(Ps, B5)
  expect_equal(sb2$ncol, 11)                  # 8 + 7 - 4 shared cubics
  expect_true(all(c(0.25, 0.75) %in% sb2$breaks))
  ## a sum of an rr curve and a B-spline curve is represented exactly
  al <- rnorm(7)
  g <- as.vector(curvevalues(th[1, , drop = FALSE], sb, tg)) +
    as.vector(curvevalues(matrix(al, 1), B5, tg))
  A <- sb2$fun(tg)
  fit <- A %*% qr.solve(A, g)
  expect_equal(as.vector(fit), g, tolerance = 1e-8)
})

test_that("argument checks", {
  expect_error(curvefeatures(th[, 1:7], sb), "columns")
  expect_error(curvefeatures(th, sb, method = "simulate"), "needs vcov")
  expect_error(curveextrema(th, sb, lower = -1), "within the range")
  expect_error(curveextrema(th, sb, deriv = 3), "less than the degree")
})

test_that("features are exact for quintic (degree 5) P-splines", {
  x5 <- seq(0, 1, length = 41)
  P5 <- Pspline(x5, 0, 1, nknots = 8, deg = 5, order = 3, xname = "x")
  s5 <- splinebasis(P5)
  expect_equal(s5$degree, 5)
  set.seed(12)
  th5 <- matrix(rnorm(3 * s5$ncol), 3)
  ## derivatives up to the third against numerical derivatives
  xx <- seq(0.03, 0.97, by = 0.07); h <- 1e-5
  for (r in 1:3) {
    num <- (curvevalues(th5, s5, xx + h, r - 1) - curvevalues(th5, s5, xx - h, r - 1)) / (2 * h)
    expect_equal(unname(curvevalues(th5, s5, xx, r)), unname(num), tolerance = 1e-5)
  }
  ## maximum rate against a fine grid
  tg5 <- seq(0, 1, length = 50001)
  R1 <- curvevalues(th5, s5, tg5, 1)
  cf <- curvefeatures(th5, s5, feature = "maxrate")
  expect_equal(cf$value, unname(apply(R1, 1, max)), tolerance = 1e-7)
  expect_equal(cf$x, tg5[apply(R1, 1, which.max)], tolerance = 1e-4)
  ## the confidence set (test inversion) end points against the grid
  V <- diag(s5$ncol) * 0.01; z <- qnorm(0.975)
  fd <- curvefeatures(th5, s5, V, feature = "maxrate")
  A2 <- splinetools:::.ppbasis(s5, tg5, 2)
  for (i in which(!is.na(fd$x.lwr))) {
    f <- as.vector(A2 %*% th5[i, ])^2 - z^2 * rowSums((A2 %*% V) * A2)
    ins <- f <= 0; i0 <- which.min(abs(tg5 - fd$x[i]))
    lo <- i0; while (lo > 1 && ins[lo - 1]) lo <- lo - 1
    hi <- i0; while (hi < length(tg5) && ins[hi + 1]) hi <- hi + 1
    ## the grid end points lie within one grid step inside the exact ones
    expect_lt(max(abs(c(fd$x.lwr[i], fd$x.upr[i]) - tg5[c(lo, hi)])), 2 * diff(tg5[1:2]))
  }
})

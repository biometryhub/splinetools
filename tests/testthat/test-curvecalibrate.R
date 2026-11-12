x <- seq(0, 1, length = 21)
Ps <- Pspline(x, 0, 1, nknots = 6, deg = 3, order = 2, xname = "x")
sb <- splinebasis(Ps)

test_that("a straight line gives the classical calibration (Fieller) interval", {
  th <- c(1, 2, rep(0, 6))                   # g(x) = 1 + 2x
  V <- diag(c(0.04, 0.09, rep(0.01, 6))); V[1, 2] <- V[2, 1] <- -0.02
  y0 <- 2.2; var0 <- 0.05
  cc <- curvecalibrate(th, sb, y0, vcov = V, var0 = var0)
  expect_equal(cc$x, 0.6)
  expect_equal(cc$n.sol, 1L)
  ## (y0 - a - b x)^2 <= z^2 (var0 + v_aa + 2 x v_ab + x^2 v_bb); the Z part of the
  ## basis also enters the variance, so use the basis rows directly
  z2 <- qchisq(0.95, 1)
  f <- function(t) { a <- sb$fun(t); (y0 - sum(a * th))^2 - z2 * (var0 + as.numeric(a %*% V %*% t(a))) }
  expect_lt(abs(f(cc$x.lwr)), 1e-8)
  expect_lt(abs(f(cc$x.upr)), 1e-8)
  expect_true(f((cc$x.lwr + cc$x.upr) / 2) < 0)
  ## without the Z variance it is the textbook quadratic
  V2 <- V; V2[3:8, 3:8] <- 0
  c2 <- curvecalibrate(th, sb, y0, vcov = V2, var0 = var0)
  qa <- 4 - z2 * V2[2, 2]; qb <- 2 * (-(y0 - 1) * 2 - z2 * V2[1, 2]); qc <- (y0 - 1)^2 - z2 * (var0 + V2[1, 1])
  r <- sort(Re(polyroot(c(qc, qb, qa))))
  expect_equal(c(c2$x.lwr, c2$x.upr), r, tolerance = 1e-8)
})

test_that("the maximum rate interval is calibration of g'' at 0, for cubic and quintic", {
  set.seed(21)
  for (deg in c(3, 5)) {
    P <- Pspline(seq(0, 1, length = 41), 0, 1, nknots = 8, deg = deg, order = 3, xname = "x")
    s <- splinebasis(P)
    th <- matrix(rnorm(3 * s$ncol), 3)
    V <- diag(s$ncol) * 0.01
    cf <- curvefeatures(th, s, V, feature = "maxrate")
    for (i in which(!cf$boundary)) {
      cc <- curvecalibrate(th[i, , drop = FALSE], s, 0, vcov = V, deriv = 2)
      k <- which.min(abs(cc$x - cf$x[i]))
      expect_equal(cc$x[k], cf$x[i], tolerance = 1e-7)
      expect_equal(c(cc$x.lwr[k], cc$x.upr[k]), c(cf$x.lwr[i], cf$x.upr[i]), tolerance = 1e-7)
    }
  }
})

test_that("all solutions are found, exactly, and agree with a fine grid", {
  set.seed(22)
  P5 <- Pspline(seq(0, 1, length = 41), 0, 1, nknots = 8, deg = 5, order = 3, xname = "x")
  s5 <- splinebasis(P5)
  th <- rnorm(s5$ncol)
  tg <- seq(0, 1, length = 100001)
  g <- as.vector(curvevalues(th, s5, tg))
  y0 <- median(g) + 1e-7 * diff(range(g))  # not exactly a grid value
  cc <- curvecalibrate(th, s5, y0)
  ncross <- sum(diff(sign(g - y0)) != 0)
  expect_equal(nrow(cc), ncross)
  expect_true(all(cc$n.sol == ncross))
  expect_lt(max(abs(as.vector(curvevalues(th, s5, cc$x)) - y0)), 1e-8)
  ## slope signs alternate
  expect_true(all(diff(sign(cc$slope)) != 0))
})

test_that("no solution gives NA, and checks", {
  th <- c(1, 0, rep(0, 6))                   # constant 1
  cc <- curvecalibrate(th, sb, 5, vcov = diag(8) * 0.01)
  expect_true(is.na(cc$x) && cc$n.sol == 0)
  expect_error(curvecalibrate(th, sb, 1, var0 = -1), "non-negative")
  expect_error(curvecalibrate(th, sb, 1, deriv = 3), "less than the degree")
})

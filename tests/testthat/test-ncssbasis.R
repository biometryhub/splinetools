set.seed(4)
kn <- sort(c(0, 10, runif(7, 0, 10)))         # unequally spaced knots
g <- rnorm(length(kn))
xg <- seq(0, 10, length = 2001)
ref <- stats::splinefun(kn, g, method = "natural")

test_that("the ncss basis is the natural cubic spline through the knot values", {
  sb <- splinebasis(QG(kn))
  expect_equal(sb$ncol, length(kn))
  expect_equal(as.vector(curvevalues(g, sb, xg)), ref(xg), tolerance = 1e-10)
  expect_equal(as.vector(curvevalues(g, sb, xg, 1)), ref(xg, 1), tolerance = 1e-9)
  expect_equal(as.vector(curvevalues(g, sb, xg, 2)), ref(xg, 2), tolerance = 1e-8)
  ## an ncss object gives the same basis
  nc <- ncss(kn, xname = "x")
  expect_equal(curvevalues(g, nc, xg), curvevalues(g, sb, xg))
})

test_that("curvearea matches area.ncss and numerical integration", {
  sb <- splinebasis(QG(kn))
  expect_equal(unname(curvearea(g, sb)), area.ncss(QGobj(kn, g)), tolerance = 1e-10)
  num <- integrate(ref, 2.3, 7.9, rel.tol = 1e-12)$value
  expect_equal(unname(curvearea(g, sb, 2.3, 7.9)), num, tolerance = 1e-9)
})

test_that("curvearea agrees with rrarea for random regression P-splines", {
  x <- seq(0, 1, length = 21)
  Ps <- Pspline(x, 0, 1, nknots = 6, deg = 3, order = 2, xname = "x")
  th <- matrix(rnorm(16), 2)
  expect_equal(unname(curvearea(th, Ps, 0.1, 0.8)), rrarea(th, Ps, 0.1, 0.8), tolerance = 1e-10)
})

test_that("ncss extrema and maximum rate agree with a fine grid", {
  sb <- splinebasis(QG(kn))
  ## refine the grid maximum with optimize
  opt <- function(f) {
    i <- which.max(f(xg))
    optimize(f, c(xg[max(1, i - 1)], xg[min(length(xg), i + 1)]),
             maximum = TRUE, tol = 1e-12)
  }
  cf <- curvefeatures(g, sb, feature = "maxrate")
  o <- opt(function(x) ref(x, 1))
  expect_equal(cf$value, o$objective, tolerance = 1e-9)
  expect_equal(cf$x, o$maximum, tolerance = 1e-6)
  cf <- curvefeatures(g, sb, feature = "max")
  o <- opt(ref)
  expect_equal(cf$value, o$objective, tolerance = 1e-9)
  expect_equal(cf$x, o$maximum, tolerance = 1e-6)
})

test_that("dncss gives the derivative of the natural cubic spline, with vcov", {
  tt <- c(0.5, 3.3, 9.7)
  d <- dncss(tt, kn, g, ghatvcov = diag(length(kn)))
  expect_equal(as.vector(d$dghat), ref(tt, 1), tolerance = 1e-10)
  W1 <- splinetools:::.ppbasis(splinebasis(QG(kn)), tt, 1)
  expect_equal(d$dghatvcov, W1 %*% t(W1), tolerance = 1e-10)
  expect_equal(d2ncss(3.3, kn, g), ref(3.3, 2), tolerance = 1e-10)
})

test_that("reduced rank ncss gives the natural cubic spline at the data", {
  x <- sort(runif(60, 0, 10))
  nc <- ncss(x, xl = 0, xr = 10, nknots = 8, xname = "x")
  k8 <- nc$QGobj$knots
  qg <- QG(k8)
  Delta <- qg$Q %*% solve(crossprod(qg$Q))
  sv <- svd(qg$G); Gh <- sv$u %*% (sqrt(sv$d) * t(sv$v))
  u <- rnorm(ncol(qg$G))
  gk <- as.vector(Delta %*% Gh %*% u)          # random part at the knots
  xs <- sort(unique(x))
  ## Zs (scaled by maxZs) at the data, times u, is the NCSS through gk
  expect_equal(as.vector(as.matrix(nc$Zs[, -1]) %*% u) * nc$maxZs,
               stats::splinefun(k8, gk, method = "natural")(xs), tolerance = 1e-10)
  ## Zs.adap with v = Q'g likewise
  v <- as.vector(crossprod(qg$Q, gk))
  expect_equal(as.vector(as.matrix(nc$Zs.adap[, -1]) %*% v),
               stats::splinefun(k8, gk, method = "natural")(xs), tolerance = 1e-10)
})

test_that("splcheck finds spl terms and their rank", {
  fake <- list(formulae = list(fixed = y ~ x, random = ~ spl(x) + spl(z, k = 20) + spl(w) + Gen),
               call = list(data = NULL))
  d <- data.frame(x = rep(1:10, 6), z = 1:60, w = 1:60)
  st <- suppressWarnings(splcheck(fake, data = d))
  expect_equal(st$variable, c("x", "z", "w"))
  expect_equal(st$knots, c(10, 20, 50))       # explicit k is used even when k < unique values
  expect_equal(st$full.rank, c(TRUE, FALSE, FALSE))   # w: 60 values > 50 knots
  expect_warning(splcheck(fake, data = d), "interpolates spl")
  expect_null(suppressMessages(splcheck(list(formulae = list(fixed = y ~ x)), warn = FALSE)))
})

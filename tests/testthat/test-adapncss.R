test_that("Gstar equals the NCSS G matrix when all lambda are 1", {
  set.seed(3)
  k <- sort(c(0, cumsum(runif(8, 0.5, 1.5))))   # unequal spacing
  expect_equal(Gstar(k, rep(1, length(k) - 1)), QG(k)$G)
})

test_that("Gstar scales with a common lambda", {
  k <- c(0, 1, 2.5, 3, 4.5, 6)
  expect_equal(Gstar(k, rep(2.5, length(k) - 1)), 2.5 * QG(k)$G)
})

test_that("adapncss with all kappa = 1 gives back the NCSS G matrix", {
  k <- c(0, 1, 2.5, 3, 4.5, 6, 6.5)
  myQG <- QG(k)
  out <- adapncss(length(k) - 2, rep(1, length(k) - 1), myQG)
  expect_equal(out[[1]], myQG$G)
})

test_that("adapncss accepts a QG object directly", {
  k <- 0:6
  out <- adapncss(length(k) - 2, rep(1, length(k) - 1), QG(k))
  expect_length(out, 1 + length(k) - 1)
  expect_equal(dim(out[[1]]), c(length(k) - 2, length(k) - 2))
})

test_that("adapncss B-spline branch derivatives match numeric derivatives", {
  set.seed(2)
  k <- sort(c(0, cumsum(runif(9, 0.5, 1.5))))   # 10 knots, 9 intervals
  myQG <- QG(k)
  mid <- (k[-1] + k[-length(k)]) / 2              # one row per interval
  myQG$Bs <- bbase(mid, min(k), max(k), nknots = 4, deg = 2)$Bs
  order <- length(k) - 2
  kappa <- runif(ncol(myQG$Bs), 0.5, 2)
  out <- adapncss(order, kappa, myQG)
  expect_length(out, 1 + length(kappa))
  expect_equal(dim(out[[1]]), c(order, order))
  h <- 1e-6
  for (j in seq_along(kappa)) {
    kp <- kappa; kp[j] <- kp[j] + h
    km <- kappa; km[j] <- km[j] - h
    num <- (adapncss(order, kp, myQG)[[1]] - adapncss(order, km, myQG)[[1]]) / (2 * h)
    expect_equal(out[[j + 1]], num, tolerance = 1e-6)
  }
})

test_that("adapncss B-spline branch rejects Bs with the wrong number of rows", {
  k <- 0:6
  myQG <- QG(k)
  myQG$Bs <- matrix(1, length(k), 2)               # one row too many
  expect_error(adapncss(length(k) - 2, c(1, 1), myQG), "one row per knot interval")
})

test_that("adapncss derivatives match numeric derivatives", {
  set.seed(1)
  k <- sort(c(0, cumsum(runif(7, 0.5, 1.5))))
  myQG <- QG(k)
  order <- length(k) - 2
  kappa <- runif(length(k) - 1, 0.5, 2)
  out <- adapncss(order, kappa, myQG)
  h <- 1e-6
  for (j in seq_along(kappa)) {
    kp <- kappa; kp[j] <- kp[j] + h
    km <- kappa; km[j] <- km[j] - h
    num <- (adapncss(order, kp, myQG)[[1]] - adapncss(order, km, myQG)[[1]]) / (2 * h)
    expect_equal(out[[j + 1]], num, tolerance = 1e-6)
  }
})

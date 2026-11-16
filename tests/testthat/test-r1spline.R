test_that("r1spline has the stated structure", {
  kap <- c(0.5, -0.2, 0.1, 2, 0.3)          # beta (3), sigma^2_l, sigma^2_s
  out <- r1spline(4, kap)
  G <- out[[1]]
  expect_equal(dim(G), c(4, 4))
  expect_length(out, 1 + length(kap))
  beta <- kap[1:3]
  expect_equal(G[1, 1], 2)
  expect_equal(G[-1, 1], 2 * beta)
  expect_equal(G[-1, -1], 2 * tcrossprod(beta) + 0.3 * diag(3))
  expect_true(all(eigen(G, symmetric = TRUE)$values > 0))
})

test_that("r1spline derivatives match numerical derivatives", {
  kap <- c(0.5, -0.2, 0.1, 0.7, 2, 0.3)
  ord <- 5
  out <- r1spline(ord, kap)
  h <- 1e-6
  for (k in seq_along(kap)) {
    kp <- kap; km <- kap
    kp[k] <- kp[k] + h; km[k] <- km[k] - h
    num <- (r1spline(ord, kp)[[1]] - r1spline(ord, km)[[1]]) / (2 * h)
    expect_equal(out[[k + 1]], num, tolerance = 1e-6)
  }
})

test_that("r1spline checks its arguments", {
  expect_error(r1spline(4, c(1, 2, 3)), "order \\+ 1")
})

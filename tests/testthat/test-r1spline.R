test_that("r1spline has the stated structure", {
  kap <- c(1.2, 0.5, -0.2, 0.1, 0.3)        # loadings (4), sigma^2_s
  out <- r1spline(4, kap)
  G <- out[[1]]
  lam <- kap[1:4]
  expect_equal(dim(G), c(4, 4))
  expect_length(out, 1 + length(kap))
  expect_equal(G, tcrossprod(lam) + 0.3 * diag(c(0, 1, 1, 1)))
  expect_true(all(eigen(G, symmetric = TRUE)$values > 0))
})

test_that("r1spline equals the regression form", {
  ## lambda = sigma_l (1, beta): G = sigma2_l v v' + sigma2_s diag(0, I)
  beta <- c(0.5, -0.2, 0.1); sigl2 <- 2; sigs2 <- 0.3
  v <- c(1, beta)
  G <- r1spline(4, c(sqrt(sigl2) * v, sigs2))[[1]]
  expect_equal(G, sigl2 * tcrossprod(v) + sigs2 * diag(c(0, 1, 1, 1)))
})

test_that("r1spline is positive definite with a zero-variance linear term limit", {
  G <- r1spline(4, c(1e-8, 0.5, -0.2, 0.1, 0.3))[[1]]
  expect_true(all(is.finite(G)))
  expect_true(min(eigen(G, symmetric = TRUE)$values) > 0)
})

test_that("r1spline derivatives match numerical derivatives", {
  kap <- c(0.8, 0.5, -0.2, 0.1, 0.7, 0.3)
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

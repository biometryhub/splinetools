## The derivatives supplied to asreml's own() must match the variance matrix.
numderiv_err <- function(order, kappa) {
  out <- rrspline(order, kappa); h <- 1e-6
  sapply(seq_along(kappa), function(j) {
    kp <- kappa; kp[j] <- kp[j] + h; km <- kappa; km[j] <- km[j] - h
    max(abs(out[[j + 1]] - (rrspline(order, kp)[[1]] - rrspline(order, km)[[1]]) / (2 * h)))
  })
}

test_that("full rank rrspline (r2spline) derivatives match numeric derivatives", {
  set.seed(1)
  expect_true(all(numderiv_err(8, c(rnorm(12, 0, 0.5), 0.8, 0.4, 1.4, 0.3)) < 1e-6))
})

test_that("reduced rank rrspline (r4spline) derivatives match numeric derivatives", {
  set.seed(2)
  expect_true(all(numderiv_err(11, c(0.27, rnorm(9, 0, 0.3), 5.99, 0.096)) < 1e-6))
})

test_that("full rank rrspline has the conditional structure of the paper", {
  ## G_rr = L D L^T, and Var(u | a, b) = gamma I
  set.seed(3)
  kappa <- c(rnorm(12, 0, 0.5), 0.8, 0.4, 1.4, 0.3)
  G <- rrspline(8, kappa)[[1]]
  L <- matrix(c(1, 0.8, 0, 1), 2, 2)
  expect_equal(G[1:2, 1:2], L %*% diag(c(0.4, 1.4)) %*% t(L))
  Gcond <- G[3:8, 3:8] - G[3:8, 1:2] %*% solve(G[1:2, 1:2], G[1:2, 3:8])
  expect_equal(Gcond, diag(0.3, 6))
})

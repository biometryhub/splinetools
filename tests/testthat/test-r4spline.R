test_that("r4spline equals the paper's reduced rank form (30)", {
  ## G = K M K' with K = blockdiag(k_b, I), M = [g11, s'; s, I/lambda + s s'/g11]
  k <- 0.3; g11 <- 2; s1s <- c(0.4, -0.2, 0.1); lami <- 0.5
  m <- length(s1s)
  K <- rbind(cbind(c(k, 1), matrix(0, 2, m)), cbind(0, diag(m)))
  M <- rbind(c(g11, s1s), cbind(s1s, diag(lami, m) + tcrossprod(s1s) / g11))
  lam <- c(k * sqrt(g11), sqrt(g11), s1s / sqrt(g11))
  G <- r4spline(m + 2, c(lam, lami), ridge = 0)[[1]]
  expect_equal(G, K %*% M %*% t(K))
  expect_equal(qr(G)$rank, m + 1)                 # singular without the ridge
})

test_that("r4spline ridge sits on the linear block and makes G positive definite", {
  lam <- c(0.2, 1.1, 0.5, -0.3, 0.1); kap <- c(lam, 0.4)
  d <- r4spline(5, kap, ridge = 1e-4)[[1]] - r4spline(5, kap, ridge = 0)[[1]]
  expect_equal(d, diag(c(1, 1, 0, 0, 0)) * 1e-4 * sum(lam[1:2]^2))
  expect_true(min(eigen(r4spline(5, kap)[[1]], symmetric = TRUE)$values) > 0)
})

test_that("r4spline derivatives match numerical derivatives, with and without ridge", {
  kap <- c(0.2, 1.1, 0.5, -0.3, 0.1, 0.7, 0.4)
  for (rd in c(0, 1e-2)) {
    out <- r4spline(6, kap, ridge = rd)
    for (j in seq_along(kap)) {
      kp <- kap; km <- kap; h <- 1e-6
      kp[j] <- kp[j] + h; km[j] <- km[j] - h
      num <- (r4spline(6, kp, ridge = rd)[[1]] - r4spline(6, km, ridge = rd)[[1]]) / (2 * h)
      expect_equal(out[[j + 1]], num, tolerance = 1e-6)
    }
  }
})

test_that("r4spline with the linear direction fixed is r1spline on the combined column", {
  set.seed(4)
  t <- seq(0, 1, length = 9); Z <- matrix(rnorm(9 * 3), 9)
  phi <- 0.7; rho <- 1.3; ls <- c(0.5, -0.3, 0.2); s2 <- 0.4
  A4 <- cbind(1, t, Z); A1 <- cbind(cos(phi) + t * sin(phi), Z)
  G4 <- r4spline(5, c(rho * cos(phi), rho * sin(phi), ls, s2), ridge = 0)[[1]]
  G1 <- r1spline(4, c(rho, ls, s2))[[1]]
  expect_equal(A4 %*% G4 %*% t(A4), A1 %*% G1 %*% t(A1))
})

test_that("rrspline passes the ridge to r4spline", {
  kap <- c(0.2, 1.1, 0.5, -0.3, 0.1, 0.4)
  expect_equal(rrspline(5, kap, ridge = 1e-3), r4spline(5, kap, ridge = 1e-3))
  expect_error(rrspline(5, 1:4), "not the correct length")
})

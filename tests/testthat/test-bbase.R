test_that("bbase returns a basis of the expected size", {
  x <- seq(0, 1, length.out = 21)
  b <- bbase(x, 0, 1, nknots = 6, deg = 3)
  expect_equal(dim(b$Bs), c(length(x), 6 + 3 - 1))
  expect_length(b$area, ncol(b$Bs))
})

test_that("cubic B-splines sum to one inside the knot range", {
  x <- seq(0, 1, length.out = 21)
  b <- bbase(x, 0, 1, nknots = 6, deg = 3)
  expect_equal(unname(rowSums(b$Bs)), rep(1, length(x)), tolerance = 1e-10)
})

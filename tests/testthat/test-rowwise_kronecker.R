# rowwise_kronecker() is not part of splinetools yet; skip until it is added.
skip_if_not(exists("rowwise_kronecker", mode = "function"), "rowwise_kronecker() not implemented")

test_that("rowwise_kronecker works for two matrices", {
  A <- matrix(1:6, nrow = 2)       # 2x3
  B <- matrix(c(1,2,3,4), nrow = 2) # 2x2

  result <- rowwise_kronecker(list(A, B))

  expected <- rbind(
    kronecker(A[1, ], B[1, ]),
    kronecker(A[2, ], B[2, ])
  )

  expect_equal(result, expected)
})

test_that("rowwise_kronecker throws error for mismatched rows", {
  A <- matrix(1:6, nrow = 2)
  B <- matrix(1:6, nrow = 3)

  expect_error(rowwise_kronecker(list(A, B)), "same number of rows")
})

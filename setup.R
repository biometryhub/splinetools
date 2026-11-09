require(usethis)
usethis::use_git()
usethis::use_testthat()
usethis::use_test("rowwise_kronecker")

require(devtools)

devtools::test()

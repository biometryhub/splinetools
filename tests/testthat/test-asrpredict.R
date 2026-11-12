test_that("asrpredict uses the fit's own options and restores the session's", {
  skip_if_not_installed("asreml")
  skip_if_not_installed("MASS")
  suppressWarnings(suppressMessages(library(asreml)))
  data(mcycle, package = "MASS", envir = environment())
  ge <- globalenv()
  had <- exists("mcycle.test", envir = ge)
  assign("mcycle.test", mcycle, envir = ge)
  old <- asreml::asreml.options()
  on.exit({
    do.call(asreml::asreml.options, old)
    if (!had) rm("mcycle.test", envir = ge)
  })
  asreml::asreml.options(trace = FALSE, knots = 100)
  fm <- suppressWarnings(asreml::asreml(accel ~ 1 + times, random = ~ spl(times),
                                        data = mcycle.test))
  asreml::asreml.options(knots = 50)
  xx <- sort(unique(mcycle$times))
  fit.xx <- as.vector(tapply(fitted(fm), mcycle$times, mean))
  p <- suppressWarnings(asrpredict(fm, classify = "times", levels = list(times = xx), maxit = 1))
  expect_lt(max(abs(p$pvals$predicted.value - fit.xx)), 0.1)
  expect_equal(asreml::asreml.options()$knots, 50)       # session option restored
  ## plain predict uses the session option and gives a different curve
  p50 <- suppressWarnings(predict(fm, classify = "times", levels = list(times = xx), maxit = 1))
  expect_gt(max(abs(p50$pvals$predicted.value - fit.xx)), 1)
  ## splcheck: full rank by the fit's own knots, with a warning about the session option
  w <- character(0)
  st <- withCallingHandlers(splcheck(fm, data = mcycle),
                            warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  expect_true(st$full.rank)
  expect_true(any(grepl("predict\\(\\) would refit with 50", w)))
})

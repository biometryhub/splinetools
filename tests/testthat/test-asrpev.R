test_that("asrpev reproduces Cfixed and predict(), and evaluates curves anywhere", {
  skip_if_not_installed("asreml")
  skip_if(utils::packageVersion("asreml") < "4.3", "Cmatrix needs asreml 4.3 or later")
  suppressWarnings(suppressMessages(library(asreml)))
  set.seed(2)
  xs <- 0:10
  d <- expand.grid(x = xs, rep = 1:3, Gen = factor(paste0("G", 1:8)))
  gi <- as.integer(d$Gen)
  d$y <- sin(d$x / 2) + 0.3 * rnorm(8)[gi] + 0.05 * rnorm(8)[gi] * d$x + rnorm(nrow(d), sd = 0.2)
  kn <- c(rep(0, 4), 3, 7, rep(10, 4))
  Bfun <- function(x) splines::splineDesign(kn, x, ord = 4)
  ge <- globalenv()
  had <- exists("bcov.test", envir = ge)
  bcov <- data.frame(x = xs, Bfun(xs)); names(bcov)[-1] <- paste0("b", 1:6)
  assign("bcov.test", bcov, envir = ge)
  old <- asreml::asreml.options()
  on.exit({
    do.call(asreml::asreml.options, old)
    if (!had) rm("bcov.test", envir = ge)
  })
  asreml::asreml.options(trace = FALSE, Cmatrix = TRUE, Cfixed = TRUE)
  fm <- suppressWarnings(asreml::asreml(y ~ 1 + x, random = ~ mbf(B) + Gen + Gen:x, data = d,
                                        mbf = list(B = list(key = c("x", "x"), cov = "bcov.test"))))
  expect_error(asrpev(list(), "x"), "Cmatrix")

  ## effects mode: the fixed block is Cfixed (which already includes sigma2)
  pf <- asrpev(fm, c("(Intercept)", "x"))
  expect_equal(unname(pf$vcov), unname(as.matrix(fm$Cfixed)), tolerance = 1e-8)
  expect_error(asrpev(fm, "nonsense"), "not in the model")

  ## curves mode at the data values: as predict()
  des <- list("(Intercept)" = 1, x = xs, "mbf(B)" = Bfun(xs), Gen = 1, "Gen:x" = xs)
  cv <- asrpev(fm, factor = "Gen", design = des)
  pr <- suppressWarnings(predict(fm, classify = "Gen:x", levels = list(x = xs),
                                 vcov = TRUE, maxit = 1))
  pv <- pr$pvals
  expect_identical(as.character(pv$Gen), rep(rownames(cv$coef), each = length(xs)))
  expect_equal(as.vector(t(cv$coef)), pv$predicted.value, tolerance = 1e-4)
  expect_equal(unname(cv$vcov), unname(as.matrix(pr$vcov)), tolerance = 1e-4)

  ## on a basis: coefficients and vcov map back to the values
  tb <- Bfun(xs)                            # cubic B-splines span 1 and x too
  cb <- asrpev(fm, factor = "Gen", design = des, basis = tb)
  expect_equal(cb$coef %*% t(tb), cv$coef, tolerance = 1e-8, ignore_attr = TRUE)
  K <- kronecker(diag(8), tb)
  expect_equal(K %*% cb$vcov %*% t(K), cv$vcov, tolerance = 1e-8, ignore_attr = TRUE)

  ## between the data values: the curves are the bases times the effects
  xg <- seq(0, 10, by = 0.25)
  cg <- asrpev(fm, factor = "Gen", design = list("(Intercept)" = 1, x = xg, "mbf(B)" = Bfun(xg),
                                                  Gen = 1, "Gen:x" = xg))
  th <- c(fm$coefficients$fixed[, 1], fm$coefficients$random[, 1])
  g3 <- th["(Intercept)"] + th["x"] * xg + drop(Bfun(xg) %*% th[startsWith(names(th), "mbf(B)")]) +
    th["Gen_G3"] + th["Gen_G3:x"] * xg
  expect_equal(unname(cg$coef["G3", ]), unname(g3), tolerance = 1e-8)
  expect_true(all(diag(cg$vcov) > 0))

  ## wrong design dimensions are caught
  expect_error(asrpev(fm, factor = "Gen", design = list("mbf(B)" = Bfun(xs)[, 1:5], Gen = 1)),
               "columns")
})

test_that("asrpev identifies str() effects from the design matrix when asreml mislabels them", {
  skip_if_not_installed("asreml")
  skip_if(utils::packageVersion("asreml") < "4.3", "Cmatrix needs asreml 4.3 or later")
  suppressWarnings(suppressMessages(library(asreml)))
  old <- asreml::asreml.options()
  on.exit(do.call(asreml::asreml.options, old))
  ## the VSNi example: Block before str(), Block:xf listed before xf
  set.seed(20261119)
  ng <- 40
  d <- expand.grid(Gen = factor(sprintf("G%02d", 1:ng)), x = 0:4, Rep = factor(1:2))
  d$Block <- factor(paste0("B", (as.integer(d$Rep) - 1) * 4 + as.integer(d$Gen) %% 4 + 1))
  d$xf <- factor(d$x)
  ab <- matrix(rnorm(2 * ng), ng) %*% chol(matrix(c(1, 0.6, 0.6, 0.5), 2))
  d$y <- 10 + 2 * d$x + ab[as.integer(d$Gen), 1] + ab[as.integer(d$Gen), 2] * d$x +
    rnorm(8, sd = 0.7)[as.integer(d$Block)] + rnorm(5, sd = 0.5)[as.integer(d$xf)] +
    rnorm(40, sd = 0.3)[(as.integer(d$Block) - 1) * 5 + as.integer(d$xf)] + rnorm(nrow(d), sd = 0.5)
  asreml::asreml.options(trace = FALSE, Cmatrix = TRUE, design = FALSE)
  rnd <- ~ Block + str(~ Gen + Gen:x, ~ us(2):id(Gen)) + Block:xf + xf
  f0 <- suppressWarnings(asreml::asreml(y ~ 1 + x, random = rnd, data = d))
  expect_error(asrpev(f0, "Block"), "design = TRUE")
  asreml::asreml.options(design = TRUE)
  f <- suppressWarnings(asreml::asreml(y ~ 1 + x, random = rnd, data = d))
  tm <- names(f$G.param)
  expect_message(ap <- asrpev(f, "Block"), "labels were wrong")
  pr <- suppressWarnings(predict(f, classify = "Block", ignore = setdiff(tm, "Block"), maxit = 1, vcov = TRUE))
  p0 <- suppressWarnings(predict(f, classify = "Block", ignore = tm, maxit = 1)$pvals$predicted.value)
  b <- ap$coef[paste0("Block_", pr$pvals$Block)]
  expect_equal(unname(b), pr$pvals$predicted.value - p0, tolerance = 1e-3)
  ## curves from the str() components
  grid <- c(0, 1.5, 4)
  cv <- suppressMessages(asrpev(f, factor = "Gen",
                                design = list("(Intercept)" = 1, x = grid, Gen = 1, "Gen:x" = grid)))
  pg <- suppressWarnings(predict(f, classify = "Gen:x", levels = list(x = grid),
                                 ignore = c("Block", "Block:xf", "xf"), maxit = 1, vcov = TRUE))
  o <- order(pg$pvals$Gen, pg$pvals$x)
  expect_equal(as.vector(t(cv$coef[levels(d$Gen), ])), pg$pvals$predicted.value[o], tolerance = 1e-3)
  expect_equal(unname(cv$vcov), unname(as.matrix(pg$vcov)[o, o]), tolerance = 1e-3)
})

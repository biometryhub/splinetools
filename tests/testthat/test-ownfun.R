test_that("ownfun gives the same result as passing the argument directly", {
  Bl <- cbind(1, seq(0, 1, length = 6), seq(0, 1, length = 6)^2)
  kap <- c(1, 0.5, 0.5)
  f <- ownfun(adapBs, C = Bl)
  expect_equal(names(formals(f)), c("order", "kappa"))
  expect_equal(f(6, kap), adapBs(6, kap, C = Bl))
  ## name given as a string
  expect_equal(ownfun("adapBs", C = Bl)(6, kap), adapBs(6, kap, C = Bl))
})

test_that("ownfun stores the argument at creation time", {
  Bl <- cbind(1, seq(0, 1, length = 5))
  f <- ownfun(varhet, Bs = Bl)
  ref <- varhet(5, c(1, 2), Bs = Bl)
  Bl <- Bl * 10                         # changing Bl later has no effect
  expect_equal(f(5, c(1, 2)), ref)
})

test_that("ownfun works for adapncss with a QG object", {
  k <- c(0, 1, 2.5, 3, 4.5, 6, 6.5)
  qg <- QG(k)
  f <- ownfun(adapncss, QGobj = qg)
  expect_equal(f(length(k) - 2, rep(1, length(k) - 1)),
               adapncss(length(k) - 2, rep(1, length(k) - 1), qg))
})

test_that("ownfun checks its arguments", {
  Bl <- diag(3)
  expect_error(ownfun(adapBs), "no extra arguments")
  expect_error(ownfun(adapBs, Bl), "must be named")
  expect_error(ownfun(adapBs, B = Bl), "has no argument")
  expect_error(ownfun(adapBs, kappa = 1, C = Bl), "cannot be bound")
})

test_that("an ownfun function fits the same model as the global Bs", {
  skip_if_not_installed("asreml")
  skip_if_not_installed("MASS")
  suppressWarnings(suppressMessages(library(asreml)))
  asreml::asreml.options(trace = FALSE)
  data(mcycle, package = "MASS", envir = environment())
  xx <- sort(unique(mcycle$times))
  ## asreml looks up mbf data frames and own functions in the global
  ## environment, so the test objects are put there and removed afterwards
  ge <- globalenv()
  nms <- c("Bs20.test", "adap.test", "Bs")
  old <- mget(nms, envir = ge, ifnotfound = list(NULL))
  on.exit({
    rm(list = intersect(nms, ls(ge)), envir = ge)
    for (n in nms) if (!is.null(old[[n]])) assign(n, old[[n]], envir = ge)
  })
  assign("Bs20.test", Bspline(xx, min(xx), max(xx), nknots = 20, deg = 3,
                              xname = "times")$Bs, envir = ge)
  dx <- 1:(ncol(ge$Bs20.test) - 1)
  Bl <- as.matrix(Bspline(dx, min(dx), max(dx), nknots = 3, deg = 3,
                          xname = "nbasis")$Bs[, -1]) * 100
  np <- ncol(Bl)
  fit <- function(fname) {
    rnd <- stats::as.formula(sprintf(
      '~ own(mbf(bsp), "%s", rep(0.1, %d), rep("V", %d), rep("P", %d))',
      fname, np, np, np), env = ge)
    suppressWarnings(asreml::asreml(accel ~ 1, random = rnd, data = mcycle,
      mbf = list(bsp = list(key = c("times", "times"), cov = "Bs20.test")),
      maxit = 50))
  }
  assign("Bs", Bl, envir = ge)
  f.global <- fit("adapBs")
  rm("Bs", envir = ge)
  assign("adap.test", ownfun(adapBs, C = Bl), envir = ge)
  f.own <- fit("adap.test")
  expect_equal(f.own$loglik, f.global$loglik, tolerance = 1e-6)
})

test_that("two own() terms from the same base function keep separate C", {
  skip_if_not_installed("asreml")
  skip_if_not_installed("MASS")
  suppressWarnings(suppressMessages(library(asreml)))
  asreml::asreml.options(trace = FALSE, ai.sing = TRUE)
  data(mcycle, package = "MASS", envir = environment())
  mcycle$grp <- factor(rep(1:2, length.out = nrow(mcycle)))
  xx <- sort(unique(mcycle$times))
  ge <- globalenv()
  nms <- c("BsA.test", "BsB.test", "adapA.test", "adapB.test")
  old <- mget(nms, envir = ge, ifnotfound = list(NULL))
  on.exit({
    rm(list = intersect(nms, ls(ge)), envir = ge)
    for (n in nms) if (!is.null(old[[n]])) assign(n, old[[n]], envir = ge)
  })
  mkBl <- function(B, k) {
    d <- 1:(ncol(B) - 1)
    as.matrix(Bspline(d, min(d), max(d), nknots = k, deg = 3, xname = "nb")$Bs[, -1]) * 100
  }
  assign("BsA.test", Bspline(xx, min(xx), max(xx), nknots = 20, deg = 3, xname = "times")$Bs, envir = ge)
  assign("BsB.test", Bspline(xx, min(xx), max(xx), nknots = 10, deg = 3, xname = "times")$Bs, envir = ge)
  BlA <- mkBl(ge$BsA.test, 3); BlB <- mkBl(ge$BsB.test, 2)
  assign("adapA.test", ownfun(adapBs, C = BlA), envir = ge)
  assign("adapB.test", ownfun(adapBs, C = BlB), envir = ge)
  nA <- ncol(BlA); nB <- ncol(BlB)
  rnd <- stats::as.formula(sprintf(paste0(
    '~ own(mbf(bspA), "adapA.test", rep(0.1, %d), rep("V", %d), rep("P", %d)) +',
    ' grp:own(mbf(bspB), "adapB.test", rep(0.1, %d), rep("V", %d), rep("P", %d))'),
    nA, nA, nA, nB, nB, nB), env = ge)
  fm <- suppressWarnings(asreml::asreml(accel ~ grp, random = rnd, data = mcycle,
    mbf = list(bspA = list(key = c("times", "times"), cov = "BsA.test"),
               bspB = list(key = c("times", "times"), cov = "BsB.test")), maxit = 50))
  vc <- summary(fm)$varcomp
  expect_equal(sum(startsWith(rownames(vc), "mbf(bspA)")), nA)
  expect_equal(sum(startsWith(rownames(vc), "grp:mbf(bspB)")), nB)
  expect_true(nA != nB)
})

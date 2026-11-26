test_that(".reducedterms keeps the positive levels of at() terms", {
  labels <- c("mbf(zs)", "at(dfac):Rep", "Plot", "mbf(ds):mbf(ru)", "Gen:dfac",
              "str(~Gen + Gen:ds, ~corh(2):id(Gen))")
  comp <- c("mbf(zs)", "at(dfac, '0'):Rep", "at(dfac, '189'):Rep", "at(dfac, '610'):Rep",
            "Plot", "mbf(ds):mbf(ru)", "Gen:dfac",
            "Gen+Gen:ds!corh(2)!cor", "Gen+Gen:ds!corh(2)_1", "Gen+Gen:ds!corh(2)_2")
  bound <- c("P", "B", "P", "P", "B", "P", "S", "U", "B", "P")
  r <- splinetools:::.reducedterms(labels, comp, bound)
  expect_equal(r$labels, c("mbf(zs)", "at(dfac, c('189', '610')):Rep", "mbf(ds):mbf(ru)",
                           "str(~Gen + Gen:ds, ~corh(2):id(Gen))"))
  expect_setequal(r$removed, c("at(dfac, '0'):Rep", "Plot", "Gen:dfac"))
})

test_that(".reducedterms drops an at() term with no positive level, and respects codes", {
  labels <- c("at(dfac):Range", "Plot")
  comp <- c("at(dfac, '0'):Range", "at(dfac, '70'):Range", "Plot")
  bound <- c("B", "B", "S")
  r <- splinetools:::.reducedterms(labels, comp, bound)
  expect_equal(r$labels, character(0))
  r2 <- splinetools:::.reducedterms(labels, comp, bound, codes = "B")
  expect_equal(r2$labels, "Plot")
})

test_that(".reducedterms reduces an at() term that already selects levels", {
  ## a second reduction, of a fit from asrreduce (grain fill, 27 Nov 2026)
  labels <- c('at(dfac, c("0", "189", "512")):Range', 'at(dfac, c("189")):Rep', "Plot")
  comp <- c("at(dfac, '0'):Range", "at(dfac, '189'):Range", "at(dfac, '512'):Range",
            "at(dfac, '189'):Rep", "Plot")
  bound <- c("P", "B", "P", "B", "P")
  r <- splinetools:::.reducedterms(labels, comp, bound)
  expect_equal(r$labels, c("at(dfac, c('0', '512')):Range", "Plot"))
  expect_setequal(r$removed, c("at(dfac, '189'):Range", "at(dfac, '189'):Rep"))
  ## levels selected by number: the components still carry the level names
  r2 <- splinetools:::.reducedterms("at(dfac, c(1, 2)):Rep", c("at(dfac, '0'):Rep", "at(dfac, '70'):Rep"),
                                    c("B", "P"))
  expect_equal(r2$labels, "at(dfac, c('70')):Rep")
  ## nothing on the boundary: the term is kept as written
  r3 <- splinetools:::.reducedterms('at(dfac, c("0", "189")):Range',
                                    c("at(dfac, '0'):Range", "at(dfac, '189'):Range"), c("P", "P"))
  expect_equal(r3$labels, 'at(dfac, c("0", "189")):Range')
})

test_that(".reducedterms matches interactions whatever the order of the factors", {
  ## terms() writes Gen:mbf(zs) as mbf(zs):Gen; asreml names it Gen:mbf(zs)
  labels <- c("mbf(zs)", "mbf(zs):Gen", "at(dfac):Run", "mbf(ds):mbf(ru)")
  comp <- c("mbf(zs)", "Gen:mbf(zs)", "at(dfac, '70'):Run", "at(dfac, '189'):Run", "mbf(ds):mbf(ru)")
  bound <- c("P", "B", "P", "P", "P")
  r <- splinetools:::.reducedterms(labels, comp, bound)
  expect_equal(r$labels, c("mbf(zs)", "at(dfac):Run", "mbf(ds):mbf(ru)"))
  expect_equal(r$removed, "Gen:mbf(zs)")
})

test_that(".atterm finds the factor and the rest of an at() term", {
  expect_equal(splinetools:::.atterm("at(dfac):Rep"), list(fac = "dfac", rest = ":Rep"))
  expect_equal(splinetools:::.atterm('at(dfac, c("1", "2")):mbf(x):Gen'),
               list(fac = "dfac", rest = ":mbf(x):Gen"))
  expect_null(splinetools:::.atterm("mbf(zs):Gen"))
  expect_null(splinetools:::.atterm("at(dfac)"))
})

test_that(".hasfactor finds the factor anywhere in a term name", {
  tm <- c("mbf(zs)", "Gen", "Gen:mbf(zs)", "Gen+Gen:ds", "mbf(as):Gen+mbf(dummy):Gen",
          "Gen:dfac", "at(dfac, '189'):Rep", "Genotype:ds", "Gen:mbf(as)")
  expect_equal(splinetools:::.hasfactor(tm, "Gen"),
               c(FALSE, TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, TRUE))
})

test_that(".ownrows picks the parameters of an own() term", {
  comp <- c("dfac:Plot!R", "dfac:Plot!dfac.1", "dfac:Plot!dfac.12", "Gen:mbf(as)!mbf(as).3",
            "at(dfac, '0'):Rep", "dfac.2")
  expect_equal(splinetools:::.ownrows(comp, "dfac"), c(FALSE, TRUE, TRUE, FALSE, FALSE, FALSE))
  expect_equal(splinetools:::.ownrows(comp, "mbf(as)"), c(FALSE, FALSE, FALSE, TRUE, FALSE, FALSE))
  expect_equal(splinetools:::.ownrows(comp, character(0)), rep(FALSE, 6))
})

test_that(".findown and .replaceown edit the own() call in a formula", {
  f <- ~ own(dfac, "vh", rep(0.1, 5), rep("V", 5), rep("P", 5)):Plot
  oc <- splinetools:::.findown(f, "vh")
  expect_identical(oc[[3]], "vh")
  new <- oc; new[[3]] <- "vh.r"; new[[4]] <- c(1, 2, 3)
  g <- splinetools:::.replaceown(f, "vh", new)
  expect_identical(splinetools:::.findown(g, "vh.r")[[4]], c(1, 2, 3))
  expect_null(splinetools:::.findown(g, "vh"))
})

test_that(".finddiagmbf finds diag/idh(mbf()) terms only", {
  f <- ~ diag(mbf(Bs), init = b0) + mbf(Zs) + Gen:idh(mbf(as)) + diag(Site)
  tms <- splinetools:::.finddiagmbf(f)
  expect_length(tms, 2)
  expect_identical(tms[[1]][[2]], quote(mbf(Bs)))
  expect_identical(tms[[2]][[2]], quote(mbf(as)))
})

test_that(".reducembf drops boundary columns of the mbf data frame", {
  e <- new.env()
  assign("Bs.df", data.frame(x = 1:3, x.1 = 1, x.2 = 2, x.3 = 3, x.4 = 4), envir = e)
  cl <- list(quote(asreml), random = quote(~ diag(mbf(Bs), init = b0) + Rep),
             mbf = quote(list(Bs = list(key = c("x", "x"), cov = "Bs.df"))))
  v <- data.frame(component = c(5, 1e-6, 7, 1e-5, 2),
                  bound = c("P", "B", "P", "S", "P"),
                  row.names = c(paste0("mbf(Bs)!mbf(Bs)_x.", 1:4), "Rep"))
  r <- splinetools:::.reducembf(cl, v, c("B", "S"), e)
  expect_equal(r$removed, c("mbf(Bs)!mbf(Bs)_x.2", "mbf(Bs)!mbf(Bs)_x.4"))
  expect_equal(names(get("Bs.df.r", envir = e)), c("x", "x.1", "x.3"))
  expect_identical(eval(r$call$mbf)$Bs$cov, "Bs.df.r")
  tm <- splinetools:::.finddiagmbf(r$call$random)[[1]]
  expect_equal(tm[["init"]], c(5, 7))
  ## a second reduction gets a new name; nothing on the boundary: NULL
  splinetools:::.reducembf(cl, v, c("B", "S"), e)
  expect_true(exists("Bs.df.r2", envir = e))
  v$bound[] <- "P"
  expect_null(splinetools:::.reducembf(cl, v, c("B", "S"), e))
})

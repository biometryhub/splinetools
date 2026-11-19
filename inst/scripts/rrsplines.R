library(asreml)
library(splinetools)
library(ggplot2)
asreml.options(Cfixed = TRUE, extra = 3, ai.sing = TRUE)
data(grainfill, package = "splinetools")
grainfill$dsm <- grainfill$ds - mean(grainfill$ds)   # mean centred



ggplot(grainfill, aes(x = dc, y = gf, group = Plot)) +
  geom_line(alpha = 0.3) +
  labs(x = "degree days", y = "grain fill (ear weight)")

myds <- sort(unique(grainfill$ds))
mydsm <- sort(unique(grainfill$dsm))
mydc <- sort(unique(grainfill$dc))

## Tensor B-spline surface: time, run and range
Bs.dd <- Bspline(myds, 0, 1, 5, 3, xname = "ds")$Bs
Bs.ru <- Bspline(sort(unique(grainfill$run)), 1, 28, 14, 3, xname = "run")$Bs
Bs.ra <- Bspline(sort(unique(grainfill$range)), 1, 6, 3, 3, xname = "range")$Bs

## Residual variance over time: varhet with this basis bound by ownfun
Bs.vh <- as.matrix(Bspline(mydc, 0, 1207, 3, 3, xname = "dc")$Bs[, -1])
vh <- ownfun(varhet, Bs = Bs.vh)

## P-splines (6 knots, cubic, second differences) on scaled and centred time
Ps.obj <- Pspline(myds, min(myds), max(myds), nknots = 6, 3, 2, xname = "ds")
Zsp <- Ps.obj$Zs
Psm.obj <- Pspline(mydsm, min(mydsm), max(mydsm), nknots = 6, 3, 2, xname = "dsm")
Zsmp <- Psm.obj$Zs



fm <- asreml(gf ~ 1 + ds,
             random = ~ mbf(zs) + Gen + Gen:ds + Gen:mbf(zs) + Gen:dfac +
               at(dfac):Rep + at(dfac):Run + at(dfac):Range + Plot + Plot:mbf(ds) +
               mbf(ds) + mbf(ru) + mbf(ra) +
               mbf(ds):mbf(ru) + mbf(ds):mbf(ra) + mbf(ru):mbf(ra) +
               mbf(ds):mbf(ru):mbf(ra),
             residual = ~ own(dfac, "vh", rep(0.1, dim(Bs.vh)[2]),
                              rep("V", dim(Bs.vh)[2]),
                              rep("P", dim(Bs.vh)[2])):Plot,
             mbf = list(zs = list(key = c("ds", "ds"), cov = "Zsp"),
                        ds = list(key = c("ds", "ds"), cov = "Bs.dd"),
                        ru = list(key = c("run", "run"), cov = "Bs.ru"),
                        ra = list(key = c("range", "range"), cov = "Bs.ra")),
             data = grainfill, maxit = 50, workspace = "10Gb")

fmm <- asreml(gf ~ 1 + dsm,
              random = ~ mbf(zs) + Gen + Gen:dsm + Gen:mbf(zs) + Gen:dfac +
                at(dfac):Rep + at(dfac):Run + at(dfac):Range + Plot + Plot:mbf(ds) +
                mbf(ds) + mbf(ru) + mbf(ra) +
                mbf(ds):mbf(ru) + mbf(ds):mbf(ra) + mbf(ru):mbf(ra) +
                mbf(ds):mbf(ru):mbf(ra),
              residual = ~ own(dfac, "vh", rep(0.1, dim(Bs.vh)[2]),
                               rep("V", dim(Bs.vh)[2]),
                               rep("P", dim(Bs.vh)[2])):Plot,
              mbf = list(zs = list(key = c("dsm", "dsm"), cov = "Zsmp"),
                         ds = list(key = c("ds", "ds"), cov = "Bs.dd"),
                         ru = list(key = c("run", "run"), cov = "Bs.ru"),
                         ra = list(key = c("range", "range"), cov = "Bs.ra")),
              data = grainfill, maxit = 50, workspace = "10Gb")

tstart <- function(sv, indep, slope) {
  gam <- sv$vparameters
  gam$Value[gam$Constraint == "B"] <- 0.1
  gam$Constraint[gam$Constraint == "B"] <- "P"
  vc <- summary(indep)$varcomp
  v0 <- function(term) if (vc[term, "bound"] == "B") 0.1 else vc[term, "component"]
  str.name <- paste0("Gen+Gen:", slope, "!corh(2)_")
  gam$Value[gam$Component == paste0(str.name, 1)] <- v0("Gen")
  gam$Value[gam$Component == paste0(str.name, 2)] <- v0(paste0("Gen:", slope))
  gam
}

fmt.call <- quote(asreml(gf ~ 1 + ds,
  random = ~ mbf(zs) + str(~ Gen + Gen:ds, ~ corh(2):id(Gen)) +
    Gen:mbf(zs) + Gen:dfac + at(dfac):Rep + at(dfac):Run + at(dfac):Range +
    Plot + Plot:mbf(ds) + mbf(ds) + mbf(ru) + mbf(ra) +
    mbf(ds):mbf(ru) + mbf(ds):mbf(ra) + mbf(ru):mbf(ra) +
    mbf(ds):mbf(ru):mbf(ra),
  residual = ~ own(dfac, "vh", rep(0.1, dim(Bs.vh)[2]),
                   rep("V", dim(Bs.vh)[2]), rep("P", dim(Bs.vh)[2])):Plot,
  mbf = list(zs = list(key = c("ds", "ds"), cov = "Zsp"),
             ds = list(key = c("ds", "ds"), cov = "Bs.dd"),
             ru = list(key = c("run", "run"), cov = "Bs.ru"),
             ra = list(key = c("range", "range"), cov = "Bs.ra")),
  data = grainfill, maxit = 50, workspace = "10Gb"))

fmt.sv <- eval(as.call(c(as.list(fmt.call), start.values = TRUE,
                         G.param = quote(fm$G.param), R.param = quote(fm$R.param))))
gam.t <- tstart(fmt.sv, fm, "ds")
fmt <- eval(as.call(c(as.list(fmt.call), G.param = quote(gam.t), R.param = quote(gam.t))))

fmtm.call <- quote(asreml(gf ~ 1 + dsm,
  random = ~ mbf(zs) + str(~ Gen + Gen:dsm, ~ corh(2):id(Gen)) +
    Gen:mbf(zs) + Gen:dfac + at(dfac):Rep + at(dfac):Run + at(dfac):Range +
    Plot + Plot:mbf(ds) + mbf(ds) + mbf(ru) + mbf(ra) +
    mbf(ds):mbf(ru) + mbf(ds):mbf(ra) + mbf(ru):mbf(ra) +
    mbf(ds):mbf(ru):mbf(ra),
  residual = ~ own(dfac, "vh", rep(0.1, dim(Bs.vh)[2]),
                   rep("V", dim(Bs.vh)[2]), rep("P", dim(Bs.vh)[2])):Plot,
  mbf = list(zs = list(key = c("dsm", "dsm"), cov = "Zsmp"),
             ds = list(key = c("ds", "ds"), cov = "Bs.dd"),
             ru = list(key = c("run", "run"), cov = "Bs.ru"),
             ra = list(key = c("range", "range"), cov = "Bs.ra")),
  data = grainfill, maxit = 50, workspace = "10Gb"))

fmtm.sv <- eval(as.call(c(as.list(fmtm.call), start.values = TRUE,
                          G.param = quote(fmm$G.param), R.param = quote(fmm$R.param))))
gam.tm <- tstart(fmtm.sv, fmm, "dsm")
fmtm <- eval(as.call(c(as.list(fmtm.call), G.param = quote(gam.tm), R.param = quote(gam.tm))))

Asp <- rrbasis(Ps.obj)
head(Asp, 3)

vc <- summary(fmt)$varcomp
if (any(vc[c("Gen+Gen:ds!corh(2)_1", "Gen+Gen:ds!corh(2)_2"), "bound"] == "B"))
  stop("the intercept or slope variance is on its boundary, so their ",
       "correlation is not estimable: use the reduced rank form (rrspline ",
       "with q + 1 parameters) or r1spline without that column")
r <- vc["Gen+Gen:ds!corh(2)!cor", "component"]
v1 <- vc["Gen+Gen:ds!corh(2)_1", "component"]
v2 <- vc["Gen+Gen:ds!corh(2)_2", "component"]
l21 <- r * sqrt(v1 * v2) / v1
init <- c(rep(0.001, 12), l21, v1, v2 - l21^2 * v1,
          vc["Gen:mbf(zs)", "component"])
round(init[13:16], 4)

fmtb.call <- quote(asreml(gf ~ 1 + ds,
  random = ~ mbf(zs) +
    Gen:own(mbf(as), "rrspline", init = init,
            type = c(rep("C", 13), rep("V", 3)),
            con = c(rep("U", 13), rep("P", 3))) +
    Gen:dfac + at(dfac):Rep + at(dfac):Run + at(dfac):Range + Plot + Plot:mbf(ds) +
    mbf(ds) + mbf(ru) + mbf(ra) +
    mbf(ds):mbf(ru) + mbf(ds):mbf(ra) + mbf(ru):mbf(ra) +
    mbf(ds):mbf(ru):mbf(ra),
  residual = ~ own(dfac, "vh", rep(0.1, dim(Bs.vh)[2]),
                   rep("V", dim(Bs.vh)[2]), rep("P", dim(Bs.vh)[2])):Plot,
  mbf = list(zs = list(key = c("ds", "ds"), cov = "Zsp"),
             as = list(key = c("ds", "ds"), cov = "Asp"),
             ds = list(key = c("ds", "ds"), cov = "Bs.dd"),
             ru = list(key = c("run", "run"), cov = "Bs.ru"),
             ra = list(key = c("range", "range"), cov = "Bs.ra")),
  data = grainfill, maxit = 50, workspace = "10Gb"))

fmtb.sv <- eval(as.call(c(as.list(fmtb.call), start.values = TRUE,
                          G.param = quote(fmt$G.param), R.param = quote(fmt$R.param))))
gam.tb <- fmtb.sv$vparameters
gam.tb$Value[gam.tb$Constraint == "B"] <- 0.00001
gam.tb$Constraint[gam.tb$Constraint == "B"] <- "P"
fmtb <- eval(as.call(c(as.list(fmtb.call), G.param = quote(gam.tb), R.param = quote(gam.tb))))

Cs <- ncss(myds, 0, 1, xname = "ds")$Zs
fmcs <- asreml(gf ~ 1 + ds,
               random = ~ mbf(cs) +
                 str(~ Gen + Gen:dsm, ~ corh(2):id(Gen)) + Gen:mbf(cs) +
                 at(dfac):Rep + at(dfac):Run + at(dfac):Range + Plot + Plot:mbf(ds) +
                 mbf(ds) + mbf(ru) + mbf(ra) +
                 mbf(ds):mbf(ru) + mbf(ds):mbf(ra) + mbf(ru):mbf(ra) +
                 mbf(ds):mbf(ru):mbf(ra),
               residual = ~ own(dfac, "vh", rep(0.1, dim(Bs.vh)[2]),
                                rep("V", dim(Bs.vh)[2]),
                                rep("P", dim(Bs.vh)[2])):Plot,
               mbf = list(cs = list(key = c("ds", "ds"), cov = "Cs"),
                          ds = list(key = c("ds", "ds"), cov = "Bs.dd"),
                          ru = list(key = c("run", "run"), cov = "Bs.ru"),
                          ra = list(key = c("range", "range"), cov = "Bs.ra")),
               data = grainfill, maxit = 50, workspace = "10Gb")
vcs <- summary(fmcs)$varcomp
vcs[grep("^Gen", rownames(vcs)), c("component", "bound")]

rc <- vcs["Gen+Gen:dsm!corh(2)!cor", "component"]
v1 <- vcs["Gen+Gen:dsm!corh(2)_1", "component"]
v2 <- vcs["Gen+Gen:dsm!corh(2)_2", "component"]
bnd <- vcs[c("Gen+Gen:dsm!corh(2)_1", "Gen+Gen:dsm!corh(2)_2"), "bound"]
if (bnd[2] == "B") stop("the slope variance is on its boundary: use r1spline ",
                        "on the basis without the slope column")
kc <- if (bnd[1] == "B") 0 else sign(rc) * sqrt(v1 / v2)  # centred time
k <- kc - mean(grainfill$ds)                              # uncentred time
init.cs <- c(sqrt(v2) * c(k, 1, rep(0.001, 9)), vcs["Gen:mbf(cs)", "component"])
round(init.cs[c(1, 2, 12)], 4)

## the basis [1, t, Zs(t)] for the NCSS
Cspl <- cbind.data.frame(ds = Cs$ds, 1, Cs$ds, as.matrix(Cs[, -1]))
names(Cspl) <- c("ds", paste("ds", 1:11, sep = "."))

## one zero column: the space for the factor in rr(11, 1)
Bs.dum1 <- data.frame(ds = Cs$ds, ds.1 = 0)
fmncss.call <- quote(asreml(gf ~ 1 + ds,
  random = ~ mbf(ns) +
    str(~ mbf(cs):Gen + mbf(dummy):Gen, ~ rr(11, 1):id(Gen)) + Gen:mbf(ns) +
    Gen:dfac + at(dfac):Rep + at(dfac):Run + at(dfac):Range +
    Plot + Plot:mbf(ds) + mbf(ds) + mbf(ru) + mbf(ra) +
    mbf(ds):mbf(ru) + mbf(ds):mbf(ra) + mbf(ru):mbf(ra) +
    mbf(ds):mbf(ru):mbf(ra),
  residual = ~ own(dfac, "vh", rep(0.1, dim(Bs.vh)[2]),
                   rep("V", dim(Bs.vh)[2]), rep("P", dim(Bs.vh)[2])):Plot,
  mbf = list(cs = list(key = c("ds", "ds"), cov = "Cspl"),
             dummy = list(key = c("ds", "ds"), cov = "Bs.dum1"),
             ns = list(key = c("ds", "ds"), cov = "Cs"),
             ds = list(key = c("ds", "ds"), cov = "Bs.dd"),
             ru = list(key = c("run", "run"), cov = "Bs.ru"),
             ra = list(key = c("range", "range"), cov = "Bs.ra")),
  data = grainfill, maxit = 50, workspace = "10Gb"))

## starting values: the loadings and lambda^{-1} from init.cs, the other
## terms from the translation invariant fit
fmncss.sv <- eval(as.call(c(as.list(fmncss.call), start.values = TRUE,
                            G.param = quote(fmcs$G.param), R.param = quote(fmcs$R.param))))
gam.cs <- fmncss.sv$vparameters.table
ld <- paste0("mbf(cs):Gen+mbf(dummy):Gen!", 1:11, "!fa1")
gam.cs$Value[match(ld, gam.cs$Component)] <- init.cs[1:11]
gam.cs$Constraint[match(ld, gam.cs$Component)] <- "U"
gam.cs$Value[gam.cs$Component == "Gen:mbf(ns)"] <- init.cs[12]
gam.cs$Value[gam.cs$Constraint == "B"] <- 0.00001
gam.cs$Constraint[gam.cs$Constraint == "B"] <- "P"
fmncss <- eval(as.call(c(as.list(fmncss.call), G.param = quote(gam.cs),
                         R.param = quote(gam.cs))))
fmncss <- update(fmncss, maxit = 10)

full <- list(fm = fm, fmm = fmm, fmt = fmt, fmtm = fmtm, fmtb = fmtb,
             fmncss = fmncss)
red <- lapply(full, function(m)
  asrreduce(asrrefit(m, trace = FALSE, envir = globalenv()), own = c(vh = "Bs"),
            envir = globalenv()))
data.frame(full = sapply(full, function(m) m$loglik),
           reduced = sapply(red, function(m) m$loglik),
           removed = sapply(red, function(m) length(attr(m, "removed"))),
           boundary = sapply(red, function(m)
             sum(summary(m)$varcomp$bound %in% c("B", "S"))))
red$fmtb$call$random
red$fmtb$call$residual
fm <- red$fm; fmm <- red$fmm; fmt <- red$fmt; fmtm <- red$fmtm
fmtb <- red$fmtb; fmncss <- red$fmncss

library(stringr)   # used by icREML
ic <- lmmtools::icREML(list(fm = fm, fmm = fmm, fmt = fmt, fmtm = fmtm,
                            fmtb = fmtb, fmncss = fmncss))
ic

vgen <- function(asr) {
  vc <- summary(asr)$varcomp
  vc[grep("^Gen(\\+|:ds|:dsm|:mbf|$)", rownames(vc)), c("component", "std.error")]
}
lapply(list(fm = fm, fmm = fmm, fmt = fmt, fmtm = fmtm), vgen)

kappa.tb <- summary(fmtb)$varcomp
kappa.tb <- kappa.tb$component[grep("mbf\\(as\\)", rownames(kappa.tb))]
Gg <- rrspline(8, kappa.tb)[[1]]
GgC <- Gg
GgC[lower.tri(GgC)] <- cov2cor(Gg)[lower.tri(Gg)]
round(GgC, 2)
round(solve(Gg), 2)

theta <- gencoef(fmtb, "Gen", "mbf(as)")
dim(theta)
tgrid <- seq(0, 1, by = 0.01)
gen.curves <- rrcurves(theta, Ps.obj, tgrid)

## long format for ggplot: one row per variety and time
long <- function(curves, x = 1207 * tgrid) {
  data.frame(Gen = rep(rownames(curves), times = length(x)),
             dc = rep(x, each = nrow(curves)),
             value = as.vector(curves))
}

ggplot(long(gen.curves), aes(x = dc, y = value, group = Gen)) +
  geom_line(alpha = 0.4) +
  labs(x = "degree days", y = "variety effect on grain fill")

cf.fixed <- fmtb$coefficients$fixed
cf.random <- fmtb$coefficients$random
u.zs <- cf.random[grep("^mbf\\(zs\\)_ds\\.[0-9]+$", rownames(cf.random)), 1]
u.ds <- cf.random[grep("^mbf\\(ds\\)_ds\\.[0-9]+$", rownames(cf.random)), 1]
if (length(u.ds) == 0) u.ds <- rep(0, 7)   # mbf(ds) removed (on the boundary)
theta.trend <- matrix(c(cf.fixed["(Intercept)", 1], cf.fixed["ds", 1], u.zs),
                      nrow = 1)
Bs.grid <- as.matrix(Bspline(tgrid, 0, 1, 5, 3, xname = "ds")$Bs[, -1])
trend <- as.vector(rrcurves(theta.trend, Ps.obj, tgrid)) +
  as.vector(Bs.grid %*% u.ds)
full.curves <- sweep(gen.curves, 2, trend, "+")

ggplot(long(full.curves), aes(x = dc, y = value, group = Gen)) +
  geom_line(alpha = 0.3) +
  geom_line(data = data.frame(dc = 1207 * tgrid, value = trend, Gen = "trend"),
            colour = "red", linewidth = 1) +
  labs(x = "degree days", y = "grain fill (ear weight)")

gen.rates <- rrcurves(theta, Ps.obj, tgrid, deriv = 1)
dBs.grid <- as.matrix(Bspline(tgrid, 0, 1, 5, 3, deriv = 1, xname = "ds")$dBs[, -1])
trend.rate <- as.vector(rrcurves(theta.trend, Ps.obj, tgrid, deriv = 1)) +
  as.vector(dBs.grid %*% u.ds)
full.rates <- sweep(gen.rates, 2, trend.rate, "+") / 1207

ggplot(long(full.rates), aes(x = dc, y = value, group = Gen)) +
  geom_line(alpha = 0.3) +
  labs(x = "degree days", y = "rate of grain fill (per degree day)")

vc.tb <- summary(fmtb)$varcomp
alpha.hat <- vc.tb$component[grep("^dfac:Plot!dfac\\.", rownames(vc.tb))]
## the basis functions used by the (possibly reduced) residual variance function
vh.name <- sub('^.*own\\(dfac, "([^"]+)".*$', "\\1",
               paste(deparse(fmtb$call$residual), collapse = ""))
vh.cols <- colnames(environment(get(vh.name))$args$Bs)
Bs.vh.grid <- as.matrix(Bspline(1207 * tgrid, 0, 1207, 3, 3, xname = "dc")$Bs[, -1])
Bs.vh.grid <- Bs.vh.grid[, vh.cols, drop = FALSE]
ggplot(data.frame(dc = 1207 * tgrid,
                  variance = as.vector(Bs.vh.grid %*% alpha.hat)),
       aes(x = dc, y = variance)) +
  geom_line() +
  labs(x = "degree days", y = "residual variance")

auc.tb <- 1207 * rrarea(theta, Ps.obj)
head(sort(auc.tb, decreasing = TRUE))

pred.as <- predict(fmtb, classify = "Gen:mbf(as)", only = "Gen:mbf(as)",
                   vcov = TRUE, simple = TRUE, maxit = 1)
theta.pred <- matrix(pred.as$pvals$predicted.value, ncol = 8, byrow = TRUE,
                     dimnames = list(unique(as.character(pred.as$pvals$Gen)), NULL))
max(abs(theta.pred - theta[rownames(theta.pred), ]))

auc.se <- rrarea(theta.pred, Ps.obj, vcov = as.matrix(pred.as$vcov))
auc.se$Area <- 1207 * auc.se$Area
auc.se$se <- 1207 * auc.se$se
head(auc.se[order(-auc.se$Area), ])

auc.early <- 1207 * rrarea(theta, Ps.obj, lower = 0, upper = 600 / 1207)
head(sort(auc.early, decreasing = TRUE))

A <- as.matrix(rrbasis(Ps.obj, myds)[, -1])
Am <- as.matrix(rrbasis(Psm.obj, mydsm)[, -1])
theta.fm <- gencoef(fm, "Gen", c("", "ds", "mbf(zs)"))
max(abs(predcoef(fm, "Gen", "ds", myds, A, drop = "Gen:dfac",
                 pworkspace = "10Gb") - theta.fm))

theta.fmm <- gencoef(fmm, "Gen", c("", "dsm", "mbf(zs)"))
theta.fmt <- predcoef(fmt, "Gen", "ds", myds, A, drop = "Gen:dfac",
                      pworkspace = "10Gb")
theta.fmtm <- predcoef(fmtm, "Gen", "dsm", mydsm, Am, drop = "Gen:dfac",
                       pworkspace = "10Gb")

auc.fm <- 1207 * rrarea(theta.fm, Ps.obj)
auc.fmm <- 1207 * rrarea(theta.fmm, Psm.obj)
auc.fmt <- 1207 * rrarea(theta.fmt, Ps.obj)
auc.fmtm <- 1207 * rrarea(theta.fmtm, Psm.obj)

theta.cs <- predcoef(fmncss, "Gen", "ds", myds, as.matrix(Cspl[, -1]),
                     drop = "Gen:dfac", pworkspace = "10Gb")
ghat <- theta.cs %*% t(as.matrix(Cspl[, -1]))
auc.ncss <- 1207 * apply(ghat, 1, function(g) area.ncss(QGobj(myds, g)))

gens <- rownames(theta)
AUC <- data.frame(fm = auc.fm[gens], fmm = auc.fmm[gens], fmt = auc.fmt[gens],
                  fmtm = auc.fmtm[gens], fmtb = auc.tb[gens],
                  fmncss = auc.ncss[gens], row.names = gens)
pairs(AUC, pch = 20, cex = 0.6)

round(cor(AUC), 3)

AUC.rank <- apply(-AUC, 2, rank)
head(AUC.rank[order(AUC.rank[, "fmtb"]), ], 20)

tg <- seq(0, 1, length.out = 2001)
mbar <- mean(grainfill$ds)
curves <- list(fm = rrcurves(theta.fm, Ps.obj, tg),
               fmm = rrcurves(theta.fmm, Psm.obj, tg - mbar),
               fmt = rrcurves(theta.fmt, Ps.obj, tg),
               fmtm = rrcurves(theta.fmtm, Psm.obj, tg - mbar),
               fmtb = rrcurves(theta, Ps.obj, tg),
               fmncss = t(apply(ghat, 1, function(g)
                 stats::splinefun(myds, g, method = "natural")(tg))))
curves <- lapply(curves, function(C) C[gens, ])

## Simpson's rule weights on [0, 1]
w <- rep(c(2, 4), length.out = length(tg))
w[c(1, length(tg))] <- 1
w <- w * diff(tg[1:2]) / 3
integ <- function(M) as.vector(M %*% w)

mods <- names(curves)
S <- sapply(curves, function(C) mean(integ(C^2)))
D <- outer(mods, mods, Vectorize(function(a, b)
  mean(integ((curves[[a]] - curves[[b]])^2))))
dimnames(D) <- list(mods, mods)
round(sqrt(D / outer(S, S, function(a, b) (a + b) / 2)), 3)  # relative difference
round(1 - D / outer(S, S, "+"), 3)                           # concordance

td <- do.call(rbind, lapply(setdiff(mods, "fmtb"), function(m)
  data.frame(model = m, dc = 1207 * tg,
             cor = sapply(seq_along(tg), function(k)
               cor(curves[[m]][, k], curves$fmtb[, k])))))
td$model <- factor(td$model, levels = setdiff(mods, "fmtb"))
ggplot(td, aes(x = dc, y = cor, colour = model)) +
  geom_line(linewidth = 0.8) +
  labs(x = "degree days", y = "correlation with model 5")

tb <- splinebasis(Ps.obj, Bspline(myds, 0, 1, 5, 3, xname = "ds"))
tb
tot <- predcoef(fmtb, "Gen", "ds", myds, tb$fun(myds), drop = "Gen:dfac",
                total = intersect(c("mbf(zs)", "mbf(ds)"), names(fmtb$G.param)), vcov = TRUE,
                pworkspace = "10Gb")
## the same curves as trend + variety curve above (up to the single
## iteration used by predict)
max(abs(curvevalues(tot$coef, tb, tgrid)[gens, ] - full.curves[gens, ]))

mr <- curvefeatures(tot$coef, tb, tot$vcov, feature = "maxrate")
mr <- data.frame(rate = mr$value / 1207, rate.lwr = mr$value.lwr / 1207,
                 rate.upr = mr$value.upr / 1207, dc = 1207 * mr$x,
                 dc.lwr = 1207 * mr$x.lwr, dc.upr = 1207 * mr$x.upr,
                 row.names = rownames(mr))
head(round(mr[order(-mr$rate), ], 4))

ggplot(mr, aes(x = dc, y = rate)) +
  geom_errorbar(aes(xmin = dc.lwr, xmax = dc.upr), orientation = "y",
                width = 0, alpha = 0.3) +
  geom_errorbar(aes(ymin = rate.lwr, ymax = rate.upr), width = 0, alpha = 0.3) +
  geom_point(size = 1) +
  labs(x = "time of maximum rate (degree days)",
       y = "maximum rate of grain fill (per degree day)")

## asymmetry of the intervals for the time: upper part / lower part
summary((mr$dc.upr - mr$dc) / (mr$dc - mr$dc.lwr))

ex <- curveextrema(tot$coef, tb, deriv = 1)
exmax <- ex[ex$type == "max", ]
second <- exmax[ave(-exmax$value, exmax$curve, FUN = rank) == 2, ]
nrow(second)                    # varieties with a second peak in the rate
summary(1207 * second$x)        # where the second highest peaks are
mr.sim <- curvefeatures(tot$coef, tb, tot$vcov, feature = "maxrate",
                        method = "simulate", nsim = 1000, seed = 1)
summary(mr.sim$p.mode)
## simulation and test-inversion limits for the time (degree days)
lim.diff <- 1207 * cbind(lower = mr.sim$x.lwr - mr$dc.lwr / 1207,
                         upper = mr.sim$x.upr - mr$dc.upr / 1207)
summary(lim.diff)

mr.other <- lapply(list(fm = fm, fmt = fmt), function(m) {
  th <- predcoef(m, "Gen", "ds", myds, tb$fun(myds), drop = "Gen:dfac",
                 total = intersect(c("mbf(zs)", "mbf(ds)"), names(m$G.param)), pworkspace = "10Gb")
  curvefeatures(th, tb, feature = "maxrate")[gens, ]
})

## model 6: natural cubic spline variety curves plus the trend: intercept,
## slope, the NCSS mbf(ns) (values at the knots Cs u) and the mbf(ds) B-spline
tb6 <- splinebasis(QG(myds), Bspline(myds, 0, 1, 5, 3, xname = "ds"))
cf6 <- fmncss$coefficients
## The random effects stored for a model with a str() term can be
## mislabelled, so each trend term is found from predictions at the 11
## times (which determine its coefficients exactly): the term's values are
## the prediction with it minus the prediction of the fixed effects alone.
tm6 <- names(fmncss$G.param)
pred6 <- function(keep)
  asrpredict(fmncss, classify = "ds", levels = list(ds = myds), maxit = 1,
             ignore = setdiff(tm6, keep), pworkspace = "10Gb")$pvals$predicted.value
p0 <- pred6(character(0))
Bs.dd.m <- as.matrix(Bs.dd[, -1])
u.ns6 <- qr.solve(as.matrix(Cs[, -1]), pred6("mbf(ns)") - p0)
u.ds6 <- if ("mbf(ds)" %in% tm6) qr.solve(Bs.dd.m, pred6("mbf(ds)") - p0) else
  rep(0, ncol(Bs.dd.m))                      # mbf(ds) removed (on the boundary)
xf <- seq(0, 1, length.out = 401)
trend6 <- cf6$fixed["(Intercept)", 1] + cf6$fixed["ds", 1] * xf +
  as.vector(curvevalues(as.vector(as.matrix(Cs[, -1]) %*% u.ns6), QG(myds), xf)) +
  as.vector(as.matrix(Bspline(xf, 0, 1, 5, 3, xname = "ds")$Bs[, -1]) %*% u.ds6)
tot6 <- sweep(curvevalues(ghat, QG(myds), xf), 2, trend6, "+")
A6 <- tb6$fun(xf)
theta6 <- tot6 %*% t(solve(crossprod(A6), t(A6)))
max(abs(theta6 %*% t(A6) - tot6))    # the total curves are in the span
mr.other$fmncss <- curvefeatures(theta6, tb6, feature = "maxrate")[gens, ]

mr.cor <- rbind(
  time = sapply(mr.other, function(f) cor(1207 * f$x, mr[gens, "dc"])),
  rate = sapply(mr.other, function(f) cor(f$value / 1207, mr[gens, "rate"])))
round(mr.cor, 3)

mean.rate5 <- colMeans(curvevalues(tot$coef, tb, xf, 1)) / 1207
mean.rate6 <- colMeans(curvevalues(theta6, tb6, xf, 1)) / 1207
peak5 <- 1207 * xf[which.max(mean.rate5)]
peak6 <- 1207 * xf[which.max(mean.rate6)]
c(model5 = peak5, model6 = peak6)
summary(1207 * mr.other$fmncss$x)    # model 6 times of maximum rate

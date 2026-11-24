library(asreml)
library(splinetools)
library(ggplot2)
asreml.options(extra = 3, Cfixed = TRUE, ai.sing = TRUE)
data(mcycle, package = "MASS")



base.plot <- ggplot(mcycle, aes(x = times, y = accel)) +
  labs(x = "time (ms)", y = "acceleration (g)") +
  geom_point()

xx <- sort(unique(mcycle$times))

## B-spline with 20 knots, and the ordinary (single smoothing parameter) fit
Bs20.obj <- Bspline(xx, min(xx), max(xx), nknots = 20, deg = 3,
                    xname = "times")
Bs20.df <- Bs20.obj$Bs
fm1 <- asreml(accel ~ 1, random = ~ mbf(bs), data = mcycle,
              mbf = list(bs = list(key = c("times", "times"),
                                   cov = "Bs20.df")))
mcycle$fit1 <- fitted(fm1)

## P-spline (Eilers-Marx form) and the ordinary fit
Ps.obj <- Pspline(xx, min(xx), max(xx), nknots = 20, deg = 3, order = 2,
                  xname = "times")
Xs.df <- Ps.obj$Xs
Zs.df <- Ps.obj$Zs
fm3 <- asreml(accel ~ mbf(Xs) - 1, random = ~ mbf(Zs), data = mcycle,
              mbf = list(Xs = list(key = c("times", "times"), cov = "Xs.df"),
                         Zs = list(key = c("times", "times"), cov = "Zs.df")))
mcycle$fit3 <- fitted(fm3)

band.plot <- function(pred, data = mcycle) {
  pv <- pred$pvals
  ggplot(pv, aes(x = times, y = predicted.value)) +
    geom_point(mapping = aes(x = times, y = accel), data = data,
               colour = "grey60") +
    geom_line() +
    geom_line(mapping = aes(y = predicted.value - 2 * std.error), linetype = 2) +
    geom_line(mapping = aes(y = predicted.value + 2 * std.error), linetype = 2) +
    labs(x = "time (ms)", y = "acceleration (g)")
}

fm6 <- asreml(accel ~ 1, random = ~ diag(mbf(bs)), data = mcycle,
              mbf = list(bs = list(key = c("times", "times"),
                                   cov = "Bs20.df")), maxit = 30)
summary(fm6)$varcomp

vc6 <- summary(fm6)$varcomp
keep <- grepl("^mbf", rownames(vc6)) & vc6$bound == "P"
keep.cols <- sub(".*_", "", rownames(vc6)[keep])
keep.cols
Bs20a.df <- Bs20.df[, c("times", keep.cols)]

fm6a <- asreml(accel ~ 1, random = ~ diag(mbf(bs)), data = mcycle,
               mbf = list(bs = list(key = c("times", "times"),
                                    cov = "Bs20a.df")), maxit = 30)
summary(fm6a)$varcomp

mcycle$fit6 <- fitted(fm6a)
base.plot +
  geom_line(mapping = aes(x = times, y = fit1), data = mcycle,
            color = "blue") +
  geom_line(mapping = aes(x = times, y = fit6), data = mcycle,
            color = "red")

fm6a.pred <- predict(fm6a, classify = "times",
                     levels = list(times = xx), maxit = 1)
band.plot(fm6a.pred)

# adapBs <- function(order, kappa, C = Bs) {
#   n <- dim(C)[1]
#   p <- dim(C)[2]
#   Ginv <- matrix(0, n, n)
#   dGinv <- vector(length = p, "list")
#   for (ll in 1:p) {
#     Ginv <- Ginv + diag(C[, ll]) * kappa[ll]
#     dGinv[[ll]] <- diag(C[, ll])
#   }
#   G <- solve(Ginv)
#   dG <- lapply(dGinv, function(el, G) -G %*% el %*% G, G = G)
#   c(list(G), dG)
# }

dummy.x <- 1:(dim(Bs20.df)[2] - 1)
Bssp.obj <- Bspline(dummy.x, min(dummy.x), max(dummy.x), nknots = 3,
                    deg = 3, xname = "nbasis")
Bl7 <- as.matrix(Bssp.obj$Bs[, -1]) * 100
adap7 <- ownfun(adapBs, C = Bl7)   # adapBs with C = Bl7 stored inside
nl7 <- ncol(Bl7)

fm7 <- asreml(accel ~ 1,
              random = ~ own(mbf(bsp), "adap7", rep(0.1, nl7),
                             rep("V", nl7), rep("P", nl7)),
              data = mcycle,
              mbf = list(bsp = list(key = c("times", "times"),
                                    cov = "Bs20.df")), maxit = 50)
summary(fm7)$varcomp

vc7 <- summary(fm7)$varcomp
keep7 <- vc7$bound[grepl("^mbf", rownames(vc7))] == "P"
Bl7a <- Bl7[, keep7, drop = FALSE]
adap7a <- ownfun(adapBs, C = Bl7a)
nl7a <- ncol(Bl7a)

fm7a <- asreml(accel ~ 1,
               random = ~ own(mbf(bsp), "adap7a", rep(0.1, nl7a),
                              rep("V", nl7a), rep("P", nl7a)),
               data = mcycle,
               mbf = list(bsp = list(key = c("times", "times"),
                                     cov = "Bs20.df")), maxit = 100)
summary(fm7a)$varcomp
c(fm7 = fm7$loglik, fm7a = fm7a$loglik)

mcycle$fit7 <- fitted(fm7a)
base.plot +
  geom_line(mapping = aes(x = times, y = fit6), data = mcycle,
            color = "blue") +
  geom_line(mapping = aes(x = times, y = fit7), data = mcycle,
            color = "red")

try({
fm7.pred <- predict(fm7a, classify = "times",
                    levels = list(times = xx), maxit = 1)
})

fm7.coef <- predict(fm7a, classify = "mbf(bsp)", vcov = TRUE, maxit = 1,
                    simple = TRUE)

## Put the coefficients in the same order as the columns of the basis
Bs20.mat <- as.matrix(Bs20.df[, -1])
ord <- match(colnames(Bs20.mat), fm7.coef$pvals[, 1])
fm7.fit <- Bs20.mat %*% fm7.coef$pvals$predicted.value[ord]
fm7.vcov <- as.matrix(fm7.coef$vcov)[ord, ord]
fm7.pse <- sqrt(diag(Bs20.mat %*% fm7.vcov %*% t(Bs20.mat)))

fm7.pred <- list(pvals = data.frame(times = xx,
                                    predicted.value = as.vector(fm7.fit),
                                    std.error = fm7.pse))
band.plot(fm7.pred)

k7 <- ownstart(adap7, fm1, "mbf(bs)", relative = TRUE)
k7
fm7s <- asreml(accel ~ 1,
               random = ~ own(mbf(bsp), "adap7", k7,
                              rep("V", nl7), rep("P", nl7)),
               data = mcycle, R.param = fm1,
               mbf = list(bsp = list(key = c("times", "times"),
                                     cov = "Bs20.df")), maxit = 50)

fm7r <- asrreduce(asrrefit(fm7s), own = c(adap7 = "C"))
attr(fm7r, "removed")
fm7r$call$random
c(ordinary = fm1$loglik, fm7s = fm7s$loglik, fm7r = fm7r$loglik,
  fm7a = fm7a$loglik)

fm8 <- asreml(accel ~ mbf(Xs) - 1, random = ~ diag(mbf(Zs)), data = mcycle,
              mbf = list(Xs = list(key = c("times", "times"), cov = "Xs.df"),
                         Zs = list(key = c("times", "times"), cov = "Zs.df")),
              maxit = 50)
summary(fm8)$varcomp

vc8 <- summary(fm8)$varcomp
keep8 <- grepl("^mbf", rownames(vc8)) & vc8$bound == "P"
keep8.cols <- sub(".*_", "", rownames(vc8)[keep8])
keep8.cols
Zsa.df <- Zs.df[, c("times", keep8.cols)]

fm8a <- asreml(accel ~ mbf(Xs) - 1, random = ~ diag(mbf(Zs)), data = mcycle,
               mbf = list(Xs = list(key = c("times", "times"), cov = "Xs.df"),
                          Zs = list(key = c("times", "times"), cov = "Zsa.df")),
               maxit = 50)
summary(fm8a)$varcomp
c(fm8 = fm8$loglik, fm8a = fm8a$loglik)

mcycle$fit8 <- fitted(fm8a)
base.plot +
  geom_line(mapping = aes(x = times, y = fit3), data = mcycle,
            color = "blue") +
  geom_line(mapping = aes(x = times, y = fit8), data = mcycle,
            color = "darkgreen")

fm8.pred <- predict(fm8a, classify = "times",
                    levels = list(times = xx), maxit = 1)
band.plot(fm8.pred)

Zdummy.x <- 1:(dim(Zs.df)[2] - 1)
Pssp.obj <- Bspline(Zdummy.x, min(Zdummy.x), max(Zdummy.x), nknots = 3,
                    deg = 3, xname = "nbasis")
Bl9 <- as.matrix(Pssp.obj$Bs[, -1]) * 100
adap9 <- ownfun(adapBs, C = Bl9)   # fm7a still uses adap7a
nl9 <- ncol(Bl9)

fm9 <- asreml(accel ~ mbf(Xs) - 1,
              random = ~ own(mbf(Zs), "adap9", rep(0.1, nl9),
                             rep("V", nl9), rep("P", nl9)),
              data = mcycle,
              mbf = list(Xs = list(key = c("times", "times"), cov = "Xs.df"),
                         Zs = list(key = c("times", "times"), cov = "Zs.df")),
              maxit = 50)
summary(fm9)$varcomp

vc9 <- summary(fm9)$varcomp
keep9 <- vc9$bound[grepl("^mbf", rownames(vc9))] == "P"
Bl9a <- Bl9[, keep9, drop = FALSE]
adap9a <- ownfun(adapBs, C = Bl9a)
nl9a <- ncol(Bl9a)

fm9a <- asreml(accel ~ mbf(Xs) - 1,
               random = ~ own(mbf(Zs), "adap9a", rep(0.1, nl9a),
                              rep("V", nl9a), rep("P", nl9a)),
               data = mcycle,
               mbf = list(Xs = list(key = c("times", "times"), cov = "Xs.df"),
                          Zs = list(key = c("times", "times"), cov = "Zs.df")),
               maxit = 50)
summary(fm9a)$varcomp
c(fm9 = fm9$loglik, fm9a = fm9a$loglik)

mcycle$fit9 <- fitted(fm9a)
base.plot +
  geom_line(mapping = aes(x = times, y = fit8), data = mcycle,
            color = "blue") +
  geom_line(mapping = aes(x = times, y = fit9), data = mcycle,
            color = "darkgreen")

fm9.pred <- predict(fm9a, classify = "times",
                    levels = list(times = xx), maxit = 1)
band.plot(fm9.pred)

ncss.obj <- ncss(mcycle$times, xname = "times")
Dadap.df <- ncss.obj$Zs.adap
qg <- ncss.obj$QGobj
dim(Dadap.df)          # the first column holds the times
length(qg$hi)          # number of intervals, one lambda for each

qg10 <- modifyList(qg, list(Bs = matrix(1, length(qg$hi), 1)))
ancss10 <- ownfun(adapncss, QGobj = qg10)
fm10 <- asreml(accel ~ 1 + times,
               random = ~ own(mbf(D), "ancss10", 0.01, "V", "P"),
               data = mcycle,
               mbf = list(D = list(key = c("times", "times"),
                                   cov = "Dadap.df")), maxit = 50)

Zs.ncss.df <- ncss.obj$Zs
fm10a <- asreml(accel ~ 1 + times, random = ~ mbf(Z), data = mcycle,
                mbf = list(Z = list(key = c("times", "times"),
                                    cov = "Zs.ncss.df")))

c(adapncss = fm10$loglik, ncss = fm10a$loglik)
max(abs(fitted(fm10) - fitted(fm10a)))

mid <- (qg$knots[-1] + qg$knots[-length(qg$knots)]) / 2
lam.obj <- Bspline(mid, min(mid), max(mid), nknots = 3, deg = 3,
                   xname = "mid")
Bl11 <- as.matrix(lam.obj$Bs[, -1])
ancss11 <- ownfun(adapncss, QGobj = modifyList(qg, list(Bs = Bl11)))
nlam <- ncol(Bl11)

fm11 <- asreml(accel ~ 1 + times,
               random = ~ own(mbf(D), "ancss11", rep(0.01, nlam),
                              rep("V", nlam), rep("P", nlam)),
               data = mcycle,
               mbf = list(D = list(key = c("times", "times"),
                                   cov = "Dadap.df")), maxit = 50)
summary(fm11)$varcomp

vc11 <- summary(fm11)$varcomp
keep11 <- vc11$bound[grepl("^mbf", rownames(vc11))] == "P"
Bl11a <- Bl11[, keep11, drop = FALSE]
ancss11a <- ownfun(adapncss, QGobj = modifyList(qg, list(Bs = Bl11a)))
nlama <- ncol(Bl11a)

fm11a <- asreml(accel ~ 1 + times,
                random = ~ own(mbf(D), "ancss11a", rep(0.01, nlama),
                               rep("V", nlama), rep("P", nlama)),
                data = mcycle,
                mbf = list(D = list(key = c("times", "times"),
                                    cov = "Dadap.df")), maxit = 50)
summary(fm11a)$varcomp
c(NCSS = fm10a$loglik, adaptive = fm11$loglik, refitted = fm11a$loglik)

mcycle$fit10 <- fitted(fm10a)
mcycle$fit11 <- fitted(fm11a)
base.plot +
  geom_line(mapping = aes(x = times, y = fit10), data = mcycle,
            color = "blue") +
  geom_line(mapping = aes(x = times, y = fit11), data = mcycle,
            color = "red")

fm11.pred <- predict(fm11a, classify = "times",
                     levels = list(times = xx), maxit = 1)
band.plot(fm11.pred)

xi.hat <- summary(fm11a)$varcomp$component[1:nlama]
lambda.df <- data.frame(times = mid,
                        lambda = as.vector(Bl11a %*% xi.hat))
ggplot(lambda.df, aes(x = times, y = lambda)) +
  geom_line() + scale_y_log10() +
  labs(x = "time (ms)", y = "smoothing parameter")

# ancss12 <- ownfun(adapncss, QGobj = qg)   # qg has no Bs component
# nint <- length(qg$hi)
# fm12 <- asreml(accel ~ 1 + times,
#                random = ~ own(mbf(D), "ancss12", rep(0.01, nint),
#                               rep("V", nint), rep("P", nint)),
#                data = mcycle,
#                mbf = list(D = list(key = c("times", "times"),
#                                    cov = "Dadap.df")), maxit = 50)

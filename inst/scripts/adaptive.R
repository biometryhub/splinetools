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

mcycle$fit7 <- fitted(fm7)
base.plot +
  geom_line(mapping = aes(x = times, y = fit6), data = mcycle,
            color = "blue") +
  geom_line(mapping = aes(x = times, y = fit7), data = mcycle,
            color = "red")

try({
fm7.pred <- predict(fm7, classify = "times",
                    levels = list(times = xx), maxit = 1)
})

fm7.coef <- predict(fm7, classify = "mbf(bsp)", vcov = TRUE, maxit = 1,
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

fm8 <- asreml(accel ~ mbf(Xs) - 1, random = ~ diag(mbf(Zs)), data = mcycle,
              mbf = list(Xs = list(key = c("times", "times"), cov = "Xs.df"),
                         Zs = list(key = c("times", "times"), cov = "Zs.df")),
              maxit = 50)
summary(fm8)$varcomp

mcycle$fit8 <- fitted(fm8)
base.plot +
  geom_line(mapping = aes(x = times, y = fit3), data = mcycle,
            color = "blue") +
  geom_line(mapping = aes(x = times, y = fit8), data = mcycle,
            color = "darkgreen")

fm8.pred <- predict(fm8, classify = "times",
                    levels = list(times = xx), maxit = 1)
band.plot(fm8.pred)

Zdummy.x <- 1:(dim(Zs.df)[2] - 1)
Pssp.obj <- Bspline(Zdummy.x, min(Zdummy.x), max(Zdummy.x), nknots = 3,
                    deg = 3, xname = "nbasis")
Bl9 <- as.matrix(Pssp.obj$Bs[, -1]) * 100
adap9 <- ownfun(adapBs, C = Bl9)   # fm7 still uses adap7
nl9 <- ncol(Bl9)

fm9 <- asreml(accel ~ mbf(Xs) - 1,
              random = ~ own(mbf(Zs), "adap9", rep(0.1, nl9),
                             rep("V", nl9), rep("P", nl9)),
              data = mcycle,
              mbf = list(Xs = list(key = c("times", "times"), cov = "Xs.df"),
                         Zs = list(key = c("times", "times"), cov = "Zs.df")),
              maxit = 50)
summary(fm9)$varcomp

mcycle$fit9 <- fitted(fm9)
base.plot +
  geom_line(mapping = aes(x = times, y = fit8), data = mcycle,
            color = "blue") +
  geom_line(mapping = aes(x = times, y = fit9), data = mcycle,
            color = "darkgreen")

fm9.pred <- predict(fm9, classify = "times",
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
c(NCSS = fm10a$loglik, adaptive = fm11$loglik)

mcycle$fit10 <- fitted(fm10a)
mcycle$fit11 <- fitted(fm11)
base.plot +
  geom_line(mapping = aes(x = times, y = fit10), data = mcycle,
            color = "blue") +
  geom_line(mapping = aes(x = times, y = fit11), data = mcycle,
            color = "red")

fm11.pred <- predict(fm11, classify = "times",
                     levels = list(times = xx), maxit = 1)
band.plot(fm11.pred)

xi.hat <- summary(fm11)$varcomp$component[1:nlam]
lambda.df <- data.frame(times = mid,
                        lambda = as.vector(Bl11 %*% xi.hat))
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

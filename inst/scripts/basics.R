library(asreml)
library(splinetools)
library(ggplot2)
asreml.options(extra = 3, Cfixed = TRUE, ai.sing = TRUE)
data(mcycle, package = "MASS")



base.plot <- ggplot(mcycle, aes(x = times, y = accel)) +
  labs(x = "time (ms)", y = "acceleration (g)") +
  geom_point()
base.plot

xx <- sort(unique(mcycle$times))
tp <- tpower(xx, 20, 3)
tp.df <- data.frame(times = xx, accel = tp)
ggplot(tp.df, aes(x = times, y = accel)) +
  labs(x = "time (ms)", y = "Truncated power function") + geom_line()

xx <- seq(15, 22, by = 0.1)
bsi <- bbasei(xx, 16:21, 1, deg = 3)
bsi.df <- data.frame(times = xx, accel = bsi)
ggplot(bsi.df, aes(x = times, y = accel)) +
  labs(x = "time (ms)", y = "B-spline") + geom_line()

xx <- sort(unique(mcycle$times))
Bs.obj <- Bspline(xx, min(xx), max(xx), nknots = 20, deg = 3,
                  xname = "times")
names(Bs.obj)
Bs.df <- Bs.obj$Bs
dim(Bs.df)   # the first column holds the times

fm0 <- asreml(accel ~ 1 + mbf(bs), data = mcycle,
              mbf = list(bs = list(key = c("times", "times"),
                                   cov = "Bs.df")))
mcycle$fit0 <- fitted(fm0)
fm1 <- asreml(accel ~ 1, random = ~ mbf(bs), data = mcycle,
              mbf = list(bs = list(key = c("times", "times"),
                                   cov = "Bs.df")))
mcycle$fit1 <- fitted(fm1)

base.plot +
  geom_line(mapping = aes(x = times, y = fit0), data = mcycle, color = "darkorange") +
  geom_line(mapping = aes(x = times, y = fit1), data = mcycle, color = "blue")

Bs10.obj <- Bspline(xx, min(xx), max(xx), nknots = 10, deg = 3,
                    xname = "times")
Bs10.df <- Bs10.obj$Bs

fm2 <- asreml(accel ~ 1, random = ~ mbf(bs), data = mcycle,
              mbf = list(bs = list(key = c("times", "times"),
                                   cov = "Bs10.df")))
mcycle$fit2 <- fitted(fm2)

base.plot +
  geom_line(mapping = aes(x = times, y = fit1), data = mcycle, color = "blue") +
  geom_line(mapping = aes(x = times, y = fit2), data = mcycle, color = "darkgreen")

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

fine <- seq(min(xx), max(xx), length.out = 501)
p1 <- asrpredict(fm1, classify = "times", levels = list(times = xx),
                 vcov = TRUE, maxit = 1)
c1 <- pvalscoef(p1, Bs.obj, "times")
fm1.pred <- list(pvals = curvepredict(c1, Bs.obj, fine, xname = "times"))
band.plot(fm1.pred)

Ps.obj <- Pspline(xx, min(xx), max(xx), nknots = 20, deg = 3, order = 2,
                  xname = "times")
names(Ps.obj)

Xs.df <- Ps.obj$Xs
head(Xs.df)

Zs.df <- Ps.obj$Zs
head(Zs.df[, 1:6], n = 3)

fm3 <- asreml(accel ~ mbf(Xs) - 1, random = ~ mbf(Zs), data = mcycle,
              mbf = list(Xs = list(key = c("times", "times"), cov = "Xs.df"),
                         Zs = list(key = c("times", "times"), cov = "Zs.df")))
mcycle$fit3 <- fitted(fm3)
summary(fm3)$varcomp

base.plot +
  geom_line(mapping = aes(x = times, y = fit1), data = mcycle,
            color = "blue") +
  geom_line(mapping = aes(x = times, y = fit3), data = mcycle,
            color = "darkgreen")

p3 <- asrpredict(fm3, classify = "times", levels = list(times = xx),
                 vcov = TRUE, maxit = 1)
c3 <- pvalscoef(p3, Ps.obj, "times")
fm3.pred <- list(pvals = curvepredict(c3, Ps.obj, fine, xname = "times"))
band.plot(fm3.pred)

# boerPspl <- function(order, kappa, Jg = Penalty) {
#     Gi <- kappa * Jg
#     G <- MASS::ginv(Gi)
#     dGi <- Jg
#     dG <- -G %*% dGi %*% G
#     list(G, dG)
# }

PsMB.obj <- Pspline(xx, min(xx), max(xx), nknots = 20, deg = 3, order = 2,
                    xname = "times", method = "Boer")
Xs.df <- PsMB.obj$Xs
Bs.df <- PsMB.obj$Bs
boer4 <- ownfun(boerPspl, Jg = PsMB.obj$Penalty)

fm4 <- asreml(accel ~ mbf(Xs) - 1,
              random = ~ own(mbf(Bs), "boer4", 0.1, "V", "P"),
              mbf = list(Xs = list(key = c("times", "times"), cov = "Xs.df"),
                         Bs = list(key = c("times", "times"), cov = "Bs.df")),
              data = mcycle)
summary(fm4)$varcomp

c(EilersMarx = fm3$loglik, Boer = fm4$loglik)
max(abs(fitted(fm3) - fitted(fm4)))

fm5 <- asreml(accel ~ 1 + times, random = ~ spl(times), data = mcycle)
splcheck(fm5)

asreml.options(knots = 100)
fm5 <- asreml(accel ~ 1 + times, random = ~ spl(times), data = mcycle)
asreml.options(knots = 50)
mcycle$fit5 <- fitted(fm5)
base.plot +
  geom_line(mapping = aes(x = times, y = fit1), data = mcycle, color = "blue") +
  geom_line(mapping = aes(x = times, y = fit3), data = mcycle, color = "darkgreen") +
  geom_line(mapping = aes(x = times, y = fit5), data = mcycle, color = "red")

p.knots <- asrpredict(fm5, classify = "times", levels = list(times = xx),
                      vcov = TRUE, maxit = 1)
ghat <- p.knots$pvals$predicted.value       # the curve at the knots
V.knots <- as.matrix(p.knots$vcov)
fine <- seq(min(xx), max(xx), length.out = 501)
fm5.pred <- list(pvals = curvepredict(ghat, QG(xx), fine, vcov = V.knots,
                                      xname = "times"))
band.plot(fm5.pred)

Zn.df <- ncss(mcycle$times, xname = "times")$Zs
fm6 <- asreml(accel ~ 1 + times, random = ~ mbf(Zn), data = mcycle,
              mbf = list(Zn = list(key = c("times", "times"), cov = "Zn.df")))
c(spl = fm5$loglik, ncss = fm6$loglik)
max(abs(fitted(fm5) - fitted(fm6)))

sb.ncss <- splinebasis(QG(xx))
p.fine <- asrpredict(fm5, classify = "times", levels = list(times = fine),
                     maxit = 1)$pvals$predicted.value
max(abs(p.fine - approx(xx, ghat, fine)$y))                # linear
max(abs(p.fine - as.vector(curvevalues(ghat, sb.ncss, fine))))  # not the NCSS

cf.min <- curvefeatures(ghat, sb.ncss, V.knots, feature = "min")
cf.max <- curvefeatures(ghat, sb.ncss, V.knots, feature = "max")
rbind(min = cf.min, max = cf.max)
curveextrema(ghat, sb.ncss)

min.sim <- curvefeatures(ghat, sb.ncss, V.knots, feature = "min",
                         method = "simulate", nsim = 2000, seed = 1)
min.sim[, c("value", "x", "x.lwr", "x.upr", "p.mode")]

mrate <- curvefeatures(ghat, sb.ncss, V.knots, feature = "minrate")
mrate[, c("value", "x", "se.x", "x.lwr", "x.upr", "x.open")]

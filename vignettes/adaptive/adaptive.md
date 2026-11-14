<!--
  SOURCE FILE for the "splinetools adaptive splines" vignettes (HTML and PDF).
  Edit THIS file, then run vignettes/precompile.R (needs asreml) to
  regenerate adaptive.md and the figures.  Do not edit adaptive.md by hand.
-->



# Adaptive splines

The splines considered in the splinetools Basics vignette all involve
a single smoothing parameter.  @RAetal23 present adaptive P-splines in
one and two dimensions, where the smoothing parameter is allowed to
vary.  This requires a generalisation of the underlying penalty
function.  Here we consider adaptive splines for both B-splines and
P-splines and two versions of these in each case.

Thus consider firstly B-splines.  The penalty is generalised to
\begin{equation}
  J(g) = \boldsymbol{\theta}^T\mathbf{\Lambda}\boldsymbol{\theta} (\#eq:aBJg)
\end{equation}
where $\mathbf{\Lambda}$ is a diagonal matrix of smoothing
parameters.  Denote the diagonal elements of $\mathbf{\Lambda}$ by the
vector $\boldsymbol{\lambda}$.  This vector can consist of free
parameters, or following @RAetal23, a model can be proposed that
reduces the number of parameters, namely
\begin{equation}
  \boldsymbol{\lambda} = \mathbf{B}_\lambda
  \boldsymbol{\xi} (\#eq:lambda)
\end{equation}
In \@ref(eq:lambda), $\mathbf{B}_\lambda$ is an $(r+p-1) \times q$
matrix of $q$ B-spline basis functions evaluated at the integers from
$1$ to $r+p-1$ (or a scaled version to convert the "interval" to
$(0,1)$).  The $\boldsymbol{\xi}$ then play the role of smoothing
parameters.  Note that the components of $\boldsymbol{\lambda}$ in
\@ref(eq:aBJg) must be non-negative as they are smoothing parameters,
and similarly in \@ref(eq:lambda), the components of
$\boldsymbol{\xi}$ must be non-negative.

Adaptive P-splines were discussed by @RAetal23.  The penalty for
P-splines that corresponds to \@ref(eq:aBJg) is
\begin{equation}
J(g) = \boldsymbol{\theta}^T\mathbf{D}_d \mathbf{\Lambda} \mathbf{D}_d^T \boldsymbol{\theta}
(\#eq:aPJg)
\end{equation}
and as for the B-spline equivalent, the diagonal elements of
$\mathbf{\Lambda}$, namely the vector $\boldsymbol{\lambda}$, can be
free or modelled using \@ref(eq:lambda).

@Wangetal20 present a formulation of an adaptive NCSS, similar to
@Pintoreetal06; see also @Krivobokovaetal08 and @LiuGuo10.  The
penalty function is given by
\begin{equation}
  J(g) = \int_a^b \lambda(t) \left\lbrace g''(t) \right\rbrace^2
  dt (\#eq:aCJg)
\end{equation}
where $\lambda(t)$ is an unknown function.  The finite form of
\@ref(eq:aCJg) when it is assumed that
$$
  \int_{t_i}^{t_{i+1}} \lambda(t) \left\lbrace g''(t) \right\rbrace^2
  dt =  \lambda_i \int_{t_i}^{t_{i+1}}  \left\lbrace g''(t) \right\rbrace^2
  dt
$$
was derived in @Wangetal20 and is given by
\begin{equation}
   J(g) = \mathbf{g}^T
 \mathbf{Q}_s \mathbf{G}_s^{-1} \mathbf{G}_s^*  \mathbf{G}_s^{-1} \mathbf{Q}_s^T
  \mathbf{g}
(\#eq:aCJg2)
\end{equation}
where $\mathbf{Q}_s$ and $\mathbf{G}_s$ are as given for the cubic
smoothing spline in the Basics vignette, and $\mathbf{G}_s^*$ is a
matrix of size $(p-2)\times (p-2)$, with non-zero entries
\begin{equation}
G_{s;i,i+1}^* = G_{s;i+1,i}^* = \frac{\lambda_{i+1} h_{i+1}}{6}, \quad G_{s;i,i}^* =
\frac{\lambda_i h_i + \lambda_{i+1} h_{i+1}}{3} (\#eq:Gstar)
\end{equation}
so that it is very similar to $\mathbf{G}_s$, with $h_i$ replaced by
$\lambda_i h_i$ throughout.  Note that if $\boldsymbol{\lambda}$ is
the vector of $\lambda_i$, once again this can be a free vector of
parameters, or can be modelled using \@ref(eq:lambda).

# Adaptive splines in splinetools

Two types of adaptive B- and P-splines can be fitted in `asreml`.  The
first is to generalise the single smoothing parameter to a full set
using a `diag` structure in `asreml`.  This was originally proposed by
@EilersMarx10.  The second is to model the full set using a B-spline
as presented by @RAetal23.

## Setup

The motorcycle data of the Basics vignette are used again.  The
following code repeats the set-up from that vignette: the packages
and options, the B-spline (20 knots) and P-spline objects, and the
ordinary B-spline and P-spline fits that the adaptive fits are
compared with.


``` r
library(asreml)
library(splinetools)
library(ggplot2)
asreml.options(extra = 3, Cfixed = TRUE, ai.sing = TRUE)
data(mcycle, package = "MASS")
```




``` r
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
```

As in the Basics vignette, a small function plots a fitted curve with
bands of two standard errors either side, over the data.  It takes the
output of `predict` (or any list with a `pvals` data frame that has
columns `times`, `predicted.value` and `std.error`).


``` r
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
```

## Adaptive B-splines

The `diag` form is a simple extension and uses existing structures
found using `splinetools` functions.  Thus for B-splines the following
code implements this structure.  Note that this requires
`ai.sing = TRUE` in `asreml.options`, as set above.


``` r
fm6 <- asreml(accel ~ 1, random = ~ diag(mbf(bs)), data = mcycle,
              mbf = list(bs = list(key = c("times", "times"),
                                   cov = "Bs20.df")), maxit = 30)
## Warning in asreml(accel ~ 1, random = ~diag(mbf(bs)), data = mcycle, mbf =
## list(bs = list(key = c("times", : Warning : Singularities in the Average
## Information matrix.
## Warning in asreml(accel ~ 1, random = ~diag(mbf(bs)), data = mcycle, mbf =
## list(bs = list(key = c("times", : Warning : Singularities in the Average
## Information matrix.
## Warning in asreml(accel ~ 1, random = ~diag(mbf(bs)), data = mcycle, mbf =
## list(bs = list(key = c("times", : Warning : Singularities in the Average
## Information matrix.
## Warning in asreml(accel ~ 1, random = ~diag(mbf(bs)), data = mcycle, mbf =
## list(bs = list(key = c("times", : Warning : Singularities in the Average
## Information matrix.
## Warning in asreml(accel ~ 1, random = ~diag(mbf(bs)), data = mcycle, mbf =
## list(bs = list(key = c("times", : Warning : 1 singularities in the Average
## Information matrix.
## Warning in asreml(accel ~ 1, random = ~diag(mbf(bs)), data = mcycle, mbf =
## list(bs = list(key = c("times", : Warning : Log-likelihood decreased to
## -557.366; trying with reduced updates 1.23500
## Warning in asreml(accel ~ 1, random = ~diag(mbf(bs)), data = mcycle, mbf =
## list(bs = list(key = c("times", : Warning : Singularities in the Average
## Information matrix.
## Warning in asreml(accel ~ 1, random = ~diag(mbf(bs)), data = mcycle, mbf =
## list(bs = list(key = c("times", : Warning : Singularities in the Average
## Information matrix.
## Warning in asreml(accel ~ 1, random = ~diag(mbf(bs)), data = mcycle, mbf =
## list(bs = list(key = c("times", : Warning : 1 singularities in the Average
## Information matrix.
## Warning in asreml(accel ~ 1, random = ~diag(mbf(bs)), data = mcycle, mbf =
## list(bs = list(key = c("times", : Warning : Log-likelihood decreased to
## -550.546; trying with reduced updates 1.25297
## Warning in asreml(accel ~ 1, random = ~diag(mbf(bs)), data = mcycle, mbf =
## list(bs = list(key = c("times", : Warning : Singularities in the Average
## Information matrix.
## Warning in asreml(accel ~ 1, random = ~diag(mbf(bs)), data = mcycle, mbf =
## list(bs = list(key = c("times", : Warning : Singularities in the Average
## Information matrix.
## Warning in asreml(accel ~ 1, random = ~diag(mbf(bs)), data = mcycle, mbf =
## list(bs = list(key = c("times", : Warning : Singularities in the Average
## Information matrix.
## Warning in asreml(accel ~ 1, random = ~diag(mbf(bs)), data = mcycle, mbf =
## list(bs = list(key = c("times", : Warning : Singularities in the Average
## Information matrix.
## Warning in asreml(accel ~ 1, random = ~diag(mbf(bs)), data = mcycle, mbf =
## list(bs = list(key = c("times", : Warning : Singularities in the Average
## Information matrix.
## Warning in asreml(accel ~ 1, random = ~diag(mbf(bs)), data = mcycle, mbf =
## list(bs = list(key = c("times", : Warning : Singularities in the Average
## Information matrix.
## Warning in asreml(accel ~ 1, random = ~diag(mbf(bs)), data = mcycle, mbf =
## list(bs = list(key = c("times", : Warning : Singularities in the Average
## Information matrix.
## Warning in asreml(accel ~ 1, random = ~diag(mbf(bs)), data = mcycle, mbf =
## list(bs = list(key = c("times", : Warning : Singularities in the Average
## Information matrix.
## Warning in asreml(accel ~ 1, random = ~diag(mbf(bs)), data = mcycle, mbf =
## list(bs = list(key = c("times", : Warning : Singularities in the Average
## Information matrix.
## Warning in asreml(accel ~ 1, random = ~diag(mbf(bs)), data = mcycle, mbf =
## list(bs = list(key = c("times", : Warning : Singularities in the Average
## Information matrix.
summary(fm6)$varcomp
##                             component    std.error   z.ratio bound %ch
## mbf(bs)!mbf(bs)_times.1  4.870853e+01     6.171843 7.8920553     S 0.0
## mbf(bs)!mbf(bs)_times.2  1.600415e-01           NA        NA     B  NA
## mbf(bs)!mbf(bs)_times.3  1.600415e-01           NA        NA     B  NA
## mbf(bs)!mbf(bs)_times.4  1.600415e-01           NA        NA     B  NA
## mbf(bs)!mbf(bs)_times.5  1.600415e-01           NA        NA     B  NA
## mbf(bs)!mbf(bs)_times.6  1.300845e+02   437.883542 0.2970757     P 0.2
## mbf(bs)!mbf(bs)_times.7  5.945709e+03  8599.760088 0.6913808     P 0.0
## mbf(bs)!mbf(bs)_times.8  1.226231e+04 17673.370709 0.6938297     P 0.0
## mbf(bs)!mbf(bs)_times.9  2.124784e+04 30456.428066 0.6976473     P 0.0
## mbf(bs)!mbf(bs)_times.10 1.500465e+03  2337.957267 0.6417847     P 0.0
## mbf(bs)!mbf(bs)_times.11 2.379069e-03           NA        NA     B  NA
## mbf(bs)!mbf(bs)_times.12 4.599229e+03  6893.585340 0.6671752     P 0.1
## mbf(bs)!mbf(bs)_times.13 1.590203e+02   575.887295 0.2761309     P 0.8
## mbf(bs)!mbf(bs)_times.14 2.118104e+02   794.730229 0.2665186     P 0.8
## mbf(bs)!mbf(bs)_times.15 1.752507e-03           NA        NA     B  NA
## mbf(bs)!mbf(bs)_times.16 1.116809e-02           NA        NA     B  NA
## mbf(bs)!mbf(bs)_times.17 1.600415e-01           NA        NA     B  NA
## mbf(bs)!mbf(bs)_times.18 1.600415e-01           NA        NA     B  NA
## mbf(bs)!mbf(bs)_times.19 1.600415e-01           NA        NA     B  NA
## mbf(bs)!mbf(bs)_times.20 6.401658e-04           NA        NA     B  NA
## mbf(bs)!mbf(bs)_times.21 1.933642e-03           NA        NA     B  NA
## mbf(bs)!mbf(bs)_times.22 3.034290e-04           NA        NA     B  NA
## units!R                  4.870853e+02    61.718429 7.8920553     P 0.0
```

Some of the smoothing parameters are estimated as (effectively) zero
and are held at the boundary (`B`).  In the analysis a singularity is
also detected (`S`), and the estimate of that variance component is
not likely to be correct.  The basis functions for these components
are removed, keeping only those whose components were estimated
(`P`), and the model is refitted.  A component at the boundary is
effectively zero, so removing it leaves the fit essentially unchanged
and gives a model whose components are all estimated.  The same is
done for every adaptive model below.


``` r
vc6 <- summary(fm6)$varcomp
keep <- grepl("^mbf", rownames(vc6)) & vc6$bound == "P"
keep.cols <- sub(".*_", "", rownames(vc6)[keep])
keep.cols
## [1] "times.6"  "times.7"  "times.8"  "times.9"  "times.10" "times.12" "times.13"
## [8] "times.14"
Bs20a.df <- Bs20.df[, c("times", keep.cols)]

fm6a <- asreml(accel ~ 1, random = ~ diag(mbf(bs)), data = mcycle,
               mbf = list(bs = list(key = c("times", "times"),
                                    cov = "Bs20a.df")), maxit = 30)
summary(fm6a)$varcomp
##                           component   std.error   z.ratio bound %ch
## mbf(bs)!mbf(bs)_times.6    130.0145   437.34018 0.2972845     P   0
## mbf(bs)!mbf(bs)_times.7   5944.9761  8598.37145 0.6914072     P   0
## mbf(bs)!mbf(bs)_times.8  12262.8646 17677.03019 0.6937175     P   0
## mbf(bs)!mbf(bs)_times.9  21247.8889 30457.29910 0.6976288     P   0
## mbf(bs)!mbf(bs)_times.10  1500.2921  2338.42730 0.6415817     P   0
## mbf(bs)!mbf(bs)_times.12  4595.4780  6876.72309 0.6682657     P   0
## mbf(bs)!mbf(bs)_times.13   160.0236   579.47783 0.2761513     P   0
## mbf(bs)!mbf(bs)_times.14   210.6774   790.07068 0.2666564     P   0
## units!R                    487.0997    61.72096 7.8919653     P   0
```

The resulting fit is presented in Figure \@ref(fig:ab-diag-fit), where
it is contrasted with the ordinary B-spline fit.


``` r
mcycle$fit6 <- fitted(fm6a)
base.plot +
  geom_line(mapping = aes(x = times, y = fit1), data = mcycle,
            color = "blue") +
  geom_line(mapping = aes(x = times, y = fit6), data = mcycle,
            color = "red")
```

```{r ab-diag-fit, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "B-spline fits for the motorcycle data.  The blue line is for a random B-spline fit, while the red line is the fit using the unstructured adaptive B-spline with the same number of knots."}
knitr::include_graphics("adaptive/figures/ab-diag-fit-1.png")
```

Figure \@ref(fig:ab-diag-bands) gives the unstructured adaptive
B-spline fit plus prediction interval bands.


``` r
fm6a.pred <- predict(fm6a, classify = "times",
                     levels = list(times = xx), maxit = 1)
band.plot(fm6a.pred)
```

```{r ab-diag-bands, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "The solid line is the unstructured adaptive B-spline fit, while the dashed lines provide prediction interval bands on the fit."}
knitr::include_graphics("adaptive/figures/ab-diag-bands-1.png")
```

Rather than having unstructured smoothing parameters, a B-spline can
be fitted to the smoothing parameter vector, as in \@ref(eq:lambda).
The `adapBs` function in `splinetools` can be used with `own` to fit
such a model.  Its definition is


``` r
adapBs <- function(order, kappa, C = Bs) {
  n <- dim(C)[1]
  p <- dim(C)[2]
  Ginv <- matrix(0, n, n)
  dGinv <- vector(length = p, "list")
  for (ll in 1:p) {
    Ginv <- Ginv + diag(C[, ll]) * kappa[ll]
    dGinv[[ll]] <- diag(C[, ll])
  }
  G <- solve(Ginv)
  dG <- lapply(dGinv, function(el, G) -G %*% el %*% G, G = G)
  c(list(G), dG)
}
```

`asreml` calls an `own` function with only two arguments, `order` and
`kappa`, so the matrix $\mathbf{B}_\lambda$ of \@ref(eq:lambda) cannot
be passed to `adapBs` directly.  The function `ownfun` solves this: it
returns a version of `adapBs` with $\mathbf{B}_\lambda$ stored inside
it, and the name of that function is given to `own`.  The function
must be created at the top level of the session (the global
environment), where `asreml` looks for it, and it must still exist
when `predict` or `update` is used on the fit.  The other variance
functions in `splinetools` that need extra arguments (`adapncss`,
`varhet`, `boerPspl` and the `beta` functions) are used with `ownfun`
in the same way.

Alternatively, the default value of the `C` argument of `adapBs` is an
object called `Bs`, so assigning $\mathbf{B}_\lambda$ to `Bs` and
using `"adapBs"` in `own` gives the same fit.  `Bs` must then be
overwritten for each new model, which also changes the variance
function of every earlier fit that used it, so `ownfun` is preferred.

$\mathbf{B}_\lambda$ is formed from a dummy set of values, one for
each basis function of the B-spline being fitted.  Trial and error may
be required to find a number of knots that provides a stable fit.  The
fit below leads to Figure \@ref(fig:ab-struct-fit), where the
structured and unstructured adaptive B-spline fits are contrasted.


``` r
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
##                        component    std.error   z.ratio bound %ch
## mbf(bsp)!mbf(bsp).1 6.019511e+01    55.126373 1.0919476     P 0.9
## mbf(bsp)!mbf(bsp).2 4.555079e-05           NA        NA     B  NA
## mbf(bsp)!mbf(bsp).3 1.246991e-04           NA        NA     B  NA
## mbf(bsp)!mbf(bsp).4 2.719777e+00     3.619463 0.7514311     P 0.8
## mbf(bsp)!mbf(bsp).5 1.497156e+04 31518.978797 0.4750015     P 1.0
## units!R             4.966634e+02    63.712654 7.7953649     P 0.0
```

Two of the coefficients of the smoothing parameter basis are at the
boundary.  As for the unstructured model, the corresponding columns of
$\mathbf{B}_\lambda$ are removed and the model is refitted; the REML
log-likelihood is unchanged.


``` r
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
##                        component    std.error   z.ratio bound %ch
## mbf(bsp)!mbf(bsp).1    60.790376    54.861859 1.1080626     P 1.1
## mbf(bsp)!mbf(bsp).2     2.678449     3.610381 0.7418744     P 1.0
## mbf(bsp)!mbf(bsp).3 15143.008134 31238.142552 0.4847602     P 1.3
## units!R               496.450464    63.672644 7.7969193     P 0.0
c(fm7 = fm7$loglik, fm7a = fm7a$loglik)
##       fm7      fm7a 
## -492.3921 -492.3919
```


``` r
mcycle$fit7 <- fitted(fm7a)
base.plot +
  geom_line(mapping = aes(x = times, y = fit6), data = mcycle,
            color = "blue") +
  geom_line(mapping = aes(x = times, y = fit7), data = mcycle,
            color = "red")
```

```{r ab-struct-fit, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "B-spline fits for the motorcycle data.  The blue line is the fit for the unstructured adaptive B-spline, while the red line is the fit using a structured adaptive B-spline with the same number of knots."}
knitr::include_graphics("adaptive/figures/ab-struct-fit-1.png")
```

The `asreml` `predict` for this model fails when classifying by
`times`:


``` r
fm7.pred <- predict(fm7a, classify = "times",
                    levels = list(times = xx), maxit = 1)
## Error in `asreml()`:
## ! Error   : times is not in the model, unable to predict using it
```

However, predicting the coefficients is possible, and so the fitted
values and prediction standard errors can be calculated from them
directly: if $\hat{\boldsymbol{\theta}}$ are the predicted
coefficients with variance matrix $\mathbf{V}$, the fitted curve is
$\mathbf{B}_p\hat{\boldsymbol{\theta}}$ with variance matrix
$\mathbf{B}_p\mathbf{V}\mathbf{B}_p^T$.  The predicted coefficients
include the intercept, $\hat\mu + \hat\theta_j$, and their variance
matrix includes the variance of $\hat\mu$ and its covariances with the
random coefficients.  Because the B-splines sum to one at every time,
$\mathbf{B}_p(\hat\mu\mathbf{1} + \hat{\boldsymbol{\theta}}) =
\hat\mu + \mathbf{B}_p\hat{\boldsymbol{\theta}}$, so this gives the
fitted curve and its prediction error variance; for a basis that does
not sum to one the intercept would have to be handled separately.
Figure \@ref(fig:ab-struct-bands) shows the fit and prediction
interval bands.


``` r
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
```

```{r ab-struct-bands, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "The solid line is the structured adaptive B-spline fit, while the dashed lines provide prediction interval bands on the fit."}
knitr::include_graphics("adaptive/figures/ab-struct-bands-1.png")
```

## Adaptive P-splines

Adaptive P-splines follow in a similar manner to adaptive B-splines.
The `diag` structure and `adapBs` function can be used to fit
unstructured and structured models.

The `diag` form is simply to wrap around the `mbf(Zs)` structure that
was fitted for an ordinary P-spline.  Figure \@ref(fig:ap-diag-fit)
provides a comparison of the fitted ordinary P-spline and the adaptive
version.


``` r
fm8 <- asreml(accel ~ mbf(Xs) - 1, random = ~ diag(mbf(Zs)), data = mcycle,
              mbf = list(Xs = list(key = c("times", "times"), cov = "Xs.df"),
                         Zs = list(key = c("times", "times"), cov = "Zs.df")),
              maxit = 50)
summary(fm8)$varcomp
##                             component   std.error   z.ratio bound %ch
## mbf(Zs)!mbf(Zs)_times.1  8.071035e-04          NA        NA     B  NA
## mbf(Zs)!mbf(Zs)_times.2  8.071035e-04          NA        NA     B  NA
## mbf(Zs)!mbf(Zs)_times.3  8.071035e-04          NA        NA     B  NA
## mbf(Zs)!mbf(Zs)_times.4  6.431164e-02          NA        NA     B  NA
## mbf(Zs)!mbf(Zs)_times.5  3.887042e+03  5605.73861 0.6934041     P 0.0
## mbf(Zs)!mbf(Zs)_times.6  2.691397e-04          NA        NA     B  NA
## mbf(Zs)!mbf(Zs)_times.7  3.422131e+03  5420.68983 0.6313091     P 0.1
## mbf(Zs)!mbf(Zs)_times.8  7.519413e+03 11288.18385 0.6661313     P 0.1
## mbf(Zs)!mbf(Zs)_times.9  8.071035e-04          NA        NA     B  NA
## mbf(Zs)!mbf(Zs)_times.10 5.911792e+03  8794.23235 0.6722352     P 0.2
## mbf(Zs)!mbf(Zs)_times.11 1.748939e+02   522.86567 0.3344911     P 0.5
## mbf(Zs)!mbf(Zs)_times.12 1.048255e-02          NA        NA     B  NA
## mbf(Zs)!mbf(Zs)_times.13 8.071035e-04          NA        NA     B  NA
## mbf(Zs)!mbf(Zs)_times.14 8.071035e-04          NA        NA     B  NA
## mbf(Zs)!mbf(Zs)_times.15 8.071035e-04          NA        NA     B  NA
## mbf(Zs)!mbf(Zs)_times.16 8.071035e-04          NA        NA     B  NA
## mbf(Zs)!mbf(Zs)_times.17 1.488451e+02   284.26776 0.5236088     P 0.2
## mbf(Zs)!mbf(Zs)_times.18 8.071035e-04          NA        NA     B  NA
## mbf(Zs)!mbf(Zs)_times.19 3.385869e-04          NA        NA     B  NA
## mbf(Zs)!mbf(Zs)_times.20 8.071035e-04          NA        NA     B  NA
## units!R                  5.044397e+02    63.78703 7.9081853     P 0.0
```

As for the unstructured adaptive B-spline, the columns of `Zs.df` whose
components are at the boundary are removed and the model is refitted.


``` r
vc8 <- summary(fm8)$varcomp
keep8 <- grepl("^mbf", rownames(vc8)) & vc8$bound == "P"
keep8.cols <- sub(".*_", "", rownames(vc8)[keep8])
keep8.cols
## [1] "times.5"  "times.7"  "times.8"  "times.10" "times.11" "times.17"
Zsa.df <- Zs.df[, c("times", keep8.cols)]

fm8a <- asreml(accel ~ mbf(Xs) - 1, random = ~ diag(mbf(Zs)), data = mcycle,
               mbf = list(Xs = list(key = c("times", "times"), cov = "Xs.df"),
                          Zs = list(key = c("times", "times"), cov = "Zsa.df")),
               maxit = 50)
summary(fm8a)$varcomp
##                          component   std.error   z.ratio bound %ch
## mbf(Zs)!mbf(Zs)_times.5  3886.8088  5604.58733 0.6935049     P 0.0
## mbf(Zs)!mbf(Zs)_times.7  3421.1566  5416.67067 0.6315977     P 0.1
## mbf(Zs)!mbf(Zs)_times.8  7521.7501 11297.22036 0.6658054     P 0.1
## mbf(Zs)!mbf(Zs)_times.10 5914.4049  8803.89124 0.6717944     P 0.1
## mbf(Zs)!mbf(Zs)_times.11  174.6293   521.81519 0.3346573     P 0.3
## mbf(Zs)!mbf(Zs)_times.17  148.7692   283.95505 0.5239181     P 0.1
## units!R                   504.4466    63.78831 7.9081350     P 0.0
c(fm8 = fm8$loglik, fm8a = fm8a$loglik)
##       fm8      fm8a 
## -486.0374 -486.0373
```


``` r
mcycle$fit8 <- fitted(fm8a)
base.plot +
  geom_line(mapping = aes(x = times, y = fit3), data = mcycle,
            color = "blue") +
  geom_line(mapping = aes(x = times, y = fit8), data = mcycle,
            color = "darkgreen")
```

```{r ap-diag-fit, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "P-spline fits for the motorcycle data.  The blue line is the fit for the P-spline, while the green line is the fit using an unstructured adaptive P-spline with the same number of knots."}
knitr::include_graphics("adaptive/figures/ap-diag-fit-1.png")
```

Figure \@ref(fig:ap-diag-bands) shows the fit and prediction interval
bands.


``` r
fm8.pred <- predict(fm8a, classify = "times",
                    levels = list(times = xx), maxit = 1)
band.plot(fm8.pred)
```

```{r ap-diag-bands, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "The solid line is the unstructured adaptive P-spline fit, while the dashed lines provide prediction interval bands on the fit."}
knitr::include_graphics("adaptive/figures/ap-diag-bands-1.png")
```

Similarly, a structured adaptive P-spline can be fitted as follows.
The smoothing parameter basis is now formed for the columns of
`Zs.df`, and `ownfun` creates a second variance function, `adap9`,
that holds it.  Because `adap7a` is unchanged, `fm7a` can still be used
with `predict` or `update`.  Again the components at the boundary are
removed and the model refitted.  Figure \@ref(fig:ap-struct-fit)
compares the unstructured and structured adaptive P-spline fits.


``` r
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
##                      component   std.error   z.ratio bound %ch
## mbf(Zs)!mbf(Zs).1 4.566407e+01    48.93391 0.9331783     P   0
## mbf(Zs)!mbf(Zs).2 5.102317e-05          NA        NA     B  NA
## mbf(Zs)!mbf(Zs).3 1.662998e-04          NA        NA     B  NA
## mbf(Zs)!mbf(Zs).4 6.210581e+00     6.29255 0.9869736     P   0
## mbf(Zs)!mbf(Zs).5 1.041060e+04 17645.03684 0.5900017     P   0
## units!R           5.042169e+02    64.64901 7.7992986     P   0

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
##                      component    std.error   z.ratio bound %ch
## mbf(Zs)!mbf(Zs).1    45.667475    48.934068 0.9332450     P   0
## mbf(Zs)!mbf(Zs).2     6.211564     6.292885 0.9870773     P   0
## mbf(Zs)!mbf(Zs).3 10411.016499 17642.774115 0.5901009     P   0
## units!R             504.217038    64.649012 7.7993000     P   0
c(fm9 = fm9$loglik, fm9a = fm9a$loglik)
##       fm9      fm9a 
## -488.9934 -488.9934
```


``` r
mcycle$fit9 <- fitted(fm9a)
base.plot +
  geom_line(mapping = aes(x = times, y = fit8), data = mcycle,
            color = "blue") +
  geom_line(mapping = aes(x = times, y = fit9), data = mcycle,
            color = "darkgreen")
```

```{r ap-struct-fit, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "P-spline fits for the motorcycle data.  The blue line is the fit for the unstructured adaptive P-spline, while the green line is the fit using a structured adaptive P-spline with the same number of knots."}
knitr::include_graphics("adaptive/figures/ap-struct-fit-1.png")
```

Unlike the structured adaptive B-spline, `predict` classifying by
`times` works for this model.  Figure \@ref(fig:ap-struct-bands) shows
the fit and prediction interval bands.


``` r
fm9.pred <- predict(fm9a, classify = "times",
                    levels = list(times = xx), maxit = 1)
band.plot(fm9.pred)
```

```{r ap-struct-bands, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "The solid line is the structured adaptive P-spline fit, while the dashed lines provide prediction interval bands on the fit."}
knitr::include_graphics("adaptive/figures/ap-struct-bands-1.png")
```

## Adaptive NCSS

The adaptive NCSS can also be written as a mixed model.  Let
$\boldsymbol{\Delta}_s = \mathbf{Q}_s(\mathbf{Q}_s^T\mathbf{Q}_s)^{-1}$
and write
\begin{equation}
  \mathbf{g} = \mathbf{X}_s\boldsymbol{\tau}_s + \boldsymbol{\Delta}_s\mathbf{v}_s
(\#eq:amms)
\end{equation}
where $\mathbf{X}_s = [\mathbf{1}\; \mathbf{t}]$ as for the ordinary
NCSS.  Because $\mathbf{Q}_s^T\mathbf{X}_s = \mathbf{0}$ and
$\mathbf{Q}_s^T\boldsymbol{\Delta}_s = \mathbf{I}$,
$\mathbf{Q}_s^T\mathbf{g} = \mathbf{v}_s$, and the penalty
\@ref(eq:aCJg2) becomes
$\mathbf{v}_s^T\mathbf{G}_s^{-1}\mathbf{G}_s^*\mathbf{G}_s^{-1}\mathbf{v}_s$.
The penalty therefore corresponds to
\begin{equation}
  \mathbf{v}_s \sim N\left(\mathbf{0},\;
  \mathbf{G}_s(\mathbf{G}_s^*)^{-1}\mathbf{G}_s\right)
(\#eq:avar)
\end{equation}
and the $\lambda_i$ in $\mathbf{G}_s^*$ act as precisions.  If all the
$\lambda_i$ are equal to $\lambda$, then $\mathbf{G}_s^* = \lambda
\mathbf{G}_s$ and the variance in \@ref(eq:avar) is
$\mathbf{G}_s/\lambda$, which is the ordinary NCSS.

The `ncss` function provides the pieces.  Its `Zs.adap` component is
$\boldsymbol{\Delta}_s$ as a data frame for use with `mbf`, and its
`QGobj` component contains the knots, $\mathbf{Q}_s$ and
$\mathbf{G}_s$.  The `adapncss` function, used with `own`, provides
the variance matrix \@ref(eq:avar) and its derivatives.  Its extra
argument, `QGobj`, is the `QG` object, and it is bound with `ownfun`
as for `adapBs` (its default is an object called `myQG`, the
alternative to `ownfun`).  If the `QG` object has a component `Bs`, the
smoothing parameters are modelled by a B-spline as in
\@ref(eq:lambda), $\boldsymbol{\lambda} = \mathbf{B}_\lambda
\boldsymbol{\xi}$, where `Bs` has one row for each interval between
successive knots and one column for each element of
$\boldsymbol{\xi}$.


``` r
ncss.obj <- ncss(mcycle$times, xname = "times")
Dadap.df <- ncss.obj$Zs.adap
qg <- ncss.obj$QGobj
dim(Dadap.df)          # the first column holds the times
## [1] 94 93
length(qg$hi)          # number of intervals, one lambda for each
## [1] 93
```

As a check, setting `Bs` to a single column of ones gives every
interval the same $\lambda$.  This is the ordinary NCSS, and it gives
the same REML log-likelihood and fitted values as the ordinary NCSS
fitted with the `Zs` component of the same `ncss` object.


``` r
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
##  adapncss      ncss 
## -500.2929 -500.2929
max(abs(fitted(fm10) - fitted(fm10a)))
## [1] 1.128681e-06
```

For the adaptive fit, $\mathbf{B}_\lambda$ is formed by evaluating a
B-spline basis at the midpoints of the intervals between the knots.
As for the structured adaptive B- and P-splines, trial and error may
be needed to find a number of knots that gives a stable fit; for
these data 3 knots (5 smoothing parameters) works well.


``` r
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
##                    component    std.error   z.ratio bound %ch
## mbf(D)!mbf(D).1 1.332497e+05 1.783496e+05 0.7471264     P 0.3
## mbf(D)!mbf(D).2 1.271891e-03           NA        NA     B  NA
## mbf(D)!mbf(D).3 3.018125e+03 3.073056e+03 0.9821248     P 0.2
## mbf(D)!mbf(D).4 1.271891e-03           NA        NA     B  NA
## mbf(D)!mbf(D).5 2.789030e+07 4.657720e+07 0.5987973     P 0.1
## units!R         5.027590e+02 6.505783e+01 7.7278784     P 0.0
```

Two elements of $\boldsymbol{\xi}$ are at the boundary, so, as for the
other adaptive models, the corresponding columns of
$\mathbf{B}_\lambda$ are removed and the model is refitted.


``` r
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
##                    component    std.error   z.ratio bound %ch
## mbf(D)!mbf(D).1 1.331988e+05 1.783883e+05 0.7466787     P 0.4
## mbf(D)!mbf(D).2 3.018906e+03 3.072543e+03 0.9825432     P 0.3
## mbf(D)!mbf(D).3 2.788825e+07 4.658217e+07 0.5986894     P 0.1
## units!R         5.027593e+02 6.505794e+01 7.7278694     P 0.0
c(NCSS = fm10a$loglik, adaptive = fm11$loglik, refitted = fm11a$loglik)
##      NCSS  adaptive  refitted 
## -500.2929 -495.2745 -495.2745
```

Figure \@ref(fig:ancss-compare) compares the ordinary and adaptive
NCSS fits, and Figure \@ref(fig:ancss-bands) gives the adaptive fit
with prediction interval bands.


``` r
mcycle$fit10 <- fitted(fm10a)
mcycle$fit11 <- fitted(fm11a)
base.plot +
  geom_line(mapping = aes(x = times, y = fit10), data = mcycle,
            color = "blue") +
  geom_line(mapping = aes(x = times, y = fit11), data = mcycle,
            color = "red")
```

```{r ancss-compare, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "NCSS fits for the motorcycle data.  The blue line is the ordinary NCSS fit, while the red line is the adaptive NCSS fit."}
knitr::include_graphics("adaptive/figures/ancss-compare-1.png")
```


``` r
fm11.pred <- predict(fm11a, classify = "times",
                     levels = list(times = xx), maxit = 1)
band.plot(fm11.pred)
```

```{r ancss-bands, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "The solid line is the adaptive NCSS fit, while the dashed lines provide prediction interval bands on the fit."}
knitr::include_graphics("adaptive/figures/ancss-bands-1.png")
```

The estimated smoothing parameters,
$\hat{\boldsymbol{\lambda}} = \mathbf{B}_\lambda\hat{\boldsymbol{\xi}}$,
are shown in Figure \@ref(fig:ancss-lambda).  The smoothing is
lightest during the impact (about 20 to 30 ms), where the acceleration
changes rapidly.  It is larger before the impact, and increases
sharply after about 30 ms, so that the end of the series is smoothed
heavily; this removes the wiggles in the ordinary NCSS fit after
about 35 ms seen in Figure \@ref(fig:ancss-compare).


``` r
xi.hat <- summary(fm11a)$varcomp$component[1:nlama]
lambda.df <- data.frame(times = mid,
                        lambda = as.vector(Bl11a %*% xi.hat))
ggplot(lambda.df, aes(x = times, y = lambda)) +
  geom_line() + scale_y_log10() +
  labs(x = "time (ms)", y = "smoothing parameter")
```

```{r ancss-lambda, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "Estimated smoothing parameter for each interval between knots (log scale) for the adaptive NCSS."}
knitr::include_graphics("adaptive/figures/ancss-lambda-1.png")
```

A free smoothing parameter for every interval can be fitted by
leaving out the `Bs` component of the `QG` object.  For these data
that means 93 smoothing parameters for 133
observations, and most of the estimates are singular or at the
boundary, so modelling $\boldsymbol{\lambda}$ with a B-spline is
preferred.


``` r
ancss12 <- ownfun(adapncss, QGobj = qg)   # qg has no Bs component
nint <- length(qg$hi)
fm12 <- asreml(accel ~ 1 + times,
               random = ~ own(mbf(D), "ancss12", rep(0.01, nint),
                              rep("V", nint), rep("P", nint)),
               data = mcycle,
               mbf = list(D = list(key = c("times", "times"),
                                   cov = "Dadap.df")), maxit = 50)
```

A more comprehensive application of the methods using the package is
presented in @DeFaverietal25.

# References {-}

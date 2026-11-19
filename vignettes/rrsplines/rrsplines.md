<!--
  SOURCE FILE for the "splinetools random regression splines" vignettes
  (HTML and PDF).  Edit THIS file, then run vignettes/precompile.R (needs
  asreml) to regenerate rrsplines.md and the figures.  Do not edit
  rrsplines.md by hand.  The text follows Verbyla and Rebetzke,
  "Random regression splines for modelling longitudinal data: an
  invariant formulation".
-->



# Introduction

In plant and animal breeding, some traits are observed over time (or
another continuous variable), and it is then of interest to model
genetic effects over time.  This is often termed *random regression*
[@LairdWare82].  Rather than polynomials, splines can capture
curvature in a less rigid and more data driven way.  @vckw99 proposed
using the mixed model form of the natural cubic smoothing spline with
random intercepts and slopes and a random curvature term with a single
variance component: a *random regression spline*.

The form of random regression spline usually fitted has two faults.
Firstly, it is not invariant to a change of the basis functions that
specify the mixed model form of the spline [@wcgt98].  Secondly, even
when this invariance is incorporated, the model is not consistent with
the penalty of the original spline.  Verbyla and Rebetzke present a
formulation that is invariant to translation of time and to a change
of basis, and that is consistent with the spline penalty, for both
P-splines and natural cubic smoothing splines (NCSS).

This vignette shows how these models are fitted using ASReml-R and
`splinetools`, using the grain fill example of that paper, and how
quantities of interest are then calculated for every variety: the
fitted curves, their rates of change, and the area under each curve.

# The grain fill data

An experiment was conducted to examine the genetic basis of grain
filling in wheat as a function of degree days (the time variable).
The trial had 28 runs and 6 ranges, and 128 varieties, 40 with 2
replicates and 88 with only 1, in a partially replicated design.  A
random sample of plants was taken from each plot at each of 11 times,
and the grain fill (ear weight) determined.  A full description is
given in @DeFaverietal23.  The data are available in `splinetools` as
`grainfill`; degree days are in `dc` (0 to 1207), and scaled to
$[0, 1]$ in `ds`.


``` r
library(asreml)
library(splinetools)
library(ggplot2)
asreml.options(Cfixed = TRUE, extra = 3, ai.sing = TRUE)
data(grainfill, package = "splinetools")
grainfill$dsm <- grainfill$ds - mean(grainfill$ds)   # mean centred
```




``` r
ggplot(grainfill, aes(x = dc, y = gf, group = Plot)) +
  geom_line(alpha = 0.3) +
  labs(x = "degree days", y = "grain fill (ear weight)")
```

```{r data-plot, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "Grain fill against degree days for all plots."}
knitr::include_graphics("rrsplines/figures/data-plot-1.png")
```

The aim is to model the variety effects on grain fill as a function of
degree days (Figure \@ref(fig:data-plot)), to investigate differences
between varieties.

# The linear mixed model

The model is a linear mixed model
\begin{equation}
  \mathbf{y} = \mathbf{X}\boldsymbol{\tau} + \mathbf{Z}_g\mathbf{u}_g
  + \mathbf{Z}_o\mathbf{u}_o + \mathbf{e}
  (\#eq:lmm)
\end{equation}
where $\mathbf{u}_g$ are the genetic (variety) effects, which are the
primary focus, $\mathbf{u}_o$ are other random effects and
$\mathbf{e}$ is the residual.  The variety effect for variety $i$ at
time $t$, $u_{gi}(t)$, is modelled as a curve, and the models below
differ in how.

The other terms are the same in all the models.  The design has a
Block (replicate) effect; a separate Block variance is fitted at each
time (`at(dfac):Rep`), and similarly for Run and Range.  Smooth trends over
time in the plots, and a smooth surface over run, range and time, are
modelled by a three-dimensional random tensor product of cubic
B-splines, with 14, 3 and 5 knots for run, range and time [following
@RAetal18].  There is a Plot effect and a smooth Plot by time term.
The residual variance changes smoothly over time through a cubic
B-spline with 3 knots: the `varhet` function in `splinetools`, used
with `own`, makes the residual variance at time $t$ equal to
$\mathbf{b}(t)^T\boldsymbol{\alpha}$.  Because `own` passes only the
arguments `order` and `kappa`, the basis is bound to `varhet` with
`ownfun`, and the resulting function, `vh`, is the one named in `own`
(see the Adaptive splines vignette).


``` r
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
```

# Invariance

## Translation invariance

A linear random regression is
$u_{gi}(t) = \tau_{0i} + \tau_{1i}t$, where the intercepts and slopes
have a common $2\times 2$ variance matrix $\mathbf{G}_{rr}$.  A model
often fitted takes $\mathbf{G}_{rr}$ to be diagonal.  But if the
origin is changed to $t_0$,
$$
  u_{gi}(t) = \tau_{0i} + \tau_{1i}(t - t_0) =
  (\tau_{0i} - \tau_{1i}t_0) + \tau_{1i}t
$$
and the new intercept $\tau_{0i} - \tau_{1i}t_0$ is correlated with the
slope.  So a diagonal $\mathbf{G}_{rr}$ on one time scale is not
diagonal on another, and fitting the "same" model with a different
origin gives a different fit.  If $\mathbf{G}_{rr}$ is unstructured,
the fit does not depend on the origin: the model is *translation
invariant*.

## Invariance to a change of basis

In the mixed model form of a P-spline, the curve of variety $i$ at the
times is
$\boldsymbol{\alpha}_i = \mathbf{X}_s\boldsymbol{\tau}_{si} +
\mathbf{Z}_s\mathbf{u}_{si}$, where $\mathbf{X}_s$ spans the linear
functions, and the penalty is $\lambda\,\mathbf{u}_{si}^T\mathbf{u}_{si}$.
The matrix $\mathbf{Z}_s$ is not unique: any
$\mathbf{Z}_{s1} = \mathbf{Z}_s + \mathbf{X}_s\mathbf{B}_s$ gives the
same penalty, and
$\mathbf{X}_s\boldsymbol{\tau}_{si} + \mathbf{Z}_{s1}\mathbf{u}_{si}
= \mathbf{X}_s(\boldsymbol{\tau}_{si} + \mathbf{B}_s\mathbf{u}_{si}) +
\mathbf{Z}_s\mathbf{u}_{si}$.  As for translation, the fit does not
depend on the choice of basis only if $\boldsymbol{\tau}_{si}$ and
$\mathbf{u}_{si}$ are allowed to be correlated.

## The fully invariant model

With both $\boldsymbol{\tau}_{si}$ and $\mathbf{u}_{si}$ random, the
fully invariant random regression P-spline has variance matrix
\begin{equation}
  \mathbf{G}_g =
  \begin{bmatrix} \mathbf{G}_{rr} & \mathbf{G}_{rs}  \\
    \mathbf{G}_{sr} & \lambda^{-1} \mathbf{I} + \mathbf{G}_{sr}
    \mathbf{G}_{rr}^{-1} \mathbf{G}_{rs}\end{bmatrix},
  \qquad
  \mathbf{G}_g^{-1} =
  \begin{bmatrix} \mathbf{G}^{rr} & \mathbf{G}^{rs}  \\
    \mathbf{G}^{sr} & \lambda \mathbf{I} \end{bmatrix}
  (\#eq:vm)
\end{equation}
with $\mathbf{G}_{rr}$ and $\mathbf{G}_{rs}$ unstructured.  The lower
block of the inverse, $\lambda\mathbf{I}$, is the original P-spline
penalty.  Equivalently, $\boldsymbol{\tau}_{si} \sim
N(\mathbf{0}, \mathbf{G}_{rr})$ and, given $\boldsymbol{\tau}_{si}$,
$\mathbf{u}_{si}$ has mean $\mathbf{B}_{sr}\boldsymbol{\tau}_{si}$,
$\mathbf{B}_{sr} = \mathbf{G}_{sr}\mathbf{G}_{rr}^{-1}$, and variance
$\lambda^{-1}\mathbf{I}$.  For the NCSS, $\lambda\mathbf{I}$ is replaced
by $\lambda\mathbf{G}_s^{-1}$.

To keep $\mathbf{G}_g$ positive definite during estimation it is
parameterised as
\begin{equation}
  \mathbf{G}_g =
  \begin{bmatrix} \mathbf{I} & \mathbf{0} \\ \mathbf{B}_{sr} & \mathbf{I} \end{bmatrix}
  \begin{bmatrix} \mathbf{L}_{rr}\mathbf{D}_{rr}\mathbf{L}_{rr}^T & \mathbf{0} \\
    \mathbf{0} & \lambda^{-1}\mathbf{I} \end{bmatrix}
  \begin{bmatrix} \mathbf{I} & \mathbf{B}_{sr}^T \\ \mathbf{0} & \mathbf{I} \end{bmatrix}
  (\#eq:Chol)
\end{equation}
where $\mathbf{L}_{rr}$ is unit lower triangular and $\mathbf{D}_{rr}$
diagonal (a modified Cholesky decomposition of $\mathbf{G}_{rr}$).  The
regression coefficients in $\mathbf{B}_{sr}$ and $\mathbf{L}_{rr}$ are
unbounded, and $\mathbf{G}_g$ is positive definite if the diagonal of
$\mathbf{D}_{rr}$ and $\lambda^{-1}$ are positive.  The `rrspline`
function in `splinetools` provides this variance matrix and its
derivatives for `own`.  With 8 basis functions there are
$2 \times 6 = 12$ regression coefficients in $\mathbf{B}_{sr}$, then
$l_{21}$, $d_1$, $d_2$ and $\lambda^{-1}$: 16 parameters.

If the intercepts and slopes are perfectly correlated, $\tau_{0i} =
k\tau_{1i}$ and $\mathbf{G}_{rr} = g_{11}\mathbf{k}_b\mathbf{k}_b^T$ with
$\mathbf{k}_b = (k, 1)^T$ has rank 1.  One common component then drives
the intercept, slope and spline coefficients, and with
$\boldsymbol\sigma_{1s}$ the covariances of the slopes with
$\mathbf{u}_{si}$,
\[
  \mathbf{G}_g = \boldsymbol\ell\boldsymbol\ell^T + \lambda^{-1}
  \mathrm{diag}(0, 0, \mathbf{I}), \qquad \boldsymbol\ell = (k g_{11}^{1/2},
  g_{11}^{1/2}, \boldsymbol\sigma_{1s}^T/g_{11}^{1/2})^T.
\]
`rrspline` uses this reduced rank form with free loadings
$\boldsymbol\ell$, so that a zero intercept variance ($\ell_0 = 0$) or a
zero slope variance ($\ell_1 = 0$) are ordinary values.  It chooses the
form from the number of parameters: $2q$ for full rank, $q + 1$ for
reduced rank, where $q$ is the number of basis functions.  The reduced
rank matrix is singular, and `asreml` needs a positive definite one, so
a small ridge proportional to $\ell_0^2 + \ell_1^2$ is added to the
intercept and slope block (see `?r4spline`).  If one linear term has no
variety variance at all, `r1spline` fits the model exactly, without the
ridge, on the basis with that column removed.

Both forms are factor analytic: $\mathbf{G}_g =
\boldsymbol\Lambda\boldsymbol\Lambda^T + \lambda^{-1}\mathrm{diag}(0, 0,
\mathbf{I})$, with two factors (full rank) or one (reduced rank), specific
variances zero for the intercept and slope, and the P-spline penalty
$\lambda^{-1}$ as the common specific variance of the spline
coefficients.  So they can also be fitted with the factor analytic models
of `asreml`, with no `own` function and no ridge.  Model 5 below is fitted
with `rrspline` and model 6 in the factor analytic form, to show both.

A variance estimated on its boundary (`bound` = `"B"` in the `asreml`
summary) makes the correlation between intercepts and slopes meaningless,
although a value is still reported.  The starting values below check for
this before using the correlation.

# Fitting the models

Six models are fitted for the variety curves (Table
\@ref(tab:models)).  For models 2 and 4 degree days are mean centred;
otherwise they are on $[0, 1]$.



Table: (\#tab:models) Models for the variety curves, and whether each is invariant to translation and to a change of basis.

| Model|Name   |Time    |Translation |Basis |Spline   |
|-----:|:------|:-------|:-----------|:-----|:--------|
|     1|fm     |[0, 1]  |No          |No    |P-spline |
|     2|fmm    |centred |No          |No    |P-spline |
|     3|fmt    |[0, 1]  |Yes         |No    |P-spline |
|     4|fmtm   |centred |Yes         |No    |P-spline |
|     5|fmtb   |[0, 1]  |Yes         |Yes   |P-spline |
|     6|fmncss |[0, 1]  |Yes         |Yes   |NCSS     |



## Models 1 and 2: independent effects

The intercepts, slopes and P-spline effects are independent
(`Gen + Gen:ds + Gen:mbf(zs)`).  A `Gen:dfac` term allows for variety
by time effects not captured by the curves.  Model 2 is the same model
with centred time.


``` r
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
```

## Models 3 and 4: translation invariant

The intercepts and slopes are correlated, using a `str` term with a
`corh(2)` structure.  Good starting values help: they are formed with
`start.values = TRUE`, the variances of the intercepts and slopes are
set to the estimates from models 1 and 2 (or 0.1 if an estimate is on
its boundary), and parameters at the boundary are freed.  The small
function `tstart` does this for either time scale.


``` r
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
```


``` r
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
```


``` r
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
```

## Model 5: the fully invariant random regression P-spline

The basis $[1, t, \mathbf{Z}_s(t)]$ is formed by `rrbasis` and fitted
as `Gen:own(mbf(as), "rrspline", ...)`.  Starting values come from
model 3: if the variances of the intercepts and slopes are $v_1$ and
$v_2$ with correlation $r$, then $l_{21} = r\sqrt{v_1 v_2}/v_1$,
$d_1 = v_1$ and $d_2 = v_2 - l_{21}^2 v_1$, and $\lambda^{-1}$ starts at
the `Gen:mbf(zs)` variance.  The regression coefficients start near
zero.  If $v_1$ or $v_2$ is on its boundary, $r$ means nothing and
$l_{21}$ cannot be formed; the full rank model is then the wrong choice,
and the check stops with a pointer to the alternatives.


``` r
Asp <- rrbasis(Ps.obj)
head(Asp, 3)
##           ds ds.1       ds.2       ds.3        ds.4        ds.5        ds.6
## 1 0.00000000    1 0.00000000 -0.1666667  0.05952381  0.23809524  0.26190476
## 2 0.05799503    1 0.05799503 -0.2495106 -0.16079793  0.06549099  0.14453387
## 3 0.15658658    1 0.15658658 -0.2663843 -0.46632957 -0.22793624 -0.05499665
##         ds.7       ds.8
## 1 0.19047619 0.08333333
## 2 0.12488657 0.05916874
## 3 0.01338423 0.01808893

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
## [1] 3.2110 0.4357 1.3879 1.0218
```


``` r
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
```

## Model 6: the fully invariant random regression NCSS

For the NCSS, the knots are the 11 times, and $\mathbf{Z}_s$ comes from
`ncss`.  As in model 5, the overall trend is a smooth curve of the same
kind as the variety curves: a fixed intercept and slope plus the random
NCSS term `mbf(ns)` (the full rank `spl(ds)` would give the same fit,
since there are only 11 times).  The translation invariant NCSS (fitted first, on centred
time) estimates the correlation between intercepts and slopes at the
boundary, so the reduced rank form is used.  On the centred scale the
intercepts are $k_c\tau_{1i}$ with $k_c = \pm\sqrt{v_1/v_2}$ (the sign of
the correlation).  The basis for model 6 uses uncentred time, and since
$k_c\tau_{1i} + \tau_{1i}(t - \bar{t}) = (k_c - \bar{t})\tau_{1i} +
\tau_{1i}t$, $k$ is started at $k_c - \bar{t}$.  With $g_{11}$ started at
$v_2$ and $\boldsymbol\sigma_{1s}$ near zero, the loadings start at
$\boldsymbol\ell = v_2^{1/2}(k, 1, 0.001, \ldots)$, and $\lambda^{-1}$ at
the `Gen:mbf(cs)` variance.  The correlation is only used if neither
variance is on its boundary; if the intercept variance were, $k = 0$ (an
ordinary value of the loadings).

The reduced rank $\mathbf{G}_g = \boldsymbol\ell\boldsymbol\ell^T +
\lambda^{-1}\mathrm{diag}(0, 0, \mathbf{I})$ is a factor analytic model
with one factor, specific variances zero for the intercept and slope and
a common specific variance $\lambda^{-1}$ for the NCSS coefficients.  It
is fitted with standard `asreml` terms, with no `own` function and no
ridge: `rr(11, 1)` (factor analytic, specific variances fixed at zero) for
the 11 coefficients, through `str()` with a dummy `mbf` term of one zero
column that gives the space for the factor, and `Gen:mbf(ns)` for
$\lambda^{-1}\mathbf{I}$ on the NCSS coefficients (the same columns
$\mathbf{Z}_s$).  The terms are written `mbf(cs):Gen`, so that the basis
function is the outer index as `rr(11, 1):id(Gen)` requires; `str()` does
not reorder them.  (The same model can be fitted with
`Gen:own(mbf(cs), "rrspline", ...)` and 12 parameters, 11 loadings and
$\lambda^{-1}$, which needs a small ridge.)


``` r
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
##                         component bound
## Gen+Gen:dsm!corh(2)!cor 0.9991841     B
## Gen+Gen:dsm!corh(2)_1   3.1276481     P
## Gen+Gen:dsm!corh(2)_2   6.0369415     P
## Gen:mbf(cs)             0.0942612     P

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
## [1] 0.6632 2.4570 0.0943

## the basis [1, t, Zs(t)] for the NCSS
Cspl <- cbind.data.frame(ds = Cs$ds, 1, Cs$ds, as.matrix(Cs[, -1]))
names(Cspl) <- c("ds", paste("ds", 1:11, sep = "."))
```


``` r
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
```

# Variance components on the boundary

Many of the variance components of the nuisance terms are estimated on
the boundary (`bound = "B"` in `summary(fit)$varcomp`).  `asreml` fixes
a component once an update takes it to the boundary, at whatever small
value it then has, and does not free it again.  This has two
consequences.  A fit can stop on the wrong face of the boundary, so that
two fits of the same model (models 3 and 4, for example) end with
different components fixed and slightly different log-likelihoods.  And
the fixed values, although small, still enter the variance matrices, and
so the predictions and their standard errors.

`asrrefit` releases the components on the boundary and refits, until the
REML log-likelihood is stable; `asrreduce` then removes the components
that stay there, keeping only the levels with a positive variance in
terms such as `at(dfac):Rep`.  With `own = c(vh = "Bs")` it also drops
the basis functions of the residual variance function `vh` whose
coefficients are on the boundary, and binds the remaining ones to a new
function (`vh.r`, `vh.r2`, ...), so that the fits using `vh` are not
affected.  Components on the boundary contribute
nothing to the log-likelihood and are not counted as parameters by
`icREML`, so the reduced fit is the same model without the arbitrary
fixed values.  The reduced fits are used from here on.


``` r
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
##             full   reduced removed boundary
## fm     -1482.497 -1482.496      29        0
## fmm    -1545.783 -1545.783      29        0
## fmt    -1466.504 -1466.460      31        0
## fmtm   -1466.460 -1466.460      31        0
## fmtb   -1367.198 -1367.173      27        0
## fmncss -1455.230 -1455.230      26        0
red$fmtb$call$random
## ~mbf(zs) + Gen:own(mbf(as), "rrspline", init = init, type = c(rep("C", 
##     13), rep("V", 3)), con = c(rep("U", 13), rep("P", 3))) + 
##     at(dfac, c("189")):Rep + at(dfac, c("70", "189", "310", "428", 
##     "512", "610", "740", "895")):Run + at(dfac, c("0", "189", 
##     "512", "1207")):Range + Plot + Plot:mbf(ds) + mbf(ru) + mbf(ra) + 
##     mbf(ds):mbf(ru) + mbf(ru):mbf(ra)
red$fmtb$call$residual
## ~own(dfac, "vh.r5", c(1.03647508481773, 2.45208239432902), c("V", 
## "V"), c("P", "P")):Plot
fm <- red$fm; fmm <- red$fmm; fmt <- red$fmt; fmtm <- red$fmtm
fmtb <- red$fmtb; fmncss <- red$fmncss
```

# Comparing the fits

The REML log-likelihoods and information criteria, from `icREML` in
the `lmmtools` package, are given below.  All six models have a fixed
intercept and linear trend in time, so their REML log-likelihoods are
comparable.


``` r
library(stringr)   # used by icREML
ic <- lmmtools::icREML(list(fm = fm, fmm = fmm, fmt = fmt, fmtm = fmtm,
                            fmtb = fmtb, fmncss = fmncss))
ic
##    model res.loglik full.loglik p  q  b      AIC      BIC
## 1     fm  -1482.496   -1481.203 2 23  1 3012.406 3150.453
## 2    fmm  -1545.783   -1544.589 2 23  1 3139.177 3277.224
## 3    fmt  -1466.460   -1465.216 2 22  1 2978.433 3110.957
## 4   fmtm  -1466.460   -1465.216 2 22  1 2978.433 3110.957
## 5   fmtb  -1367.173   -1365.981 2 38  1 2811.962 3032.836
## 6 fmncss  -1455.230   -1456.881 2 35 12 2987.762 3192.071
```

Models 1 and 2 differ only in the origin of time, yet their REML
log-likelihoods differ markedly (-1482.5 and
-1545.8): without translation invariance the fit
depends on the origin.  Models 3 and 4 are translation invariant, and
are the same model, so their log-likelihoods are the same
(-1466.46 and -1466.46).  The fully invariant model 5 has by far the
largest log-likelihood (-1367.2) and the smallest AIC
and BIC, despite its extra parameters.

The variety variance parameters of models 1 to 4 are


``` r
vgen <- function(asr) {
  vc <- summary(asr)$varcomp
  vc[grep("^Gen(\\+|:ds|:dsm|:mbf|$)", rownames(vc)), c("component", "std.error")]
}
lapply(list(fm = fm, fmm = fmm, fmt = fmt, fmtm = fmtm), vgen)
## $fm
##             component std.error
## Gen         0.5804251 0.1235540
## Gen:ds      7.7165244 1.2083638
## Gen:mbf(zs) 1.0148130 0.1754022
## 
## $fmm
##             component std.error
## Gen          2.425477 0.3494831
## Gen:dsm      4.400163 0.8996708
## Gen:mbf(zs)  1.141629 0.2196775
## 
## $fmt
##                        component std.error
## Gen+Gen:ds!corh(2)!cor 0.8739643 0.1554158
## Gen+Gen:ds!corh(2)_1   0.4357615 0.1129719
## Gen+Gen:ds!corh(2)_2   5.8802922 1.0284399
## Gen:mbf(zs)            1.0216446 0.1783725
## 
## $fmtm
##                         component  std.error
## Gen+Gen:dsm!corh(2)!cor 0.9819983 0.02342463
## Gen+Gen:dsm!corh(2)_1   2.8846148 0.40094279
## Gen+Gen:dsm!corh(2)_2   5.8802922 1.02843995
## Gen:mbf(zs)             1.0216446 0.17837251
```

For the fully invariant model 5, the estimated variance matrix
$\mathbf{G}_g$ of $(\boldsymbol{\tau}_{si}^T, \mathbf{u}_{si}^T)^T$ is
dense; the correlations are given below the diagonal.  Its inverse has
the form \@ref(eq:vm): the lower $6 \times 6$ block is
$\hat\lambda\mathbf{I}$, the P-spline penalty.


``` r
kappa.tb <- summary(fmtb)$varcomp
kappa.tb <- kappa.tb$component[grep("mbf\\(as\\)", rownames(kappa.tb))]
Gg <- rrspline(8, kappa.tb)[[1]]
GgC <- Gg
GgC[lower.tri(GgC)] <- cov2cor(Gg)[lower.tri(Gg)]
round(GgC, 2)
##       [,1]  [,2]  [,3]  [,4]  [,5]  [,6]   [,7]   [,8]
## [1,]  2.04 -2.42  2.20  0.14  0.01 -5.74   8.64 -16.16
## [2,] -0.44 15.12 -3.58 -1.15  7.24  5.42 -22.04  44.02
## [3,]  0.98 -0.59  2.47  0.23 -0.57 -6.06  10.22 -19.34
## [4,]  0.28 -0.85  0.42  0.12 -0.58 -0.28   1.54  -3.10
## [5,]  0.00  0.90 -0.17 -0.80  4.32 -0.84  -6.95  14.64
## [6,] -0.99  0.35 -0.95 -0.20 -0.10 16.30 -22.92  42.56
## [7,]  0.87 -0.82  0.94  0.64 -0.48 -0.82  47.91 -92.26
## [8,] -0.85  0.85 -0.92 -0.67  0.53  0.79  -1.00 178.29
round(solve(Gg), 2)
##         [,1]    [,2]   [,3]  [,4]   [,5]  [,6]   [,7]   [,8]
## [1,] 1545.91 -417.20 -30.36  0.83 -21.86 91.13 -95.54 170.43
## [2,] -417.20  168.23   2.47  2.49 -18.33  3.49  29.87 -62.91
## [3,]  -30.36    2.47  30.98  0.00   0.00  0.00   0.00   0.00
## [4,]    0.83    2.49   0.00 30.98   0.00  0.00   0.00   0.00
## [5,]  -21.86  -18.33   0.00  0.00  30.98  0.00   0.00   0.00
## [6,]   91.13    3.49   0.00  0.00   0.00 30.98   0.00   0.00
## [7,]  -95.54   29.87   0.00  0.00   0.00  0.00  30.98   0.00
## [8,]  170.43  -62.91   0.00  0.00   0.00  0.00   0.00  30.98
```

# Curves, rates and variance

`gencoef` collects each variety's coefficients from the fitted model,
and `rrcurves` evaluates the curves, or their derivatives, at any
times; here a grid of 101 times.


``` r
theta <- gencoef(fmtb, "Gen", "mbf(as)")
dim(theta)
## [1] 128   8
tgrid <- seq(0, 1, by = 0.01)
gen.curves <- rrcurves(theta, Ps.obj, tgrid)

## long format for ggplot: one row per variety and time
long <- function(curves, x = 1207 * tgrid) {
  data.frame(Gen = rep(rownames(curves), times = length(x)),
             dc = rep(x, each = nrow(curves)),
             value = as.vector(curves))
}
```


``` r
ggplot(long(gen.curves), aes(x = dc, y = value, group = Gen)) +
  geom_line(alpha = 0.4) +
  labs(x = "degree days", y = "variety effect on grain fill")
```

```{r gen-curves, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "Estimated variety curves (deviations from the overall trend) from the fully invariant random regression P-spline."}
knitr::include_graphics("rrsplines/figures/gen-curves-1.png")
```

The overall trend consists of the fixed intercept and slope, the
`mbf(zs)` P-spline term (which uses the same basis as the variety
curves) and the `mbf(ds)` main effect of time from the B-spline
surface.  Adding it to the variety curves gives the estimated grain
fill of each variety (Figure \@ref(fig:full-curves)).


``` r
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
```


``` r
ggplot(long(full.curves), aes(x = dc, y = value, group = Gen)) +
  geom_line(alpha = 0.3) +
  geom_line(data = data.frame(dc = 1207 * tgrid, value = trend, Gen = "trend"),
            colour = "red", linewidth = 1) +
  labs(x = "degree days", y = "grain fill (ear weight)")
```

```{r full-curves, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "Estimated grain fill for each variety (trend plus variety curve).  The red line is the overall trend."}
knitr::include_graphics("rrsplines/figures/full-curves-1.png")
```

The rate of grain fill is the derivative of the curve.  `rrcurves`
with `deriv = 1` gives the derivative with respect to `ds`, and
`Bspline` with `deriv = 1` the derivatives of the `mbf(ds)` basis;
dividing by 1207 gives the rate per degree day.


``` r
gen.rates <- rrcurves(theta, Ps.obj, tgrid, deriv = 1)
dBs.grid <- as.matrix(Bspline(tgrid, 0, 1, 5, 3, deriv = 1, xname = "ds")$dBs[, -1])
trend.rate <- as.vector(rrcurves(theta.trend, Ps.obj, tgrid, deriv = 1)) +
  as.vector(dBs.grid %*% u.ds)
full.rates <- sweep(gen.rates, 2, trend.rate, "+") / 1207

ggplot(long(full.rates), aes(x = dc, y = value, group = Gen)) +
  geom_line(alpha = 0.3) +
  labs(x = "degree days", y = "rate of grain fill (per degree day)")
```

```{r rates, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "Estimated rate of grain fill (per degree day) for each variety."}
knitr::include_graphics("rrsplines/figures/rates-1.png")
```

The estimated residual variance over time (Figure
\@ref(fig:var-trend)) is the `varhet` basis multiplied by the
estimated parameters.


``` r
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
```

```{r var-trend, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "Estimated residual variance over degree days."}
knitr::include_graphics("rrsplines/figures/var-trend-1.png")
```

# Area under the curve

The area under each variety curve (AUC) summarises the variety's
grain fill.  Because each curve is a linear function of its
coefficients, so is its area, and `rrarea` calculates it exactly by
integrating the basis functions.  The area is on the `ds` scale;
multiplying by 1207 gives it in units of ear weight $\times$ degree
days.


``` r
auc.tb <- 1207 * rrarea(theta, Ps.obj)
head(sort(auc.tb, decreasing = TRUE))
##     SB169     SB163     SB171 INQALAB91     SB166     SB117 
##  6605.162  5966.338  4985.225  4565.462  4157.571  4117.777
```

If the variance matrix of the coefficients is supplied, `rrarea` also
gives standard errors.  It comes from `predict` with `vcov = TRUE`; the
predicted coefficients are the same as those from `gencoef`.


``` r
pred.as <- predict(fmtb, classify = "Gen:mbf(as)", only = "Gen:mbf(as)",
                   vcov = TRUE, simple = TRUE, maxit = 1)
theta.pred <- matrix(pred.as$pvals$predicted.value, ncol = 8, byrow = TRUE,
                     dimnames = list(unique(as.character(pred.as$pvals$Gen)), NULL))
max(abs(theta.pred - theta[rownames(theta.pred), ]))
## [1] 0.0004520138

auc.se <- rrarea(theta.pred, Ps.obj, vcov = as.matrix(pred.as$vcov))
auc.se$Area <- 1207 * auc.se$Area
auc.se$se <- 1207 * auc.se$se
head(auc.se[order(-auc.se$Area), ])
##               Area       se
## SB169     6605.170 686.8279
## SB163     5966.345 693.1938
## SB171     4985.233 517.8270
## INQALAB91 4565.462 517.7091
## SB166     4157.568 685.1123
## SB117     4117.779 688.6091
```

The area can also be found over part of the time range, for example
the first 600 degree days:


``` r
auc.early <- 1207 * rrarea(theta, Ps.obj, lower = 0, upper = 600 / 1207)
head(sort(auc.early, decreasing = TRUE))
##     SB169     SB163 INQALAB91     SB171     SB139     SB021 
##  2377.423  1971.136  1927.536  1909.735  1482.118  1371.502
```

For models 1 to 4 the curves use the same kind of basis, so their
areas are found in the same way; for the centred models, the P-spline
on centred time is used.  `gencoef` matches the coefficients to the
varieties by name, which matters: in the fitted model the
`Gen:mbf(zs)` coefficients are ordered by variety, not by basis
function, so arranging them by position gives the wrong curves.

For models 3 and 4 there is a further complication.  The random
effects of the `str()` term are not stored in an order that matches
their names, so `gencoef` cannot be used for them (it stops with a
message).  Instead `predcoef` predicts each variety's genetic curve at
the 11 times, removes the fixed effects part, and recovers the
coefficients on the basis exactly by least squares.  For model 1 it
gives the same coefficients as `gencoef`.


``` r
A <- as.matrix(rrbasis(Ps.obj, myds)[, -1])
Am <- as.matrix(rrbasis(Psm.obj, mydsm)[, -1])
theta.fm <- gencoef(fm, "Gen", c("", "ds", "mbf(zs)"))
max(abs(predcoef(fm, "Gen", "ds", myds, A, drop = "Gen:dfac",
                 pworkspace = "10Gb") - theta.fm))
## [1] 4.220072e-06

theta.fmm <- gencoef(fmm, "Gen", c("", "dsm", "mbf(zs)"))
theta.fmt <- predcoef(fmt, "Gen", "ds", myds, A, drop = "Gen:dfac",
                      pworkspace = "10Gb")
theta.fmtm <- predcoef(fmtm, "Gen", "dsm", mydsm, Am, drop = "Gen:dfac",
                       pworkspace = "10Gb")

auc.fm <- 1207 * rrarea(theta.fm, Ps.obj)
auc.fmm <- 1207 * rrarea(theta.fmm, Psm.obj)
auc.fmt <- 1207 * rrarea(theta.fmt, Ps.obj)
auc.fmtm <- 1207 * rrarea(theta.fmtm, Psm.obj)
```

For model 6 the variety curves are natural cubic splines with knots at
the 11 times.  The values of each curve at the knots are formed from
its coefficients, and `area.ncss` (with `QGobj`) gives the exact area
under the spline.  The coefficients on $[1, t, \mathbf{Z}_s]$ come from
`predcoef`, which finds both variety terms of the factor analytic form
(`mbf(cs):Gen + ...` and `Gen:mbf(ns)`).


``` r
theta.cs <- predcoef(fmncss, "Gen", "ds", myds, as.matrix(Cspl[, -1]),
                     drop = "Gen:dfac", pworkspace = "10Gb")
ghat <- theta.cs %*% t(as.matrix(Cspl[, -1]))
auc.ncss <- 1207 * apply(ghat, 1, function(g) area.ncss(QGobj(myds, g)))
```

The areas from the six models are compared in Figure
\@ref(fig:auc-pairs), with their correlations, and the ranks of the
top 20 varieties under model 5 are shown below.


``` r
gens <- rownames(theta)
AUC <- data.frame(fm = auc.fm[gens], fmm = auc.fmm[gens], fmt = auc.fmt[gens],
                  fmtm = auc.fmtm[gens], fmtb = auc.tb[gens],
                  fmncss = auc.ncss[gens], row.names = gens)
pairs(AUC, pch = 20, cex = 0.6)
```

```{r auc-pairs, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "Areas under the variety curves (ear weight x degree days) from the six models."}
knitr::include_graphics("rrsplines/figures/auc-pairs-1.png")
```


``` r
round(cor(AUC), 3)
##           fm   fmm   fmt  fmtm  fmtb fmncss
## fm     1.000 0.998 1.000 1.000 0.997  0.995
## fmm    0.998 1.000 0.996 0.996 0.994  0.991
## fmt    1.000 0.996 1.000 1.000 0.996  0.995
## fmtm   1.000 0.996 1.000 1.000 0.996  0.995
## fmtb   0.997 0.994 0.996 0.996 1.000  0.997
## fmncss 0.995 0.991 0.995 0.995 0.997  1.000
```


``` r
AUC.rank <- apply(-AUC, 2, rank)
head(AUC.rank[order(AUC.rank[, "fmtb"]), ], 20)
##           fm fmm fmt fmtm fmtb fmncss
## SB169      1   1   1    1    1      1
## SB163      2   2   2    2    2      2
## SB171      3   3   3    3    3      3
## INQALAB91  4   4   4    4    4      4
## SB166      6  10   5    5    5      5
## SB117      7   6   8    8    6      6
## DH_274     5   5   6    6    7      7
## 3161       8   8   7    7    8      8
## DH_283     9   9  10   10    9      9
## Babax     11   7  11   11   10     10
## SB127     13  12  13   13   11     13
## DH_111    10  11   9    9   12     11
## SB109     17  19  16   16   13     15
## DH_075    12  13  12   12   14     12
## SB021     15  15  17   17   15     16
## SB062     16  18  14   14   16     14
## SB139     18  16  18   18   17     23
## SB025     19  17  20   20   18     21
## DH0041    22  21  22   22   19     19
## 3113      14  14  15   15   20     17
```

The areas from all six models are highly correlated (all correlations
are at least 0.991).  Models 3 and 4 give
identical rankings, as translation invariance requires, whereas models
1 and 2, which differ only in the origin, rank some varieties
differently (SB166 is ranked 6 and
10).  The fully invariant models 5 and 6 agree
closely with each other, and for some varieties differ from models 1
to 4: for example SB109 is ranked 13 by
model 5 but between 16 and
19 by models 1 to 4.

# Comparing the variety curves

The area is a single summary of each curve, and two curves of
different shape can have the same area.  To compare the variety curves
themselves, let $g_i^{(m)}(t)$ be the curve of variety $i$ under model
$m$.  A simple measure of the difference between models $m$ and $m'$
is the mean integrated squared difference over the $n_g$ varieties,
\begin{equation}
  D(m, m') = \frac{1}{n_g}\sum_{i=1}^{n_g} \int_0^1
  \left\{ g_i^{(m)}(t) - g_i^{(m')}(t) \right\}^2 dt
  (\#eq:misd)
\end{equation}
and its square root is in the units of the response.  It is compared
with the size of the curves,
$S(m) = n_g^{-1}\sum_i \int_0^1 g_i^{(m)}(t)^2\, dt$, either as the
relative difference $\sqrt{D(m,m')/\{(S(m) + S(m'))/2\}}$ or as a
functional concordance correlation
\begin{equation}
  \rho_c(m, m') = 1 - \frac{D(m, m')}{S(m) + S(m')}
  (\#eq:ccc)
\end{equation}
which, unlike the ordinary correlation, also registers differences in
the scale (shrinkage) of the curves.  The integrals are found by
Simpson's rule on a fine grid of times; for model 6 the curve through
the values at the knots is the natural cubic spline.


``` r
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
##           fm   fmm   fmt  fmtm  fmtb fmncss
## fm     0.000 0.134 0.068 0.068 0.223  0.255
## fmm    0.134 0.000 0.154 0.154 0.272  0.273
## fmt    0.068 0.154 0.000 0.000 0.225  0.218
## fmtm   0.068 0.154 0.000 0.000 0.225  0.218
## fmtb   0.223 0.272 0.225 0.225 0.000  0.293
## fmncss 0.255 0.273 0.218 0.218 0.293  0.000
round(1 - D / outer(S, S, "+"), 3)                           # concordance
##           fm   fmm   fmt  fmtm  fmtb fmncss
## fm     1.000 0.991 0.998 0.998 0.975  0.968
## fmm    0.991 1.000 0.988 0.988 0.963  0.963
## fmt    0.998 0.988 1.000 1.000 0.975  0.976
## fmtm   0.998 0.988 1.000 1.000 0.975  0.976
## fmtb   0.975 0.963 0.975 0.975 1.000  0.957
## fmncss 0.968 0.963 0.976 0.976 0.957  1.000
```

Models 3 and 4 give the same curves, as translation invariance
requires, while moving the origin changes the curves of the
non-invariant models 1 and 2 by about
13% of
their size.  The curves of the fully invariant model 5 differ from
those of models 1 to 4 by
22
to 27%,
several times more than models 1, 3 and 4 differ from each other,
even though the areas under the curves are almost perfectly
correlated.

The differences can be followed over time.  Figure
\@ref(fig:curves-time) shows, at each time, the correlation across
varieties between the curves of each model and those of model 5.


``` r
td <- do.call(rbind, lapply(setdiff(mods, "fmtb"), function(m)
  data.frame(model = m, dc = 1207 * tg,
             cor = sapply(seq_along(tg), function(k)
               cor(curves[[m]][, k], curves$fmtb[, k])))))
td$model <- factor(td$model, levels = setdiff(mods, "fmtb"))
ggplot(td, aes(x = dc, y = cor, colour = model)) +
  geom_line(linewidth = 0.8) +
  labs(x = "degree days", y = "correlation with model 5")
```

```{r curves-time, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "Correlation across varieties between the variety curves of each model and those of the fully invariant model 5, over degree days."}
knitr::include_graphics("rrsplines/figures/curves-time-1.png")
```

The models disagree most early in grain fill, when the differences
between varieties are smallest: at 0 degree days the correlations
with model 5 are
0.64 (model 1),
0.74 (model 2) and
0.79 (models 3
and 4).  The area under the curve is dominated by the later period,
when the varieties differ most and the models agree well, which is why
the areas hardly distinguish the models.

# Features of the curves: the maximum rate of grain fill

Other features of the curves can matter more than the area, for
example the maximum rate of grain fill and the time at which it
occurs, or the maximum of a curve and where it is.  Every curve here is
a spline, $g(t) = \mathbf{a}(t)^T\boldsymbol{\theta}$ with
$\mathbf{a}(t)$ piecewise polynomial, so these features can be found
exactly: on each piece between knots $g'$ and $g''$ are polynomials,
and the turning points are their roots.  `curveextrema` finds every
local maximum and minimum of a curve or of its derivative, and
`curvefeatures` the global one, with intervals.

The rate of grain fill of a variety is the derivative of its total
curve, the overall trend plus the variety curve, so the features are
found for the total curves.  The trend includes the `mbf(ds)` term,
whose B-spline basis has different knots from the P-spline, so the
basis of the total curves combines the two; `splinebasis` forms it,
with the union of the knots as breakpoints and without the columns
that the two bases share (both contain all cubic polynomials).
`predcoef` with `total` predicts the total curves of each variety at
the 11 times, including the fixed effects and the named trend terms,
and with `vcov = TRUE` also returns the prediction error variance
matrix of the coefficients.


``` r
tb <- splinebasis(Ps.obj, Bspline(myds, 0, 1, 5, 3, xname = "ds"))
tb
## Spline basis: degree 3 with 11 columns on [ 0 , 1 ] and 7 interior breakpoints
## Columns kept from the combined bases: 1 2 3 4 5 6 7 8 9 10 11
tot <- predcoef(fmtb, "Gen", "ds", myds, tb$fun(myds), drop = "Gen:dfac",
                total = intersect(c("mbf(zs)", "mbf(ds)"), names(fmtb$G.param)), vcov = TRUE,
                pworkspace = "10Gb")
## the same curves as trend + variety curve above (up to the single
## iteration used by predict)
max(abs(curvevalues(tot$coef, tb, tgrid)[gens, ] - full.curves[gens, ]))
## [1] 4.878874e-05
```

## Intervals for the time of the maximum rate

The maximum rate is $g'(t^*)$, where $g''(t^*) = 0$.  Its prediction
error variance follows from the delta method: at $t^*$ the location
does not contribute, so the variance is
$\mathbf{a}'(t^*)^T\mathbf{V}\mathbf{a}'(t^*)$.  The time $t^*$ is
harder: it is defined only implicitly, as the solution of
$g''(t^*) = 0$, and a delta method standard error can be misleading.

The calibration argument of @vckw99 (section 4.4) gives an interval
directly from $g''(t^*) = 0$.  For any fixed $t$,
$\hat g''(t) = \mathbf{a}''(t)^T\hat{\boldsymbol\theta}$ is linear in
$\hat{\boldsymbol\theta}$, so it is normal with variance
$\mathbf{a}''(t)^T\mathbf{V}\mathbf{a}''(t)$.  At the true $t^*$ its
mean is zero, so the set of $t$ at which $H_0: g''(t) = 0$ is not
rejected,
$$
\left\{t : \hat g''(t)^2 \le \chi^2_{1;\,0.95}\;
\mathbf{a}''(t)^T\mathbf{V}\mathbf{a}''(t)\right\},
$$
contains $t^*$ with probability 0.95.  This is the calibration interval
with target value 0 for $g''$.  It holds for a spline of any type and
degree, and on each interval between knots both sides are polynomials
in $t$, so its end points are found exactly.  It need not be symmetric
about $\hat t^*$, and it can extend to an end of the range when the
curvature of the rate at its peak is poorly determined.  (For cubic
splines $g''$ is piecewise linear, so $t^*$ is a ratio of linear
functions of $\boldsymbol\theta$ and the interval is that of
@Fieller54.)  `curvefeatures` gives this interval for the time of the
maximum, and `curvecalibrate` gives it for any target value and
derivative, for example the time at which a variety reaches a given ear
weight or at which its rate of grain fill falls to a given level, with
the variance of the target if it is a new observation.  Because
$\mathbf{V}$ is the prediction error variance of random effects, these
are prediction intervals.


``` r
mr <- curvefeatures(tot$coef, tb, tot$vcov, feature = "maxrate")
mr <- data.frame(rate = mr$value / 1207, rate.lwr = mr$value.lwr / 1207,
                 rate.upr = mr$value.upr / 1207, dc = 1207 * mr$x,
                 dc.lwr = 1207 * mr$x.lwr, dc.upr = 1207 * mr$x.upr,
                 row.names = rownames(mr))
head(round(mr[order(-mr$rate), ], 4))
##          rate rate.lwr rate.upr       dc   dc.lwr   dc.upr
## DH_283 0.0605   0.0561   0.0650 601.1177 583.9641 620.7101
## SB169  0.0603   0.0564   0.0641 549.2400 536.6773 561.8422
## SB166  0.0598   0.0555   0.0642 591.6965 575.5267 609.7133
## SB163  0.0596   0.0557   0.0636 557.0251 543.8294 570.5078
## 3161   0.0580   0.0537   0.0623 584.9135 568.7857 602.6750
## SB117  0.0579   0.0537   0.0621 579.1463 563.6713 595.8878
```


``` r
ggplot(mr, aes(x = dc, y = rate)) +
  geom_errorbar(aes(xmin = dc.lwr, xmax = dc.upr), orientation = "y",
                width = 0, alpha = 0.3) +
  geom_errorbar(aes(ymin = rate.lwr, ymax = rate.upr), width = 0, alpha = 0.3) +
  geom_point(size = 1) +
  labs(x = "time of maximum rate (degree days)",
       y = "maximum rate of grain fill (per degree day)")
```

```{r maxrate-plot, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "Maximum rate of grain fill of each variety (per degree day) and the time at which it occurs, with 95\\% prediction intervals for the time (from $g''(t) = 0$) and the rate (model 5)."}
knitr::include_graphics("rrsplines/figures/maxrate-plot-1.png")
```


``` r
## asymmetry of the intervals for the time: upper part / lower part
summary((mr$dc.upr - mr$dc) / (mr$dc - mr$dc.lwr))
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##  0.9167  1.0030  1.0539  1.0641  1.1000  1.7486
```

The maximum rate ranges from 0.033 to
0.061 per degree day, reached between
520 and 627 degree days, and the
intervals for the time are 22 to
134 degree days wide (Figure
\@ref(fig:maxrate-plot)).  Some are noticeably asymmetric.

A curve can have more than one peak, and when two are of similar
height which is the highest can change with small changes in the
coefficients; neither the delta method nor the interval above
allows for this.  `curveextrema` lists every local maximum, and
simulation from $N(\hat{\boldsymbol\theta}, \mathbf{V})$ gives
quantile intervals and, in `p.mode`, the proportion of draws whose
maximum is at the same peak as the fitted curve.


``` r
ex <- curveextrema(tot$coef, tb, deriv = 1)
exmax <- ex[ex$type == "max", ]
second <- exmax[ave(-exmax$value, exmax$curve, FUN = rank) == 2, ]
nrow(second)                    # varieties with a second peak in the rate
## [1] 127
summary(1207 * second$x)        # where the second highest peaks are
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##   973.5  1043.8  1051.5  1117.0  1207.0  1207.0
mr.sim <- curvefeatures(tot$coef, tb, tot$vcov, feature = "maxrate",
                        method = "simulate", nsim = 1000, seed = 1)
summary(mr.sim$p.mode)
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##  0.9850  1.0000  1.0000  0.9999  1.0000  1.0000
## simulation and test-inversion limits for the time (degree days)
lim.diff <- 1207 * cbind(lower = mr.sim$x.lwr - mr$dc.lwr / 1207,
                         upper = mr.sim$x.upr - mr$dc.upr / 1207)
summary(lim.diff)
##      lower             upper         
##  Min.   :-2.0350   Min.   :-2.65939  
##  1st Qu.:-0.4427   1st Qu.:-0.65203  
##  Median : 0.3187   Median : 0.06171  
##  Mean   : 0.2330   Mean   : 0.06508  
##  3rd Qu.: 0.8649   3rd Qu.: 0.59012  
##  Max.   : 2.3323   Max.   :13.77173
```

Here the second peaks are all late in grain fill
(after 973 degree days), where the rate is
close to zero, and in every variety at least
98.5% of the draws have their
maximum at the fitted peak.  The simulation intervals agree with the
intervals from $g''(t) = 0$: half of the limits differ by less than
0.6 degree days, and the largest
difference is 14 degree days.

## The maximum rate under the other models

The same calculation for models 1 and 3, whose curves are on the same
time scale (model 4 gives the same curves as model 3), and for model 6
shows how much more the models differ in this feature than in the area
under the curve.

For model 6 the variety curves and the `mbf(ns)` part of the trend are
natural cubic splines with knots at the 11 times, and the trend also
has the fixed intercept and slope and the `mbf(ds)` B-spline.
`splinebasis` combines a `QG` object (the natural cubic spline, whose
coefficients are its values at the knots) with the B-spline.  The
combined basis has more columns than there are times, so the total
curves cannot be recovered from predictions at the 11 times in one
step; instead each part (the variety curves, the `mbf(ns)` and `mbf(ds)`
terms of the trend) is recovered from its own predictions at the 11
times, and the total curves are formed on a fine grid, where they lie
exactly in the span of the basis.  (The random effects stored in the
fitted object are not used: with a `str()` term they can be
mislabelled.)


``` r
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
## [1] 5.350218e-10
mr.other$fmncss <- curvefeatures(theta6, tb6, feature = "maxrate")[gens, ]

mr.cor <- rbind(
  time = sapply(mr.other, function(f) cor(1207 * f$x, mr[gens, "dc"])),
  rate = sapply(mr.other, function(f) cor(f$value / 1207, mr[gens, "rate"])))
round(mr.cor, 3)
##         fm   fmt fmncss
## time 0.927 0.917  0.218
## rate 0.946 0.955  0.973
```

The correlations with model 5 of the time of the maximum rate are only
0.93 (model 1) and
0.92 (model 3), and of the
maximum rate 0.95 and
0.96, compared with at least
0.991 for the areas.

For model 6, the other fully invariant model, the correlations with
model 5 are 0.97 for the
maximum rate but only 0.22 for
its time.  The overall trends of the two models agree (below), so the
difference lies in the variety curves: they differ by
29%
between models 5 and 6, more than between any other pair of models,
even though their areas are almost perfectly correlated.  The P-spline
(6 knots) and the NCSS (knots at the 11 times) represent the shape of
the curves differently, and the time of the maximum rate is sensitive
to the shape.


``` r
mean.rate5 <- colMeans(curvevalues(tot$coef, tb, xf, 1)) / 1207
mean.rate6 <- colMeans(curvevalues(theta6, tb6, xf, 1)) / 1207
peak5 <- 1207 * xf[which.max(mean.rate5)]
peak6 <- 1207 * xf[which.max(mean.rate6)]
c(model5 = peak5, model6 = peak6)
##   model5   model6 
## 564.2725 561.2550
summary(1207 * mr.other$fmncss$x)    # model 6 times of maximum rate
##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
##   509.6   559.3   562.9   560.7   564.9   569.6
```

The mean rate of grain fill peaks at about 564 degree days
under model 5 and 561 under model 6.  Features of the total
curves depend on how the trend is modelled as well as on the variety
curves, so models compared in this way should have comparable trend
terms, as these do.  Features that depend
on the shape of the curves, rather than on their overall level, are
where the choice of model matters.

# References {-}

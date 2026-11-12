<!--
  SOURCE FILE for the "splinetools basics" vignettes (HTML and PDF).
  Edit THIS file, then run vignettes/precompile.R (needs asreml) to
  regenerate basics.md and the figures.  Do not edit basics.md by hand.
-->



# Introduction

The `splinetools` package provides a suite of functions that allow a
range of splines to be used in modelling.  Currently, the
functionality can be used in ASReml-R [@Butleretal23].  The package
utilises the `mbf` structure in ASReml-R, and some functionality
requires the use of `own` to incorporate defined functions that are
also provided in the package.  These two structures provide a powerful
way to incorporate basis functions and penalties/variance models in a
mixed model analysis.

This vignette provides a brief outline of the various basic spline
functions that are available in the package, and then shows how to use
the package in conjunction with ASReml-R to analyse a simple example.

# Example

@Silverman85 used the so-called motorcycle data to illustrate the
fitting of the natural cubic smoothing spline.  The data set, `mcycle`,
is available in the `MASS` package [@VenablesRipley02].  There are
aspects of the data that will not be explored.  The main aim is to
illustrate the use of various components of the `splinetools` package.

The data arose from simulations of a motorcycle accident in testing a
helmet.  There are two variables, namely the time of impact (in
milliseconds) and the acceleration (g).  The aim is to fit a model to
the data, relating acceleration to time.

To perform the analyses in R, we begin with some declarations.  The
packages are attached, ASReml-R options set, and the data set accessed.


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
base.plot
```

```{r mcycle, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "Motorcycle impact data."}
knitr::include_graphics("basics/figures/mcycle-1.png")
```

Figure \@ref(fig:mcycle) is a scatterplot of the data as specified by
the `base.plot` in this initial section of code.  Clearly the
acceleration over time changes in a non-linear fashion.

# Simple setup

Consider data $y_i$, $i=1,2,\dots,n$ with corresponding continuous
variate $t_i$, having $p$ distinct values.  Ordering the $t_i$, we
have $a \le t_1 \le t_2 \le \ldots \le t_n \le b$.  For the motorcycle
data, $n=133$ with $p=94$
distinct times.

In the simplest situation we might want to relate the response to the
variate in a model
\begin{equation}
  y_i = g(t_i) + e_i (\#eq:modi)
\end{equation}
or in vector form
\begin{equation}
  \mathbf{y} = \mathbf{g} + \mathbf{e} (\#eq:modv)
\end{equation}
It is assumed that $\mathbf{e} \sim N(\mathbf{0}, \sigma^2 \mathbf{R})$,
for some positive definite matrix $\mathbf{R}$.  The function $g(t)$
is assumed to be smooth.  In the simplest case, estimation is based on
a penalised log-likelihood, namely
\begin{equation}
\ell_p = -\frac{1}{2}\log \textrm{det}\; \sigma^2\mathbf{R} - \frac{1}{2\sigma^2} \left\lbrace
  (\mathbf{y} - \mathbf{g})^T\mathbf{R}^{-1}(\mathbf{y} - \mathbf{g})
  + \lambda J(g) \right\rbrace
(\#eq:plogl)
\end{equation}
where $J(g)$ is a penalty function.  The parameter $\lambda$ governs
the trade-off between smoothness (large $\lambda$) and fidelity to the
data (small $\lambda$).  Extensions of this simple form include
adaptive splines.

# Truncated power function

The truncated power function (TPF) of power or degree $p$ is defined by
\begin{equation}
  P(t;p, a) = (t-a)^pI(t > a) (\#eq:tpf)
\end{equation}
where $I(u)$ is the indicator function which is 1 if $u\ge 0$ and 0 if
$u<0$.  Thus $a$ is the point at which the power function becomes
non-zero.  Figure \@ref(fig:tpf) is an example, with $a=20$ and $p=3$
(and hence a cubic).  The following code results in the Figure.


``` r
xx <- sort(unique(mcycle$times))
tp <- tpower(xx, 20, 3)
tp.df <- data.frame(times = xx, accel = tp)
ggplot(tp.df, aes(x = times, y = accel)) +
  labs(x = "time (ms)", y = "Truncated power function") + geom_line()
```

```{r tpf, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "Truncated power function with $a = 20$ and $p = 3$."}
knitr::include_graphics("basics/figures/tpf-1.png")
```

The TPF can be used to define B-splines [@EilersMarx10], occurs in
Green's functions in the development of natural cubic smoothing
splines and via Reproducing Kernel Hilbert Spaces [@Wahba90], and
regression splines [@Ruppertetal03].  The ReLU activation function in
artificial neural networks [@Jarrettetal09] is a special case of the
TPF with $p=1$ and $a=0$.

# Penalised regression splines

Penalised regression splines are built on a base polynomial, together
with a truncated power function basis that facilitates smoothing.
@Ruppertetal03 provide a simple justification for the power functions
by building on the broken stick model which can be represented using a
truncated power model of degree 1.  For a degree $k$ regression
spline, the function $g(\cdot)$ is represented by
$$
g(t) = \sum_{j=0}^k \tau_{j} t^j + \sum_{j=1}^r u_j P(t;p, x_j)
$$
The effects $u_j$ are penalised.  If $\mathbf{u}$ is the vector of
$u_j$, the penalty is given by
\begin{equation}
  J(g) = \lambda \mathbf{u}^T \mathbf{u} (\#eq:RJg)
\end{equation}
This is a simple *ad hoc* penalty which is designed to shrink the
estimator and hence provide a smoother.

The truncated power function basis can be numerically unstable for
computations.  The `splinetools` package has a function `Rspline` that
can generate the required basis functions, but it is not recommended
that these models be fitted because of their numerical instability.

Alternative basis functions are often used.  In the following section
we turn to the B-spline basis which is related to the truncated power
function basis.  B-splines are computationally more stable and are
easy to generate.

# B-splines

B-splines are the building blocks for many smoothing methods.  They
are described briefly here.  @db78 provides a comprehensive account of
properties of B-splines.

B-splines are based on local polynomials, and hence any basis or set
of B-splines depends on the degree of the polynomial selected
(piecewise in this case) denoted by $p$.  The set of B-splines covers
a defined interval and the definition depends on a set of knot points.
Thus consider a set of $r$ equally spaced increasing knots
($x_1, \ldots, x_r$) with spacing $h$.  Note that we are following the
recommendation of @Eilersetal15 who use equally spaced knots.  We
assume the interval of interest is defined by $x_1$ and $x_r$, so that
$x_2, \ldots, x_{r-1}$ are the so-called internal knots.  To define a
full set of B-spline basis functions, there is a requirement to select
an additional $p$ knots below $x_1$ ($x_{-(p-1)}, \ldots, x_0$) and
another $p$ knots above $x_r$ ($x_{r+1}, \ldots, x_{r+p}$).  The
placement of these additional knots is arbitrary but equally spaced
knots are recommended by @Eilersetal15.  The use of coincident knots
at the end-points, $x_1$ and $x_r$, is not recommended.  The number of
B-spline basis functions that are generated with the $r+2p$ knots is
then $r+p-1$.

B-splines can be generated from the truncated power function basis.
In fact B-splines of degree $p$ can be constructed from $(p+1)$th
divided differences of the truncated power function basis of degree
$p$ on the same knots [@EilersMarx10].  The $j$th B-spline basis
function, $j=1,2,\ldots,r+p-1$, is given by
\begin{equation}
  B(t;p, x_{j+1}) = \frac{(-1)^{p+1}}{h^pp!} \Delta^{p+1} P(t;p, x_{j+1}) (\#eq:Bj)
\end{equation}
where $\Delta^p$ is the difference operator of order $p$; recall $h$
is the spacing between the $r + 2p$ equally spaced knots.  Using this
construction $r+p-1$ basis functions will be generated and these can
be evaluated at the $t_i$, $i=1,2,\ldots,n$, to form an
$n \times (r+p-1)$ matrix $\mathbf{B}_p$.

The following code leads to Figure \@ref(fig:bspline), an example of a
B-spline basis function, and demonstrates the local nature (or finite
support) of the function.


``` r
xx <- seq(15, 22, by = 0.1)
bsi <- bbasei(xx, 16:21, 1, deg = 3)
bsi.df <- data.frame(times = xx, accel = bsi)
ggplot(bsi.df, aes(x = times, y = accel)) +
  labs(x = "time (ms)", y = "B-spline") + geom_line()
```

```{r bspline, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "A cubic B-spline basis function."}
knitr::include_graphics("basics/figures/bspline-1.png")
```

B-splines can be used to represent the underlying function $g(\cdot)$
in \@ref(eq:modi),
\begin{equation}
  g(t) = \mathbf{B}_p(t)^T \boldsymbol{\theta} (\#eq:gt)
\end{equation}
where $\mathbf{B}_p(t)$ is the vector of B-spline basis functions
evaluated at $t$ and the vector $\boldsymbol{\theta}$ contains unknown
coefficients to be estimated.  For the vector of function values
$\mathbf{g}$ at the design points $t_1, t_2, \dots, t_n$
$$ \mathbf{g} = \mathbf{B}_p \boldsymbol{\theta} $$
The coefficients $\boldsymbol{\theta}$ can be considered fixed effects
or can be penalised.  In the latter case, a simple form of penalty is
\begin{equation}
  J(g) = \boldsymbol{\theta}^T\boldsymbol{\theta} (\#eq:BJg)
\end{equation}
With this quadratic penalty, $\boldsymbol{\theta}$ can also be
considered a random effect with variance parameter
$\sigma_a^2 = 1/\lambda$, the inverse of the smoothing parameter.

Derivatives of $g(\cdot)$ can be found using derivatives of B-splines.
From @db78 and @Hernandezetal23, the $k$th derivative of $g(t)$ under
the specification \@ref(eq:gt) is
\begin{align}
  g^{(k)}(t) &= \frac{\partial^k}{\partial t^k} g(t) =
                 \sum_{j=k+1}^{r+p-1} B(t; p-k, x_{j+1})
                 \frac{\Delta^k\theta_j}{h^k} (\#eq:dg1) \\
  &= h^{-k} \mathbf{B}_{p-k}^T(t) \mathbf{D}_k
      \boldsymbol{\theta} (\#eq:dg2)
\end{align}
where $\mathbf{B}_{p-k}$ is a vector of B-splines of degree $p-k$
evaluated at $t$, and $\mathbf{D}_k$ is a matrix representation of
$\Delta^k$, the difference operator of order $k$.

# P-splines

P-splines were developed by @em96 and involve penalising the
coefficients $\boldsymbol{\theta}$ of the B-spline representation of
$g(t)$ in \@ref(eq:gt).  The penalty is given by
\begin{equation}
J(g) = \boldsymbol{\theta}^T\mathbf{D}_d \mathbf{D}_d^T \boldsymbol{\theta}
(\#eq:penP)
\end{equation}
where $\mathbf{D}_d$ is a differencing matrix of order $d$ and hence
is of size $(r+p-1) \times (r+p-1-d)$.  The penalty provides smoothing
of the B-spline coefficients $\boldsymbol{\theta}$.

# Cubic smoothing splines

For the cubic smoothing spline [@cw79] the penalty in
\@ref(eq:plogl) is (on the interval $(a,b)$)
\begin{equation}
  J(g) = \int_a^b \left\lbrace g''(t) \right\rbrace^2 dt (\#eq:CJg)
\end{equation}
Let $h_j = t_{j+1}-t_j$ ($j=1,2,\ldots,p-1$), and let $\mathbf{Q}_s$
be the $p\times (p-2)$ matrix whose only non-zero elements are
($i=1,2,\ldots,p-2$)
\begin{equation}
Q_{s;i,i} = \frac{1}{h_i}, \quad Q_{s;i+1,i} = -\left( \frac{1}{h_i} +
    \frac{1}{h_{i+1}}\right), \quad Q_{s;i+2,i} = \frac{1}{h_{i+1}}
(\#eq:Qs)
\end{equation}
and let $\mathbf{G}_s$ be the $(p-2) \times (p-2)$ matrix whose
non-zero elements are
\begin{equation}
G_{s;i,i+1} = G_{s;i+1,i} = \frac{h_{i+1}}{6}, \quad G_{s;i,i} =
\frac{h_i+h_{i+1}}{3} (\#eq:Gs)
\end{equation}
Then, despite \@ref(eq:CJg) involving a continuous function, as
given in @gs94, the penalty can be written as
\begin{equation}
 J(g) = \mathbf{g}^T \mathbf{K}_s \mathbf{g} = \mathbf{g}^T
 \mathbf{Q}_s \mathbf{G}_s^{-1} \mathbf{Q}_s^T \mathbf{g}
(\#eq:CJg2)
\end{equation}

# Penalised splines as mixed models

For B-splines, the term can be fitted as fixed or random.

For the natural cubic smoothing spline, @vckw99 show that a mixed
model representation exists for $\mathbf{g}$, namely
\begin{equation}
  \mathbf{g} = \mathbf{X}_s\boldsymbol{\tau}_s + \mathbf{Z}_s\mathbf{u}_s
(\#eq:mms)
\end{equation}
where $\mathbf{X}_s = [ \mathbf{1}\; \mathbf{t}]$, $\mathbf{1}$ is a
$p\times 1$ vector of ones and $\mathbf{t}$ is $p\times 1$ with $i$th
component $t_i$.  Further,
$\mathbf{Z}_s = \mathbf{Q}_s(\mathbf{Q}_s^T\mathbf{Q}_s)^{-1}\mathbf{G}_s^{1/2}$
where $\mathbf{G}_s^{1/2}$ is the matrix square root found by an
eigen-decomposition or the Cholesky factor, the latter being used in
ASReml-R.  The fixed effects as prescribed by the term
$\mathbf{X}_s \boldsymbol{\tau}_s$ are an intercept and slope of a
simple linear regression; the smoothest function is a straight line.
The vector $\mathbf{u}_s$ is assumed to be distributed as
$N(\mathbf{0}, \sigma_s^2\mathbf{I}_{p-2})$ where
$\sigma_s^2 = \sigma^2/\lambda$.  With the mixed model formulation,
the penalty reduces to
\begin{equation}
 J(g) = \mathbf{u}_s^T \mathbf{u}_s
(\#eq:pmms)
\end{equation}

@Eilers99 showed that a mixed model representation is possible for
P-splines.  Let $\mathbf{u}_p = \mathbf{D}_d^T \mathbf{a}$ and
$\mathbf{Z}_p = \mathbf{D}_d(\mathbf{D}_d^T\mathbf{D}_d)^{-1}$.  If
$\mathbf{L}_p$ is such that $\mathbf{L}_p^T \mathbf{D}_d = \mathbf{0}$
and $\mathbf{L}_p^T\mathbf{L}_p = \mathbf{I}$, the mixed model
representation of $\mathbf{a}$ is
$$
  \mathbf{a} = \mathbf{L}_p\boldsymbol{\tau} + \mathbf{Z}_p\mathbf{u}_p
$$
and the penalty implies
$\mathbf{u}_p \sim N(0,\;\sigma^2_p \mathbf{I}_{r+p-1-d})$, and
$\lambda_p = \sigma^2/\sigma^2_p$.  Note that
$\mathbf{B}_s \mathbf{L}_p = \mathbf{X}_s$ defined for the NCSS, and
we can define $\mathbf{Z}_p = \mathbf{B}_s \mathbf{Q}_p$ and include
terms in a mixed model.

Extensions of the B-spline, P-spline and NCSS to include multiple
smoothing parameters also have a mixed model formulation where the
additional smoothing parameters define an inverse variance or
information matrix.

Lastly, @Boer23 presented an alternative formulation of P-splines.  If
$\mathbf{B}_s$ is a matrix of B-spline basis functions of degree $p$,
the model for $g(\cdot)$ at the observed $t_i$ is
\begin{equation}
  \mathbf{g} = \mathbf{X} \boldsymbol{\tau} + \mathbf{B}_s
  \mathbf{u} (\#eq:Boerg)
\end{equation}
where $\mathbf{X}$ is a matrix of columns of powers of $t$ up to power
$d-1$ at $t_i$, $i=1,2,\ldots,n$; note that $d$ is the order of the
difference in the standard formulation of the P-spline.

On the interval $[t_1, t_n]$, define
\begin{equation}
  t_{*j} = t_1 + (j-1) \frac{t_n-t_1}{d-1}, \qquad
  j=1,\ldots,d (\#eq:tstar)
\end{equation}
and let $\mathbf{B}_{*s}^T$ be the $d\times (r+p-1)$ matrix of
B-spline basis functions of degree $p$ evaluated at the $t_{*j}$.  The
penalty is then given by
\begin{equation}
  J(g) = \mathbf{u}^T (\mathbf{D}_d \mathbf{D}_d^T + \mathbf{B}_{*s}
  \mathbf{B}_{*s}^T) \mathbf{u} (\#eq:BoerJg)
\end{equation}
The advantage of \@ref(eq:Boerg) is that $\mathbf{X}$ is simple, and
$\mathbf{B}_s$ is a sparse matrix.  @Boer23 states that
\@ref(eq:BoerJg) results in a much faster algorithm for estimation.

# B-splines in splinetools

The `Bspline` function in the `splinetools` package can be used to
generate a B-spline object that contains information that can be used
in model fitting.  The following code sets up a data frame that can be
used with the `mbf` structure in `asreml` to fit a B-spline.  Twenty
(20) knot points are used, which results in 22 basis functions.


``` r
xx <- sort(unique(mcycle$times))
Bs.obj <- Bspline(xx, min(xx), max(xx), nknots = 20, deg = 3,
                  xname = "times")
names(Bs.obj)
##  [1] "x"         "xl"        "xr"        "nknots"    "knots"     "degree"   
##  [7] "Bs"        "dx"        "deriv"     "integral"  "normalise" "area"
Bs.df <- Bs.obj$Bs
dim(Bs.df)   # the first column holds the times
## [1] 94 23
```

The B-spline basis can then be fitted as a fixed effect or as a random
effect.


``` r
fm0 <- asreml(accel ~ 1 + mbf(bs), data = mcycle,
              mbf = list(bs = list(key = c("times", "times"),
                                   cov = "Bs.df")))
mcycle$fit0 <- fitted(fm0)
fm1 <- asreml(accel ~ 1, random = ~ mbf(bs), data = mcycle,
              mbf = list(bs = list(key = c("times", "times"),
                                   cov = "Bs.df")))
mcycle$fit1 <- fitted(fm1)
```

Figure \@ref(fig:bs-fixed-random) shows the difference in fit for the
data.  The random version appears smoother.


``` r
base.plot +
  geom_line(mapping = aes(x = times, y = fit0), data = mcycle, color = "darkorange") +
  geom_line(mapping = aes(x = times, y = fit1), data = mcycle, color = "blue")
```

```{r bs-fixed-random, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "B-spline fits for the motorcycle data.  The orange line is for a fixed B-spline fit, while the blue line is the fit under a random model."}
knitr::include_graphics("basics/figures/bs-fixed-random-1.png")
```

The impact of the number of knots chosen, and hence the number of
basis functions fitted, is presented in Figure \@ref(fig:bs-knots).
Using a random effects model, the blue line is the fit for 20 knots
and the green line is the fit with 10 knots.  The latter is smoother
and shows that for B-splines, the number of knots can play the role of
a smoothing parameter, in addition to the actual smoothing parameter.


``` r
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
```

```{r bs-knots, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "B-spline fits for the motorcycle data.  The blue line is for a B-spline fit with 20 knots, while the green line is the B-spline fit with 10 knots."}
knitr::include_graphics("basics/figures/bs-knots-1.png")
```

The fit and prediction interval bands are presented in Figure
\@ref(fig:bs-bands).  Because the same plot is used for several models
below, a small function draws the fitted curve with bands of two
standard errors either side, over the data.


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

An `mbf` term can only be predicted at the data times, so the curve is
predicted there, with its variance matrix, and drawn on a fine grid of
times.  The fitted curve is a B-spline with the 20 knots, so `pvalscoef`
recovers its coefficients on that basis exactly from the predictions,
and `curvepredict` evaluates the curve and its standard errors on the
fine grid.


``` r
fine <- seq(min(xx), max(xx), length.out = 501)
p1 <- asrpredict(fm1, classify = "times", levels = list(times = xx),
                 vcov = TRUE, maxit = 1)
c1 <- pvalscoef(p1, Bs.obj, "times")
fm1.pred <- list(pvals = curvepredict(c1, Bs.obj, fine, xname = "times"))
band.plot(fm1.pred)
```

```{r bs-bands, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "The solid line is the B-spline fit with 20 knots, while the dashed lines provide prediction interval bands on the fit.  The grey points are the data."}
knitr::include_graphics("basics/figures/bs-bands-1.png")
```

# P-splines in splinetools

The `Pspline` function constructs an object that has components that
can be used to fit a P-spline using the mixed model form of
@Eilers99.  There are two data frames, one for the fixed effects
component, $\mathbf{X}_s$, and one for the random effects component,
$\mathbf{Z}_s$.  The following code shows how to form the object,
defining the components that are subsequently used in model fitting,
and some output to see the first few rows of each data frame.  The
underlying B-spline is of degree 3, has 20 initial knots and the order
of differencing is 2.


``` r
Ps.obj <- Pspline(xx, min(xx), max(xx), nknots = 20, deg = 3, order = 2,
                  xname = "times")
names(Ps.obj)
##  [1] "xx"        "xname"     "nknots"    "knots"     "dx"        "degree"   
##  [7] "order"     "Bs"        "La"        "Delta"     "Xs"        "Zs"       
## [13] "method"    "integral"  "normalise" "area"

Xs.df <- Ps.obj$Xs
head(Xs.df)
##   times   times.1    times.2
## 1   2.4 0.2132007 -0.3192488
## 2   2.6 0.2132007 -0.3169354
## 3   3.2 0.2132007 -0.3099952
## 4   3.6 0.2132007 -0.3053685
## 5   4.0 0.2132007 -0.3007417
## 6   6.2 0.2132007 -0.2752943

Zs.df <- Ps.obj$Zs
head(Zs.df[, 1:6], n = 3)
##   times     times.1   times.2   times.3  times.4  times.5
## 1   2.4  0.00856390 0.5364201 1.0942970 1.526256 1.843027
## 2   2.6 -0.02272496 0.4700050 1.0300432 1.464801 1.784875
## 3   3.2 -0.09141975 0.2740222 0.8372818 1.280436 1.610422
```

The P-spline is fitted in `asreml` as follows.


``` r
fm3 <- asreml(accel ~ mbf(Xs) - 1, random = ~ mbf(Zs), data = mcycle,
              mbf = list(Xs = list(key = c("times", "times"), cov = "Xs.df"),
                         Zs = list(key = c("times", "times"), cov = "Zs.df")))
mcycle$fit3 <- fitted(fm3)
summary(fm3)$varcomp
##         component std.error  z.ratio bound %ch
## mbf(Zs) 1593.3310 749.76984 2.125094     P   0
## units!R  510.1101  66.07456 7.720219     P   0

base.plot +
  geom_line(mapping = aes(x = times, y = fit1), data = mcycle,
            color = "blue") +
  geom_line(mapping = aes(x = times, y = fit3), data = mcycle,
            color = "darkgreen")
```

```{r ps-fit, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "The blue line is for a random B-spline fit, while the green line is the fit using a P-spline with the same number of knots."}
knitr::include_graphics("basics/figures/ps-fit-1.png")
```

Figure \@ref(fig:ps-fit) compares the fit of a B-spline and P-spline
based on the same number of knots.  The P-spline is clearly smoother
because of the difference penalty.  The fitted curve plus prediction
interval bands are given in Figure \@ref(fig:ps-bands).


``` r
p3 <- asrpredict(fm3, classify = "times", levels = list(times = xx),
                 vcov = TRUE, maxit = 1)
c3 <- pvalscoef(p3, Ps.obj, "times")
fm3.pred <- list(pvals = curvepredict(c3, Ps.obj, fine, xname = "times"))
band.plot(fm3.pred)
```

```{r ps-bands, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "The solid line is the P-spline fit with 20 knots, while the dashed lines provide prediction interval bands on the fit."}
knitr::include_graphics("basics/figures/ps-bands-1.png")
```

The `Pspline` function also provides the structures required for the
formulation of @Boer23.  The argument `method` is `"EilersMarx"` by
default, and any other string results in using the alternative
formulation.  The following code illustrates forming the P-spline
object for the alternative method, and fitting the model.  It requires
the `own` specification and the use of the `boerPspl` function that is
part of the `splinetools` package.  This function is defined as


``` r
boerPspl <- function(order, kappa, Jg = Penalty) {
    Gi <- kappa * Jg
    G <- MASS::ginv(Gi)
    dGi <- Jg
    dG <- -G %*% dGi %*% G
    list(G, dG)
}
```

`asreml` calls an `own` function with only two arguments, `order` and
`kappa`, so the penalty matrix `Jg` cannot be passed to `boerPspl`
directly.  The function `ownfun` returns a version of `boerPspl` with
the penalty matrix stored inside it, and the name of that function is
given to `own`.  It must be created at the top level of the session
(the global environment), where `asreml` looks for it.  Alternatively,
the default value of `Jg` is an object called `Penalty`, so assigning
the penalty matrix to `Penalty` and using `"boerPspl"` in `own` gives
the same fit; `ownfun` avoids having to overwrite `Penalty` for each
new model.


``` r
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
##                   component std.error  z.ratio bound %ch
## mbf(Bs)!mbf(Bs).1  163.3134  89.16281 1.831631     P   0
## units!R            510.1101  66.07456 7.720219     P   0
```

When this analysis is run, the model fit is identical to the
Eilers--Marx form: the REML log-likelihoods agree and the fitted values
are the same to numerical precision.


``` r
c(EilersMarx = fm3$loglik, Boer = fm4$loglik)
## EilersMarx       Boer 
##  -493.9829  -493.9829
max(abs(fitted(fm3) - fitted(fm4)))
## [1] 6.514937e-07
```

Note that the smoothing parameter estimates differ because the design
matrices differ between the two models.

# NCSS in asreml

Fitting the NCSS in `asreml` does not require the `splinetools`
package.  There are standard functions available in this case.  Note
however, there are functions in `splinetools` that implement the
NCSS, using a similar construct to the `Bspline` and `Pspline`
functions.  This will be discussed in the next section.

Using the structures provided by ASReml-R, the fit can be carried out
as follows.  Firstly, note that `spl(times)` is the random effects
component of the mixed model form of the NCSS.  The fixed effects in
the model are the intercept and linear trend, and these are part of
the NCSS.  These two terms must be provided manually as in the
following.

There is a catch.  `spl(times)` places knots at the distinct values of
`times` only if there are at most `asreml.options()$knots` of them (50
by default), and only if the number of knots `k` is not given.  The
motorcycle data have 94 distinct times, so
the default fit is silently of reduced rank, with 50 equally spaced
knots, and is not the NCSS.  `splcheck` reports this.


``` r
fm5 <- asreml(accel ~ 1 + times, random = ~ spl(times), data = mcycle)
## Notice  : Spline design points closer than .005520 have been merged
splcheck(fm5)
## Warning: spl() term(s): spl(times).  predict() interpolates spl() curves
## linearly between the data values, so curves, rates and maxima predicted on a
## finer grid are wrong; predict at the data values and use splinebasis(QG(knots))
## instead.  Not full rank (spl(times): 50 equally spaced knots): the curve is not
## the NCSS through its values at the data and cannot be reconstructed.  Omit k
## and set asreml.options(knots = ) to at least the number of distinct values, or
## use ncss() with mbf.
```

Raising `knots` to at least the number of distinct times gives the full
rank NCSS.  A second catch is that `predict` refits the model with the
*current* options, not those stored in the fit (in `fm5$options`), so
after the option is reset, as here, `predict(fm5, ...)` would refit
`spl()` with 50 knots.  `asrpredict` predicts with the fit's own
options, and is used below.


``` r
asreml.options(knots = 100)
fm5 <- asreml(accel ~ 1 + times, random = ~ spl(times), data = mcycle)
## Notice  : Spline design points closer than .005520 have been merged
asreml.options(knots = 50)
mcycle$fit5 <- fitted(fm5)
base.plot +
  geom_line(mapping = aes(x = times, y = fit1), data = mcycle, color = "blue") +
  geom_line(mapping = aes(x = times, y = fit3), data = mcycle, color = "darkgreen") +
  geom_line(mapping = aes(x = times, y = fit5), data = mcycle, color = "red")
```

```{r ncss-fit, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "The blue line is for a random B-spline fit, the green line is the fit using a P-spline with the same number of knots and the red line is the NCSS fit."}
knitr::include_graphics("basics/figures/ncss-fit-1.png")
```

Figure \@ref(fig:ncss-fit) compares the three fits.  Figure
\@ref(fig:ncss-bands) gives the NCSS fit plus prediction interval
bands on a fine grid of times.  The curve should not be predicted on
the fine grid with `predict`: between the data values `predict`
interpolates an `spl()` curve linearly, not along the cubic spline (see
the next section).  Instead the curve is predicted at the data times,
which are the knots, with its variance matrix, and `curvepredict`
evaluates the natural cubic spline through those values, and its
standard errors, on the fine grid.


``` r
p.knots <- asrpredict(fm5, classify = "times", levels = list(times = xx),
                      vcov = TRUE, maxit = 1)
## Notice  : Spline design points closer than .005520 have been merged
ghat <- p.knots$pvals$predicted.value       # the curve at the knots
V.knots <- as.matrix(p.knots$vcov)
fine <- seq(min(xx), max(xx), length.out = 501)
fm5.pred <- list(pvals = curvepredict(ghat, QG(xx), fine, vcov = V.knots,
                                      xname = "times"))
band.plot(fm5.pred)
```

```{r ncss-bands, echo = FALSE, purl = FALSE, out.width = "85%", fig.cap = "The solid line is the NCSS fit, while the dashed lines provide prediction interval bands on the fit."}
knitr::include_graphics("basics/figures/ncss-bands-1.png")
```

# NCSS using splinetools

There is a function in `splinetools` that is equivalent to `Bspline`
and `Pspline` for the NCSS.  The function is `ncss`, and its `Zs`
component is used with `mbf`.  With knots at the distinct times it
gives exactly the same fit as the full rank `spl(times)`.  With
`nknots` it gives a reduced rank NCSS with equally spaced knots, whose
form, unlike that of a reduced rank `spl()`, is known.


``` r
Zn.df <- ncss(mcycle$times, xname = "times")$Zs
fm6 <- asreml(accel ~ 1 + times, random = ~ mbf(Zn), data = mcycle,
              mbf = list(Zn = list(key = c("times", "times"), cov = "Zn.df")))
c(spl = fm5$loglik, ncss = fm6$loglik)
##       spl      ncss 
## -500.2929 -500.2929
max(abs(fitted(fm5) - fitted(fm6)))
## [1] 1.929547e-05
```

A natural cubic spline is determined by its values at the knots, so a
fitted NCSS can be evaluated anywhere, exactly, from its predictions at
the knots.  `splinebasis` with a `QG` (or `ncss`) object forms the
basis whose coefficients are the values at the knots, and
`curvevalues` (or `curvepredict`, as above) gives the curve and its
derivatives.  Predicting on the fine grid with `predict` instead gives
the linear interpolation between the data values:


``` r
sb.ncss <- splinebasis(QG(xx))
p.fine <- asrpredict(fm5, classify = "times", levels = list(times = fine),
                     maxit = 1)$pvals$predicted.value
## Notice  : Spline design points closer than .005520 have been merged
max(abs(p.fine - approx(xx, ghat, fine)$y))                # linear
## [1] 1.429967e-13
max(abs(p.fine - as.vector(curvevalues(ghat, sb.ncss, fine))))  # not the NCSS
## [1] 1.456638
```

Features of the fitted curve, such as the greatest deceleration and
when it occurs, are found exactly by `curvefeatures`, with a
prediction interval for the value and a Fieller interval for the time
(see the Random regression splines vignette for the details).
`curveextrema` lists every local maximum and minimum.


``` r
cf.min <- curvefeatures(ghat, sb.ncss, V.knots, feature = "min")
cf.max <- curvefeatures(ghat, sb.ncss, V.knots, feature = "max")
rbind(min = cf.min, max = cf.max)
##          value        x boundary  kink se.value  value.lwr  value.upr      se.x
## min -117.42503 21.27677    FALSE FALSE 7.164846 -131.46787 -103.38219 0.7122068
## max   38.94746 31.88747    FALSE FALSE 7.766133   23.72612   54.16881 0.8202402
##        x.lwr    x.upr x.open
## min 19.81666 22.47589  FALSE
## max 30.30969 57.60000   TRUE
curveextrema(ghat, sb.ncss)
##   curve type         x       value boundary  kink
## 1     1  max  2.400000   -1.083306     TRUE FALSE
## 2     1  min  6.276085   -2.405163    FALSE FALSE
## 3     1  max 11.534775    1.039883    FALSE FALSE
## 4     1  min 21.276769 -117.425032    FALSE FALSE
## 5     1  max 31.887468   38.947465    FALSE FALSE
## 6     1  min 40.440606    2.853755    FALSE FALSE
## 7     1  max 42.522922    4.279853    FALSE FALSE
## 8     1  min 48.759583   -8.347014    FALSE FALSE
## 9     1  max 57.600000    8.679512     TRUE FALSE
```

The deepest deceleration is -117 g
(interval -131 to
-103) at
21.3 ms (interval
19.8 to 22.5).
The largest acceleration after the impact, 39 g
at 31.9 ms, is located much less precisely:
its interval reaches the end of the data
(`x.open` is TRUE), because after the peak the curve is
nearly flat and its slope is not significantly different from zero.
The 9 turning points include small
wiggles at the ends.  When a curve has two peaks of similar height,
which one is the highest can change with small changes in the fit;
simulation from the variance matrix shows whether this matters
(`p.mode` is the proportion of draws whose minimum is at the same
local minimum as the fitted curve).


``` r
min.sim <- curvefeatures(ghat, sb.ncss, V.knots, feature = "min",
                         method = "simulate", nsim = 2000, seed = 1)
min.sim[, c("value", "x", "x.lwr", "x.upr", "p.mode")]
##      value        x    x.lwr    x.upr p.mode
## 1 -117.425 21.27677 20.07644 22.36039      1
```

Here 100% of the draws have their minimum
at the same place, and the simulation interval for the time
(20.1 to 22.4
ms) is similar to the Fieller interval.

The time of the steepest fall in acceleration (`feature = "minrate"`)
shows why an interval is better than a standard error for a location.


``` r
mrate <- curvefeatures(ghat, sb.ncss, V.knots, feature = "minrate")
mrate[, c("value", "x", "se.x", "x.lwr", "x.upr", "x.open")]
##       value        x     se.x x.lwr x.upr x.open
## 1 -22.92475 16.47706 1.454989   2.4  57.6   TRUE
```

The steepest fall, -22.9 g per ms, is
estimated at 16.5 ms, and the delta method
gives a standard error of 1.5 ms.  The
Fieller interval, however, is 2.4 to
57.6 ms: the second derivative of the
fitted curve is nowhere significantly different from zero, so the data
do not determine where the rate of change is greatest, even though
the rate itself is well determined.

`curvearea` gives the area under the curve (as does `area.ncss`), and
`dncss` and `d2ncss` the first and second derivatives at given times.

# Discussion

The R code for all the analyses in this vignette is installed with the
package as a script.  It can be found, and opened, with


``` r
basics.R <- system.file("scripts", "basics.R", package = "splinetools")
file.edit(basics.R)
```

# References {-}

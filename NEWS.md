# splinetools 1.1.0

## New functions

* Curve summaries for any spline basis (B-spline, P-spline, random
  regression P-spline, NCSS, or a combination such as trend plus genotype
  curve), all exact because the bases are piecewise polynomial:
  `splinebasis()`, `curvevalues()`, `curvepredict()`, `curvearea()`,
  `curveextrema()`, `curvefeatures()` (maximum, minimum, maximum and
  minimum rate and their locations, with delta method and test-inversion
  intervals, or simulation) and `curvecalibrate()` (inverse prediction,
  following Verbyla et al., 1999, section 4.4).
* Random regression tools: `rrbasis()`, `rrcurves()`, `rrarea()`,
  `gencoef()`, `predcoef()` and `pvalscoef()`.
* `ownfun()` binds extra arguments to an `own()` variance function, so
  several models, or several `own()` terms, can use different inputs in one
  session.
* `asrpredict()` calls `predict()` with the options the model was fitted
  with; `splcheck()` reports `spl()` terms and their limitations.
* `ownstart()` gives starting values for `adapBs()` and `varhet()` variance
  functions (made by `ownfun()`) at which they equal a simpler fitted model:
  the ordinary spline with one variance, or a homogeneous residual.  For a
  B-spline basis (a partition of unity) the start is exact, so the richer
  model starts at the REML log-likelihood of the simpler one instead of at
  `asreml`'s default values, which ignore the scale of the data.  Start
  the residual there too (`R.param = ` the simpler fit), and follow with
  `asrrefit()`.
* `asrrefit()` releases variance components that `asreml` has fixed on the
  boundary and refits until the REML log-likelihood is stable;
  `asrreduce()` then removes the components that stay there (keeping only
  the needed levels of `at()` terms).  Two fits of the same model that had
  stopped on different faces of the boundary then agree, and no arbitrary
  fixed values enter the predictions.  When releasing all the boundary
  parameters together does not improve the fit, `asrrefit()` releases each
  alone and keeps the best: an adaptive B-spline that had stopped with a
  smoothing parameter wrongly on the boundary then reaches the maximum.
  This costs one refit per boundary parameter, so it is done only when at
  most `maxalone` (default 10) are on the boundary.
  `asrreduce()` refits the reduced model once from the full fit's estimates,
  keeping its other boundary parameters fixed, and no longer calls
  `asrrefit()` (which could take hours on large models); it reports
  components that newly reach the boundary.  Its `free` argument is gone.
  `asrreduce()` also removes near-zero variances. asreml can leave a variance
  that is effectively zero constrained positive ("P") rather than on the
  boundary. For example, an adaptive B-spline for the mcycle data with
  14 knots had a variance of 6.7, z-ratio 0.03, among others of order 10^4.
  A conditional AIC then counts such a variance as an estimated parameter,
  which adds about 2 to the plug-in term D.
  - Variances with a z-ratio below `zero` (default 0.1) are removed with
    the boundary components, provided the REML log-likelihood changes by
    less than `ztol` (default 1e-3). Otherwise they are kept, with a warning.
  - `attr(, "near.zero")` lists the variances removed this way.
  - `zero = NULL` gives the previous behaviour.
* `predcoef()` finds the terms of the factor wherever it appears in a term
  name, so it also works with factor analytic forms such as
  `str(~ mbf(as):Gen + mbf(dummy):Gen, ~ rr(8, 2):id(Gen))`.
* `asrpev()` gives the estimated effects of any model terms and their joint
  prediction error variance from the coefficient matrix of the mixed model
  equations (`asreml.options(Cmatrix = TRUE)`, asreml 4.3 or later), by a
  sparse Cholesky factorisation.  Given the terms' bases at any values, it
  returns each genotype's curves there, or their coefficients on a basis
  as `predcoef()` does, with the full variance matrix: no `predict()`, no
  restriction to values in the data, and no limit on the dimension of the
  basis.
* `asrpev()` handles models with a `str()` term, whose effects asreml (4.2
  and 4.3) can label wrongly. Such a fit must also have
  `asreml.options(design = TRUE)`: the effects are then identified from
  the content of their design matrix columns, not from their labels, and the
  components of a `str()` term (for example `Gen`, `Gen:ds`) can be used in
  curves.
* `asrpredict()` works with asreml 4.3, which stores options in the fit
  (`denDF`, `wald`, ...) that `asreml.options()` does not accept; before,
  the fit's options were then silently not restored.
* Data set `grainfill`.

## Corrections

* `r1spline()` rewritten: the random regression variance model with a
  single linear component (intercept or slope), for when one of their
  variances is zero in an initial fit. It uses free loadings,
  G = lambda lambda' + sigma2_s diag(0, I), so it stays well defined when
  the common component hardly involves the linear term. Call it directly
  in `own()` on the basis without the intercept (`rrbasis(Ps)[, -2]`) or
  without the slope (`[, -3]`).
* `r4spline()` (the reduced rank model, through `rrspline()` with
  `order + 1` parameters) rewritten with free loadings in the same way:
  G = lambda lambda' + sigma2_s diag(0, 0, I), lambda = (k g11^{1/2},
  g11^{1/2}, sigma_1s / g11^{1/2}), so that a zero intercept or a zero slope
  variance is an ordinary point. The ridge that `asreml` needs is now
  relative, `ridge * (lambda_0^2 + lambda_1^2)` on the intercept and slope
  block only (default `ridge = 1e-6`, set with `ownfun()`), and its
  derivatives are included. `rrspline()` no longer has a branch for
  `r1spline()` (it did not work); the reduced rank model covers those cases,
  and `r1spline()` fits them exactly.
* `area.ncss()`: the area under an NCSS is now exact (it was too small).
* `ncss()`: the reduced rank form had interchanged curvature factors and
  a missing `G^{-1/2}`; equally spaced knots are formed exactly.
* `dncss()`: analytic derivatives, the same correction, and a fixed
  variance calculation; the dependency on Deriv is dropped.
* `Gstar()` and `adapncss()`: constants 1/3 and 1/6 of the adaptive NCSS
  penalty.
* `r2spline()`: the derivative with respect to `l21` was doubled.
* `r4spline()`: a small ridge makes the reduced rank matrix positive
  definite for `asreml`.
* Fixes to `ZBspline()`, `LeftRight()` and `adapncss()`.
* `rrarea()` uses the closed form `BsplineArea()`.

## Removed

* `ncssmax()` and `Bsplmax()`, which did not work; use `curvefeatures()`.
* The MET beta models for functional data analysis (`betadiag()`,
  `betacorgh()`, `betacorgv()`, `betafa()`) are held back for a later
  release with the functional data analysis vignette.

## Vignettes

* Basics, Adaptive splines and Random regression splines, each as HTML and
  PDF, precompiled so that they build without `asreml`.

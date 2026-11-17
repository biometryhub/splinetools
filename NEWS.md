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
* Data set `grainfill`.

## Corrections

* `r1spline()` rewritten: the random regression variance model with a
  single linear component (intercept or slope), for when one of their
  variances is zero in an initial fit. It uses free loadings,
  G = lambda lambda' + sigma2_s diag(0, I), so it stays well defined when
  the common component hardly involves the linear term. Call it directly
  in `own()`; `rrspline()` no longer dispatches to it (that branch did not
  work).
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

# splinetools

Tools for fitting spline models in [ASReml-R](https://vsni.co.uk/software/asreml-r)
as linear mixed models, and for summarising the fitted curves.

- **Spline bases**: B-splines, P-splines, natural cubic smoothing splines
  (NCSS), full and reduced rank, in the mixed model form used with `mbf`
  terms in `asreml`.
- **Adaptive splines**: B-splines, P-splines and NCSS with a smoothing
  parameter that varies over the range of the data.
- **Random regression splines**: variance models for `own()` in `asreml`,
  including the fully invariant random regression P-spline (`rrspline`),
  and tools for the curves, rates and areas of each level of a factor
  (`rrcurves`, `rrarea`, `predcoef`).
- **Curve summaries** for any fitted spline: values and derivatives with
  standard errors on any grid (`curvepredict`), areas (`curvearea`), all
  local maxima and minima (`curveextrema`), the maximum, maximum rate and
  their timing with intervals (`curvefeatures`), and calibration
  (`curvecalibrate`).
- **asreml helpers**: `ownfun()` passes extra arguments to `own()`
  variance functions; `asrpredict()` predicts with the options a model
  was fitted with; `splcheck()` checks `spl()` terms.

## Installation

```r
# install.packages("remotes")
remotes::install_github("biometryhub/splinetools", build_vignettes = TRUE)
```

`build_vignettes = TRUE` is needed for the vignettes (`install_github`
leaves them out by default). It needs the packages knitr, rmarkdown and
bookdown, and a LaTeX installation for the PDF versions; the vignettes
are precompiled, so ASReml-R is not needed to build them.

This also installs [lmmtools](https://github.com/biometryhub/lmmtools).
Fitting the models needs ASReml-R, which requires a licence from VSNi.
The package itself, and its vignettes, install without it.

## Vignettes

Each is available as HTML and PDF:

- **Basics**: penalised splines as mixed models, B-splines, P-splines and
  NCSS in `asreml`, with the motorcycle data.
- **Adaptive splines**: adaptive B-splines, P-splines and NCSS.
- **Random regression splines**: genotype curves for grain fill in wheat
  (data set `grainfill`), invariance of the models, areas under the
  curves and the maximum rate of grain fill. The methods are those of
  Verbyla and Rebetzke (2026).

```r
browseVignettes("splinetools")
```

The analysis code of each vignette is installed with the package, for
example `system.file("scripts", "rrsplines.R", package = "splinetools")`.

## Reference

Verbyla, A. P. and Rebetzke, G. J. (2026). Random regression splines for
modelling longitudinal data: an invariant formulation. In preparation.

## Author

Ari Verbyla, School of Agriculture, Food and Wine, Adelaide University.

## Acknowledgement

Parts of the code, tests and vignettes were developed with the assistance
of Claude (Anthropic), used through Claude Code. The author reviewed the
work and takes responsibility for the package.

# Estimate sample effects using a design matrix

This option uses a log-linear regression model to estimate effects of
sample covariates on the concentration. Concentrations can be influenced
by sampling-related external factors, for example the time between
sampling and shipping to the lab (age-of-sample effect), or different
sampling or storage methods.

## Usage

``` r
sample_effects_estimate_matrix(
  design_matrix,
  effect_prior_mu = 0,
  effect_prior_sigma = 1
)
```

## Arguments

- design_matrix:

  A design matrix with different covariates potentially influencing
  sample concentration. The matrix must have one row for each modeled
  day. See
  [`stats::model.matrix()`](https://rdrr.io/r/stats/model.matrix.html)
  for construction of design matrices.

- effect_prior_mu:

  Prior (mean) on the regression coefficients.

- effect_prior_sigma:

  Prior (standard deviation) on the regression coefficients.

## Value

A `model_component` object that describes this part of the model
specification. You can pass it to the corresponding module function
(e.g.
[`model_measurements()`](https://adrian-lison.github.io/EpiSewer/reference/model_measurements.md)
or
[`model_infections()`](https://adrian-lison.github.io/EpiSewer/reference/model_infections.md)),
which is in turn passed to
[`EpiSewer()`](https://adrian-lison.github.io/EpiSewer/reference/EpiSewer.md).

## Details

`EpiSewer` will fit a fixed-effects log-linear model, random effects are
currently not supported.

The priors of this component have the following functional form:

- regression coefficients: `Normal`

## See also

Other sample effect models:
[`sample_effects_estimate_weekday()`](https://adrian-lison.github.io/EpiSewer/reference/sample_effects_estimate_weekday.md),
[`sample_effects_none()`](https://adrian-lison.github.io/EpiSewer/reference/sample_effects_none.md)

# Estimate weekday sample effects

This option uses a log-linear regression model to estimate sample
weekday effects on the concentration. Concentrations can be influenced
by the time between sampling and shipping to the lab (age-of-sample
effect), and if shipment follows a weekly batch scheme, the sampling
weekday is a good proxy for the age at shipment.

## Usage

``` r
sample_effects_estimate_weekday(effect_prior_mu = 0, effect_prior_sigma = 1)
```

## Arguments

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

Effects are estimated for weekdays Monday - Saturday, with Sunday as the
baseline. `EpiSewer` will fit a fixed-effects log-linear model, random
effects are currently not supported.

The priors of this component have the following functional form:

- regression coefficients: `Normal`

## See also

Other sample effect models:
[`sample_effects_estimate_matrix()`](https://adrian-lison.github.io/EpiSewer/reference/sample_effects_estimate_matrix.md),
[`sample_effects_none()`](https://adrian-lison.github.io/EpiSewer/reference/sample_effects_none.md)

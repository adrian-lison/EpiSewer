# Specify the forecast horizon

This option specifies a fixed forecast horizon in days. EpiSewer will
produce concentration predictions and forecasts of all latent variables
such as Rt, infections and load until the end of the forecast horizon.

## Usage

``` r
horizon_assume(horizon)
```

## Arguments

- horizon:

  The forecast horizon in days. If 0, no forecasts are produced. Note
  that this functionality is intended for short-term forecasts.
  Projections over longer horizons can be highly inaccurate.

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

Forecasts account for the estimated variation of transmission dynamics
over time and therefore tend to become more uncertain at longer forecast
horizons. However, it is important to keep in mind that depending on the
Rt model used, EpiSewer will project the current transmission dynamics
to continue unchanged (when using
[`R_estimate_rw()`](https://adrian-lison.github.io/EpiSewer/reference/R_estimate_rw.md),
[`R_estimate_splines()`](https://adrian-lison.github.io/EpiSewer/reference/R_estimate_splines.md),
[`R_estimate_piecewise()`](https://adrian-lison.github.io/EpiSewer/reference/R_estimate_piecewise.md))
or according to a (dampened) linear trend (when using
[`R_estimate_ets()`](https://adrian-lison.github.io/EpiSewer/reference/R_estimate_ets.md)
and
[`R_estimate_changepoint_splines()`](https://adrian-lison.github.io/EpiSewer/reference/R_estimate_changepoint_splines.md)).
This assumption can be violated by various factors such as depletion of
susceptible individuals, changes in behavior, or public health
interventions.

# Dampen forecasts

This option dampens the forecast of Rt so that trends in transmission
will level off after some time. This prevents unrealistic extrapolation
of transmission dynamics.

## Usage

``` r
damping_assume(damping = 0.95)
```

## Arguments

- damping:

  The forecast damping parameter. A value of 1 means no damping, a value
  of 0 means flat forecast. The default is 0.8, which levels off after a
  horizon of approximately 2 weeks.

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

The applied damping is exponential, i.e. the trend is reduced by
`damping^1` on the first forecast day, by `damping^2` on the second
forecast day, and so on.

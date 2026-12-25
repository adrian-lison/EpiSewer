# Do not model sample effects

This option does not model effects of sample covariates on the
concentrations.

## Usage

``` r
sample_effects_none()
```

## Value

A `model_component` object that describes this part of the model
specification. You can pass it to the corresponding module function
(e.g.
[`model_measurements()`](https://adrian-lison.github.io/EpiSewer/reference/model_measurements.md)
or
[`model_infections()`](https://adrian-lison.github.io/EpiSewer/reference/model_infections.md)),
which is in turn passed to
[`EpiSewer()`](https://adrian-lison.github.io/EpiSewer/reference/EpiSewer.md).

## See also

Other sample effect models:
[`sample_effects_estimate_matrix()`](https://adrian-lison.github.io/EpiSewer/reference/sample_effects_estimate_matrix.md),
[`sample_effects_estimate_weekday()`](https://adrian-lison.github.io/EpiSewer/reference/sample_effects_estimate_weekday.md)

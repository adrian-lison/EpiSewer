# Do not model outliers

This option does not model outliers in sampled concentrations.

## Usage

``` r
outliers_none()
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

Other outlier models:
[`outliers_estimate()`](https://adrian-lison.github.io/EpiSewer/reference/outliers_estimate.md)

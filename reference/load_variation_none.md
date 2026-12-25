# Do not model individual-level load variation

This option assumes that there is no variation in the total load shed
per case, i.e. the individual shedding load is fixed to the average
shedding load.

## Usage

``` r
load_variation_none()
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

Other load variation models:
[`load_variation_estimate()`](https://adrian-lison.github.io/EpiSewer/reference/load_variation_estimate.md)

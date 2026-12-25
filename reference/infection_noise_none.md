# Do not model infection noise

This option does not model noise in the infection process and instead
implements a deterministic renewal model.

## Usage

``` r
infection_noise_none()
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

Other infection noise models:
[`infection_noise_estimate()`](https://adrian-lison.github.io/EpiSewer/reference/infection_noise_estimate.md)

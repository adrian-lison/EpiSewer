# Do not model a limit of detection

This option drops all zero measurements from the likelihood and does not
explicitly model a limit of detection.

## Usage

``` r
LOD_none()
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

## Details

Dropping zero measurements implicitly assumes that any level of
concentration can theoretically lead to a zero measurement. Since the
corresponding observations are dropped, this will discard information,
but not bias estimates.

## See also

Other LOD models:
[`LOD_assume()`](https://adrian-lison.github.io/EpiSewer/reference/LOD_assume.md),
[`LOD_estimate_dPCR()`](https://adrian-lison.github.io/EpiSewer/reference/LOD_estimate_dPCR.md)

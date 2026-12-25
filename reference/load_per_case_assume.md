# Assume the average load per case

This option assumes an average total shedding load per case. In the
`EpiSewer` model, this serves as a scaling factor describing how many
pathogen particles are shed by the average infected individual overall
and how much of this is detectable at the sampling site. This depends
both on biological factors as well as on the specific sewage system.

## Usage

``` r
load_per_case_assume(load_per_case = NULL)
```

## Arguments

- load_per_case:

  The assumed average total shedding load per case. Must have the same
  unit as the numerator of the concentration unit. For example, if
  concentration is measured in gc/mL (gc = gene copies), then
  `load_per_case` should also be in gc.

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

Helper for finding a suitable load per case assumption:
[`suggest_load_per_case()`](https://adrian-lison.github.io/EpiSewer/reference/suggest_load_per_case.md)

Other load per case functions:
[`load_per_case_calibrate()`](https://adrian-lison.github.io/EpiSewer/reference/load_per_case_calibrate.md)

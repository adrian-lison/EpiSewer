# Assume a constant wastewater flow

This option assumes a constant flow of wastewater at the sampling site.
Can be used as an approximation if no regular flow measurements are
available.

## Usage

``` r
flows_assume(flow_constant)
```

## Arguments

- flow_constant:

  Daily wastewater flow volume, assumed to be the same for all days.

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

The flow volume unit should be the same as for the concentration
measurements, e.g. if concentrations are measured in gc/mL, then the
flow should be in mL as well.

Note that when the flow is unknown and therefore some arbitrary value
(e.g. `flow_constant=1`) is assumed, this must also be accounted for in
the assumed `load_per_case`. For this purpose, the function
[`suggest_load_per_case()`](https://adrian-lison.github.io/EpiSewer/reference/suggest_load_per_case.md)
offers a `flow_constant` argument.

## See also

Other flow models:
[`flows_observe()`](https://adrian-lison.github.io/EpiSewer/reference/flows_observe.md)

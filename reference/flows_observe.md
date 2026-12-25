# Observe wastewater flows

This option accounts for daily wastewater flow volumes measured at the
sampling site. The flow can change due to rainfall or industrial
discharge, and directly influences pathogen concentrations in the
wastewater.

## Usage

``` r
flows_observe(flows = NULL, date_col = "date", flow_col = "flow")
```

## Arguments

- flows:

  A `data.frame` with each row representing one day. Must have at least
  a column with dates and a column with flow measurements.

- date_col:

  Name of the column containing the dates.

- flow_col:

  Name of the column containing the flows.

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

## See also

Other flow models:
[`flows_assume()`](https://adrian-lison.github.io/EpiSewer/reference/flows_assume.md)

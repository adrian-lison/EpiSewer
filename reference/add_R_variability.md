# Add change point model for the variability of Rt

Add change point model for the variability of Rt

## Usage

``` r
add_R_variability(
  length_R,
  h,
  length_seeding,
  partial_window,
  partial_generation,
  changepoint_dist,
  modeldata
)
```

## Arguments

- length_R:

  Length of the modeled Rt time series

- changepoint_dist:

  How many days should the change points be apart? If zero, no change
  points are modeled (fixed R variability).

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

The change points are placed going backwards from the end of the time
series, i.e. on the last day, then `changepoint_dist` days before that,
and so on. The distance between the first and second change point at the
start of the time series (partly falls into the seeding phase) varies
between half and double the `changepoint_dist`.

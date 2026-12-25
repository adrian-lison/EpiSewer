# Assume a generation time distribution

This option assumes a fixed generation time distribution for the renewal
model in `EpiSewer`.

## Usage

``` r
generation_dist_assume(generation_dist = NULL)
```

## Arguments

- generation_dist:

  A numeric vector representing a discrete generation time distribution,
  starting with the probability for a generation time of 1 day, 2 days,
  3 days, and so on (a generation time of 0 days is excluded).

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

The generation time distribution here refers to the intrinsic
distribution of the time between infection of a primary case and
infection of its secondary cases. It is disease-specific and typically
obtained from literature.

## See also

Helpers to discretize continuous probability distributions:
[`get_discrete_gamma()`](https://adrian-lison.github.io/EpiSewer/reference/get_discrete_gamma.md),
[`get_discrete_gamma_shifted()`](https://adrian-lison.github.io/EpiSewer/reference/get_discrete_gamma_shifted.md),
[`get_discrete_lognormal()`](https://adrian-lison.github.io/EpiSewer/reference/get_discrete_lognormal.md)

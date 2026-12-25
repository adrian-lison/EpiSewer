# Assume a shedding load distribution

This option assumes a fixed shedding load distribution for the shedding
model in `EpiSewer`.

## Usage

``` r
shedding_dist_assume(shedding_dist = NULL, shedding_reference = NULL)
```

## Arguments

- shedding_dist:

  A numeric vector representing a discrete shedding load distribution,
  with elements describing the share of load shed 0 days, 1 day, 2 days,
  and so on after the start of shedding.

- shedding_reference:

  Is the shedding load distribution relative to the day of `"infection"`
  or the day of `"symptom_onset"`? This is important because shedding
  load distributions provided in the literature are sometimes by days
  since infection and sometimes by days since symptom onset. If
  `shedding_reference="symptom_onset"`, EpiSewer also needs information
  about the incubation period distribution (see
  [`incubation_dist_assume()`](https://adrian-lison.github.io/EpiSewer/reference/incubation_dist_assume.md)).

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

Helpers to discretize continuous probability distributions:
[`get_discrete_gamma()`](https://adrian-lison.github.io/EpiSewer/reference/get_discrete_gamma.md),
[`get_discrete_lognormal()`](https://adrian-lison.github.io/EpiSewer/reference/get_discrete_lognormal.md)

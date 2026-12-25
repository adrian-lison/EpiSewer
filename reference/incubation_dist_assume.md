# Assume an incubation period distribution

This option assumes a fixed incubation period distribution for the
shedding model in `EpiSewer`.

## Usage

``` r
incubation_dist_assume(incubation_dist = NULL)
```

## Arguments

- incubation_dist:

  A numeric vector representing a discrete incubation period
  distribution, starting with the probability for an incubation period
  of 0 days, 1 day, 2 days, and so on.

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

The incubation period is the time between infection and symptom onset.
This assumption is used when `shedding_reference="symptom_onset"`, i.e.
to support shedding load distributions referenced by days since symptom
onset.

## See also

Helpers to discretize continuous probability distributions:
[`get_discrete_gamma()`](https://adrian-lison.github.io/EpiSewer/reference/get_discrete_gamma.md),
[`get_discrete_lognormal()`](https://adrian-lison.github.io/EpiSewer/reference/get_discrete_lognormal.md)

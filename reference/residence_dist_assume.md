# Assume a sewer residence time distribution

This option assumes a fixed residence time distribution for pathogen
particles. By default, `EpiSewer` assumes that particles arrive at the
sampling site within the day of shedding. However, for larger sewage
systems, particles may travel longer than a day depending on where and
when they were shed into the wastewater.

## Usage

``` r
residence_dist_assume(residence_dist = NULL)
```

## Arguments

- residence_dist:

  A numeric vector representing a discrete residence time distribution,
  with elements describing the share of load that takes 0 days, 1 day, 2
  days, and so on to arrive at the sampling site.

## Value

A `model_component` object that describes this part of the model
specification. You can pass it to the corresponding module function
(e.g.
[`model_measurements()`](https://adrian-lison.github.io/EpiSewer/reference/model_measurements.md)
or
[`model_infections()`](https://adrian-lison.github.io/EpiSewer/reference/model_infections.md)),
which is in turn passed to
[`EpiSewer()`](https://adrian-lison.github.io/EpiSewer/reference/EpiSewer.md).

## Examples

``` r
# Particles arrive within the same day
residence_dist_assume(residence_dist = c(1))
#> <EpiSewer model component> 
#> Helper: residence_dist_assume 
#> Slot: residence_dist 
#> Arguments:
#>    residence_dist = 1 

# Particles always arrive after one day
residence_dist_assume(residence_dist = c(0, 1))
#> <EpiSewer model component> 
#> Helper: residence_dist_assume 
#> Slot: residence_dist 
#> Arguments:
#>    residence_dist = 0, 1 

# 1/4 of particles only arrives after one day
residence_dist_assume(residence_dist = c(0.75, 0.25))
#> <EpiSewer model component> 
#> Helper: residence_dist_assume 
#> Slot: residence_dist 
#> Arguments:
#>    residence_dist = 0.75, 0.25 
```

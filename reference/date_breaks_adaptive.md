# Adaptive date breaks for result plots

Uses monthly breaks for short time ranges and switches to wider break
intervals (2, 3, 4, 6 months, or 1, 2, 5, 10 years) for longer time
ranges, such that the number of breaks stays readable.

## Usage

``` r
date_breaks_adaptive(max_breaks = 8)
```

## Arguments

- max_breaks:

  Maximum number of breaks to show.

## Value

A function that takes the axis limits and returns date breaks.

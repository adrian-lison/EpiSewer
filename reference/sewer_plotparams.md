# List parameters supported by prior-posterior visualization

Returns metadata for scalar model parameters whose prior distributions
can be visualized with
[`plot_prior_posterior()`](https://adrian-lison.github.io/EpiSewer/reference/plot_prior_posterior.md).

## Usage

``` r
sewer_plotparams(print = TRUE)
```

## Arguments

- print:

  If `TRUE`, return a Markdown-formatted list of supported parameters.
  Otherwise, return the parameter metadata as a data frame.

## Value

A data frame containing metadata for supported parameters, or a
character string when `print = TRUE`.

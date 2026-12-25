# Translate prior specifications for Stan

`prior_stan_data()` returns the numeric prior parameters that are passed
to Stan as `<param>_prior`. The parameters are concatenated in the order
in which they were specified, or combined into a matrix with one column
per parameter if the prior is vectorized. For an unused prior, the
placeholder is returned.

`prior_text()` returns a human-readable description of the prior, or
`NULL` for an unused prior.

`modeldata_prior_data()` and `modeldata_prior_text()` apply these
functions to all priors in the `.priors` section of modeldata and name
the results `<param>_prior` and `<param>_prior_text`, respectively.

## Usage

``` r
prior_stan_data(prior)

prior_text(prior)

modeldata_prior_data(priors)

modeldata_prior_text(priors)
```

## Arguments

- prior:

  A prior specification, as returned by
  [`set_prior()`](https://adrian-lison.github.io/EpiSewer/reference/set_prior.md)
  or
  [`set_prior_none()`](https://adrian-lison.github.io/EpiSewer/reference/set_prior_none.md).

- priors:

  The `.priors` section of modeldata.

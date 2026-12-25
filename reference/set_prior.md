# Define a prior in modeldata

Constructs the prior specification for the parameter `param`, which is
stored in the `.priors` section of modeldata (see
[`md_set_prior()`](https://adrian-lison.github.io/EpiSewer/reference/md_set.md)).
The specification is a list with the name of the parameter (`param`),
the name of the distribution (`dist`), and the parameters of the
distribution (`params`). When the job is created, the specification is
translated into the Stan data variable `<param>_prior` and a
human-readable description (see
[`prior_stan_data()`](https://adrian-lison.github.io/EpiSewer/reference/prior_stan_data.md)).

Usually, you specify the parameters of `dist` directly (e.g. `mu` and
`sigma` for a normal prior). For convenience, the following alternative
parameterizations are also supported and converted to `mu` and `sigma`:

- Normal prior via quantiles: use `dist = "normal"` with `two_sigma`, or
  with `q5` and `q95` (see
  [`set_prior_normal()`](https://adrian-lison.github.io/EpiSewer/reference/set_prior_normal.md)).

- Truncated normal prior via quantiles: use `dist = "truncated normal"`
  with `two_sigma`, or with `q5` and `q95` (see
  [`set_prior_trunc_normal()`](https://adrian-lison.github.io/EpiSewer/reference/set_prior_trunc_normal.md)).

- Normal prior on the log scale: use `dist = "normal"` with any of
  `unit_median`, `unit_q5`, `unit_q95` and `unit_factor` (see
  [`set_prior_normal_log()`](https://adrian-lison.github.io/EpiSewer/reference/set_prior_normal_log.md)).

## Usage

``` r
set_prior(param, dist = "normal", ..., vectorized = FALSE)
```

## Arguments

- param:

  Name of the parameter for which the prior is defined.

- dist:

  Name of the prior distribution.

- ...:

  Named prior parameters. Stan reads them by position, so they must be
  given in the order expected by the Stan model.

- vectorized:

  If `TRUE`, the parameter has several components (e.g. the components
  of a mixture), and each prior parameter is a vector with one element
  per component. The prior is then passed to Stan as a matrix with one
  row per component and one column per prior parameter, even if there is
  only one component.

## Value

Prior specification for modeldata.

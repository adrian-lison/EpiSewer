# Get the prior or init of a parameter from modeldata

These functions are shortcuts for
[`md_get()`](https://adrian-lison.github.io/EpiSewer/reference/md_get.md)
that read priors and inits by parameter name:

- `md_get_prior("R_intercept")` returns the numeric prior parameters of
  `R_intercept` as passed to Stan (e.g. `c(mu, sigma)`). For an unused
  prior (see
  [`md_set_prior_none()`](https://adrian-lison.github.io/EpiSewer/reference/md_set.md)),
  the placeholder is returned. With `spec = TRUE`, the prior
  specification stored in `.priors` is returned instead (see
  [`set_prior()`](https://adrian-lison.github.io/EpiSewer/reference/set_prior.md)).

- `md_get_init("R_intercept")` returns the init value of `R_intercept`.

## Usage

``` r
md_get_prior(
  param,
  ...,
  spec = FALSE,
  default,
  modeldata = md_caller_modeldata(parent.frame())
)

md_get_init(
  param,
  ...,
  default,
  modeldata = md_caller_modeldata(parent.frame())
)
```

## Arguments

- param:

  Name of the parameter, without the `_prior` suffix or the `.init$`
  prefix.

- ...:

  Not used. This forces `default` and `modeldata` to be passed by name,
  so that a modeldata passed by position cannot be mistaken for a
  default.

- spec:

  If `TRUE`, `md_get_prior()` returns the prior specification instead of
  the numeric prior parameters.

- default:

  Value returned if the variable is neither present nor derivable. If
  `default` is missing, this raises an error.

- modeldata:

  Modeldata environment. If omitted, it is looked up in the calling
  environment (see
  [`md_caller_modeldata()`](https://adrian-lison.github.io/EpiSewer/reference/md_caller_modeldata.md)).

## Value

The prior parameters, the prior specification, or the init value.

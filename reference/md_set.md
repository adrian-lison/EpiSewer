# Set a modeldata variable

These functions write to the modeldata and are the counterparts of
[`md_get()`](https://adrian-lison.github.io/EpiSewer/reference/md_get.md)
and friends:

- `md_set("outliers", TRUE)` sets a top-level (Stan data) variable.

- `md_set_metainfo("length_I", 20)` sets `.metainfo$length_I`.

- `md_set_init("epsilon", 0)` sets the init value `.init$epsilon`.

- `md_set_init_none("epsilon")` marks a parameter that is not sampled in
  the current model specification, e.g. because it is not used or fixed
  by its prior. Stan then receives an init with length zero, or the
  `placeholder` if the Stan model declares the parameter with a minimum
  size.

- `md_set_prior("epsilon", dist = "gev", mu = 0, sigma = 1, xi = 4)`
  sets `.priors$epsilon` to the prior specification built by
  [`set_prior()`](https://adrian-lison.github.io/EpiSewer/reference/set_prior.md).
  See there for alternative parameterizations (e.g. via quantiles) and
  for vectorized priors. The prior is passed to Stan as `epsilon_prior`.

- `md_set_prior_none("eta")` marks the prior of a parameter that is not
  used in the current model specification. Stan then receives
  `eta_prior` with length zero, or the `placeholder` if the Stan model
  declares the prior with a fixed length.

Stan data variables ending in `_prior` cannot be set with `md_set()`,
because all priors are kept in the `.priors` section.

For the staging area and for checks, use
[`md_set_staging()`](https://adrian-lison.github.io/EpiSewer/reference/md_set_staging.md)
and
[`md_set_check()`](https://adrian-lison.github.io/EpiSewer/reference/md_set_check.md).

## Usage

``` r
md_set(path, value, ..., modeldata = md_caller_modeldata(parent.frame()))

md_set_metainfo(
  name,
  value,
  ...,
  modeldata = md_caller_modeldata(parent.frame())
)

md_set_init(param, value, ..., modeldata = md_caller_modeldata(parent.frame()))

md_set_init_none(
  param,
  ...,
  placeholder = numeric(0),
  modeldata = md_caller_modeldata(parent.frame())
)

md_set_prior(
  param,
  dist = "normal",
  ...,
  modeldata = md_caller_modeldata(parent.frame())
)

md_set_prior_none(
  param,
  ...,
  placeholder = numeric(0),
  modeldata = md_caller_modeldata(parent.frame())
)
```

## Arguments

- path:

  A `$`-separated variable path, e.g. `"T"` or `".metainfo$length_I"`.

- value:

  The value to set.

- ...:

  For `md_set_prior()`, the named prior parameters (see
  [`set_prior()`](https://adrian-lison.github.io/EpiSewer/reference/set_prior.md)).
  For the other functions, `...` is not used and forces `modeldata` to
  be passed by name.

- modeldata:

  Modeldata environment. If omitted, it is looked up in the calling
  environment (see
  [`md_caller_modeldata()`](https://adrian-lison.github.io/EpiSewer/reference/md_caller_modeldata.md)).
  If supplied, it must be passed by name.

- name:

  Name of the metainfo variable, e.g. `"length_I"`.

- param:

  Name of the parameter, without the `_prior` suffix or the `.init$`
  prefix.

- placeholder:

  The value passed to Stan for an unused prior or for the init of a
  parameter that is not sampled.

- dist:

  Name of the prior distribution (see
  [`set_prior()`](https://adrian-lison.github.io/EpiSewer/reference/set_prior.md)).

## Value

The modeldata, invisibly.

## Details

During compilation, the modeldata is an environment that is modified in
place, so you do not need to reassign the result. The functions also
work on a plain modeldata list passed via `modeldata`, in which case
only the returned copy is modified (as usual in R).

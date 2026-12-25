# Find the modeldata environment of the calling component

This function provides the default for the `modeldata` argument of
[`md_get()`](https://adrian-lison.github.io/EpiSewer/reference/md_get.md)
and friends, which allows you to write `md_get("T")` instead of
`md_get("T", modeldata = modeldata)` in a component body. It looks up a
variable named `modeldata` in `env` and its enclosing environments (i.e.
lexically), which in a component body finds the `modeldata` argument of
the component function. This also works from within closures defined in
the body (e.g. `sapply(x, function(i) ...)`).

## Usage

``` r
md_caller_modeldata(env)
```

## Arguments

- env:

  The environment from which to start the lookup, i.e. the environment
  that called
  [`md_get()`](https://adrian-lison.github.io/EpiSewer/reference/md_get.md).

## Value

The modeldata environment.

## Details

The lookup avoids several pitfalls of implicit arguments:

- Global environment: the search stops at the package namespace, so a
  `modeldata` object in the user's global environment is never used.

- Wrong object: the object found must be a compile-time modeldata
  environment (class `modeldata_env`). If it is a compiled modeldata
  list or an unrelated object of the same name, an error is thrown.

- Other argument names: functions that receive the modeldata under a
  different name, such as derivations and checks (which use `md`), must
  pass it explicitly.

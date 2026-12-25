# Retrieve user data or assumptions for a component

Users can supply inputs either directly to a component helper or
centrally via
[`sewer_data()`](https://adrian-lison.github.io/EpiSewer/reference/sewer_data.md)
(for `md_get_data()`) and
[`sewer_assumptions()`](https://adrian-lison.github.io/EpiSewer/reference/sewer_assumptions.md)
(for `md_get_assumptions()`). These functions return the input passed
directly to the helper if available, and the central input otherwise. If
both are supplied with different values, an error is thrown. For
assumptions that have a default in
[`sewer_assumptions()`](https://adrian-lison.github.io/EpiSewer/reference/sewer_assumptions.md),
this conflict check is only applied when the user supplied the
assumption explicitly, because the default would otherwise conflict with
every direct input that differs from it.

## Usage

``` r
md_get_data(
  slot,
  arg,
  ...,
  central = arg,
  modeldata = md_caller_modeldata(parent.frame())
)

md_get_assumptions(
  slot,
  arg,
  ...,
  central = arg,
  modeldata = md_caller_modeldata(parent.frame())
)
```

## Arguments

- slot:

  The component slot requesting the input.

- arg:

  Name of the helper argument holding the direct input.

- ...:

  Not used. This forces `central` and `modeldata` to be passed by name.

- central:

  Name of the input in the central data or assumptions list. Defaults to
  `arg`.

- modeldata:

  Modeldata environment. If omitted, it is looked up in the calling
  environment (see
  [`md_caller_modeldata()`](https://adrian-lison.github.io/EpiSewer/reference/md_caller_modeldata.md)).

## Value

The input value, or `NULL` if it was not supplied anywhere.

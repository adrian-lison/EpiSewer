# Shared implementation of [`md_get_data()`](https://adrian-lison.github.io/EpiSewer/reference/md_get_input.md) and [`md_get_assumptions()`](https://adrian-lison.github.io/EpiSewer/reference/md_get_input.md)

Shared implementation of
[`md_get_data()`](https://adrian-lison.github.io/EpiSewer/reference/md_get_input.md)
and
[`md_get_assumptions()`](https://adrian-lison.github.io/EpiSewer/reference/md_get_input.md)

## Usage

``` r
take_input(
  slot,
  arg,
  central = arg,
  type = c("data", "assumptions"),
  modeldata
)
```

## Arguments

- slot:

  The component slot requesting the input.

- arg:

  Name of the helper argument holding the direct input.

- central:

  Name of the input in the central data or assumptions list. Defaults to
  `arg`.

- type:

  One of `"data"` or `"assumptions"`.

- modeldata:

  Modeldata environment.

## Value

The input value, or `NULL` if it was not supplied anywhere.

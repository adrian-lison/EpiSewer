# Create a derivation unit

Create a derivation unit

## Usage

``` r
md_derive(provides, requires, fn)
```

## Arguments

- provides:

  Character vector of `$`-paths provided by this unit.

- requires:

  Character vector of `$`-paths needed by this unit, which are resolved
  recursively via
  [`md_get()`](https://adrian-lison.github.io/EpiSewer/reference/md_get.md)
  before the unit runs. Arguments of model components (available via
  [`md_spec()`](https://adrian-lison.github.io/EpiSewer/reference/md_spec.md))
  can always be used and do not have to be declared.

- fn:

  A `function(md)` that returns a named list with one element per path
  in `provides`. Apart from cli messages, which are shown only once
  because results are memoized, the function should have no side
  effects.

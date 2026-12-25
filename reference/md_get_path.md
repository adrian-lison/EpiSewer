# Get a (possibly nested) modeldata variable by `$`-path

Get a (possibly nested) modeldata variable by `$`-path

## Usage

``` r
md_get_path(md, path)
```

## Arguments

- md:

  Modeldata, either the environment used during compilation or a plain
  list.

- path:

  A `$`-separated path, e.g. `"T"` or `".metainfo$length_I"`.

## Value

The value, or `NULL` if any level of the path is absent.

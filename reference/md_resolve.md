# Resolve a modeldata variable via its registered derivation

This is the internal resolution step of
[`md_get()`](https://adrian-lison.github.io/EpiSewer/reference/md_get.md).
If the variable is already present, it is returned directly. Otherwise,
its derivation is resolved recursively, and an error is thrown if no
derivation is registered for the variable.

## Usage

``` r
md_resolve(md, path)
```

## Arguments

- md:

  Modeldata environment.

- path:

  A `$`-separated variable path, e.g. `"T"` or `".metainfo$length_I"`.

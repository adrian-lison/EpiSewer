# Create a fresh compile-time modeldata environment

The environment has
[`emptyenv()`](https://rdrr.io/r/base/environment.html) as its parent.
Any accidental use of `with(modeldata, ...)`-style scoping therefore
fails immediately, rather than silently resolving symbols in another
environment.

## Usage

``` r
md_new()
```

# Define an unused prior in modeldata

Some parameters of the Stan model are not used in every model
specification. Their prior is still passed to Stan, but with length zero
(`numeric(0)`), or with a fixed placeholder if the Stan model declares
the prior with a fixed length.

## Usage

``` r
set_prior_none(param, placeholder = numeric(0))
```

## Arguments

- param:

  Name of the parameter.

- placeholder:

  The value passed to Stan as `<param>_prior`.

## Value

Prior specification for modeldata, with `dist = "none"`.

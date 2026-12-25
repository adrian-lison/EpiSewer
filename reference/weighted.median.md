# Compute a weighted median of values

Compute a weighted median of values

## Usage

``` r
weighted.median(x, w)
```

## Arguments

- x:

  A vector with values to be aggregated

- w:

  Weights for each entry

## Value

Weighted median of the values in x

## Details

Returns the smallest value at which the cumulative share of the weights
reaches 0.5 (the lower weighted median).

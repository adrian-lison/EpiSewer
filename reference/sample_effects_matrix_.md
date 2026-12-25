# Add a sample effects design matrix to modeldata

This internal helper is shared by
[`sample_effects_estimate_matrix()`](https://adrian-lison.github.io/EpiSewer/reference/sample_effects_estimate_matrix.md)
and
[`sample_effects_estimate_weekday()`](https://adrian-lison.github.io/EpiSewer/reference/sample_effects_estimate_weekday.md).

## Usage

``` r
sample_effects_matrix_(
  design_matrix,
  effect_prior_mu,
  effect_prior_sigma,
  modeldata
)
```

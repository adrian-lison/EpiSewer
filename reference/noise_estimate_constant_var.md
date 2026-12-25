# Estimate measurement noise with constant variance

This option estimates the unexplained variation in wastewater
measurements using a constant variance model. This is usually a
misspecification and is only supported for comparison purposes.

For a constant coefficient of variation model, see
[`noise_estimate()`](https://adrian-lison.github.io/EpiSewer/reference/noise_estimate.md),
and for a non-constant coefficient of variation model, see
[`noise_estimate_dPCR()`](https://adrian-lison.github.io/EpiSewer/reference/noise_estimate_dPCR.md).

If multiple measurements (replicates) per sample are provided,
`EpiSewer` can also explicitly model variation before the replication
stage.

## Usage

``` r
noise_estimate_constant_var(
  replicates = FALSE,
  distribution = "gamma",
  cv_prior_mu = 0,
  cv_prior_sigma = 1,
  pre_replicate_cv_prior_mu = 0,
  pre_replicate_cv_prior_sigma = 1,
  warn = TRUE
)
```

## Arguments

- replicates:

  Should replicates be used to explicitly model variation before the
  replication stage?

- distribution:

  Parametric distribution for measurement noise. Currently supported are
  "gamma" (default and recommended), "log-normal", "truncated normal",
  and "normal". The "truncated normal" and "normal" options are not
  recommended for use in practice.

- cv_prior_mu:

  Prior (mean) on the coefficient of variation of concentration
  measurements. Note that when `replicates=TRUE`, this is only the CV
  after the replication stage (see details for more explanation).

- cv_prior_sigma:

  Prior (standard deviation) on the coefficient of variation of
  concentration measurements.

- pre_replicate_cv_prior_mu:

  Prior (mean) on the coefficient of variation of concentrations
  *before* the replication stage.

- pre_replicate_cv_prior_sigma:

  Prior (standard deviation) on the coefficient of variation of
  concentrations *before* the replication stage.

- warn:

  If `TRUE` (default), a warning is shown that constant variance
  modeling is not recommended. Set to `FALSE` to suppress this warning.

## Value

A `model_component` object that describes this part of the model
specification. You can pass it to the corresponding module function
(e.g.
[`model_measurements()`](https://adrian-lison.github.io/EpiSewer/reference/model_measurements.md)
or
[`model_infections()`](https://adrian-lison.github.io/EpiSewer/reference/model_infections.md)),
which is in turn passed to
[`EpiSewer()`](https://adrian-lison.github.io/EpiSewer/reference/EpiSewer.md).

## Details

Note that although this model keeps the variance constant, the prior for
the measurement noise is still in terms of the (average) coefficient of
variation (CV). This makes prior specification easier since the CV is
unitless.

The priors of this component have the following functional form:

- coefficient of variation of concentration measurements:
  `Truncated normal`

- coefficient of variation of concentration before the replication
  stage: `Truncated normal`

## See also

Other noise models:
[`noise_estimate()`](https://adrian-lison.github.io/EpiSewer/reference/noise_estimate.md),
[`noise_estimate_dPCR()`](https://adrian-lison.github.io/EpiSewer/reference/noise_estimate_dPCR.md),
[`noise_estimate_dPCR_params()`](https://adrian-lison.github.io/EpiSewer/reference/noise_estimate_dPCR_params.md)

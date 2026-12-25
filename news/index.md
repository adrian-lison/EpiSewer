# Changelog

## EpiSewer 0.1.0

This version improves the modeling of digital PCR (dPCR) measurements,
adds a Docker backend for model fitting, and fixes several bugs,
including one that affected growth rate estimates.

### Breaking changes

See
[`vignette("what-has-changed")`](https://adrian-lison.github.io/EpiSewer/articles/what-has-changed.md)
for examples of how to update your code.

- The `distribution` argument of
  [`concentrations_observe()`](https://adrian-lison.github.io/EpiSewer/reference/concentrations_observe.md)
  has been moved to the noise component. To use a distribution other
  than the default `"gamma"`, specify it in
  [`noise_estimate()`](https://adrian-lison.github.io/EpiSewer/reference/noise_estimate.md)
  or
  [`noise_estimate_constant_var()`](https://adrian-lison.github.io/EpiSewer/reference/noise_estimate_constant_var.md).
  The dPCR noise models select a suitable distribution automatically
  ([\#66](https://github.com/adrian-lison/EpiSewer/issues/66)).
- [`noise_estimate_dPCR()`](https://adrian-lison.github.io/EpiSewer/reference/noise_estimate_dPCR.md)
  now assumes fixed assay parameters, which are specified via
  `max_partitions`, `partition_loss_mean`, and `volume_scaled`. The
  previous prior arguments (`total_partitions_prior_*`,
  `partition_variation_prior_*`, `volume_scaled_prior_*`) and
  `use_taylor_approx` have been removed. To estimate the assay
  parameters as before, use the new
  [`noise_estimate_dPCR_params()`](https://adrian-lison.github.io/EpiSewer/reference/noise_estimate_dPCR_params.md)
  ([\#66](https://github.com/adrian-lison/EpiSewer/issues/66)).
- Outliers are now modeled by default via
  [`outliers_estimate()`](https://adrian-lison.github.io/EpiSewer/reference/outliers_estimate.md),
  which makes model fitting more robust. To restore the previous
  behavior, use `model_sampling(outliers = outliers_none())`
  ([\#65](https://github.com/adrian-lison/EpiSewer/issues/65)).
- The default magnitude priors of
  [`R_estimate_gp()`](https://adrian-lison.github.io/EpiSewer/reference/R_estimate_gp.md)
  are now smaller, following a bug fix in the Gaussian process (see
  below). If you use custom magnitude priors, we recommend checking
  whether they are still suitable
  ([\#67](https://github.com/adrian-lison/EpiSewer/issues/67)).
- Modeling functions no longer have a `modeldata` argument, and
  `modeldata_init()` has been removed. They now return a
  `model_component` object, which is only evaluated when all modules are
  combined in
  [`EpiSewer()`](https://adrian-lison.github.io/EpiSewer/reference/EpiSewer.md).
  This only affects code that used `modeldata` directly, e.g. custom
  modeling functions
  ([\#85](https://github.com/adrian-lison/EpiSewer/issues/85)).
- The `profile` argument of
  [`model_stan_opts()`](https://adrian-lison.github.io/EpiSewer/reference/model_stan_opts.md)
  and
  [`get_stan_model()`](https://adrian-lison.github.io/EpiSewer/reference/get_stan_model.md)
  has been removed, as `profile = FALSE` always failed
  ([\#99](https://github.com/adrian-lison/EpiSewer/issues/99)).

### Model

- New
  [`concentrations_observe_partitions()`](https://adrian-lison.github.io/EpiSewer/reference/concentrations_observe_partitions.md)
  to fit the model directly to counts of positive partitions from dPCR
  using a binomial likelihood
  ([\#66](https://github.com/adrian-lison/EpiSewer/issues/66)).
- New
  [`noise_estimate_dPCR_params()`](https://adrian-lison.github.io/EpiSewer/reference/noise_estimate_dPCR_params.md)
  to estimate uncertain dPCR assay parameters jointly with the other
  model parameters. Priors are specified via lower and upper values, and
  a maximum partition loss can be provided to account for quality
  control in the lab
  ([\#66](https://github.com/adrian-lison/EpiSewer/issues/66)).
- The dPCR noise models now describe the number of valid partitions via
  a maximum number of partitions and a relative partition loss.
  [`noise_estimate_dPCR_params()`](https://adrian-lison.github.io/EpiSewer/reference/noise_estimate_dPCR_params.md)
  also accounts for variation in the partition loss between PCR runs
  ([\#66](https://github.com/adrian-lison/EpiSewer/issues/66)).

### Model fitting

- New Docker backend for users who cannot install CmdStan. The image
  with the precompiled model can be downloaded via
  [`sewer_pull_docker()`](https://adrian-lison.github.io/EpiSewer/reference/sewer_pull_docker.md)
  and is used when specifying `model_stan_opts(use_docker = TRUE)`. See
  [`vignette("docker-backend")`](https://adrian-lison.github.io/EpiSewer/articles/docker-backend.md)
  for details
  ([\#68](https://github.com/adrian-lison/EpiSewer/issues/68),
  [\#69](https://github.com/adrian-lison/EpiSewer/issues/69),
  [\#74](https://github.com/adrian-lison/EpiSewer/issues/74),
  [\#84](https://github.com/adrian-lison/EpiSewer/issues/84)).
- The initial values selected from pathfinder are now reproducible when
  a `seed` is provided to the sampler
  ([\#93](https://github.com/adrian-lison/EpiSewer/issues/93)).
- `EpiSewer` is now compatible with `cmdstanr` 1.0.0 and recent versions
  of `data.table`
  ([\#87](https://github.com/adrian-lison/EpiSewer/issues/87),
  [\#93](https://github.com/adrian-lison/EpiSewer/issues/93)).

### User interface and plotting

- Result plots now adapt the date axis to the length of the time period,
  which improves readability for long time series
  ([\#86](https://github.com/adrian-lison/EpiSewer/issues/86)).
- [`plot_sample_effects()`](https://adrian-lison.github.io/EpiSewer/reference/plot_sample_effects.md)
  now has an `intervals` argument, and
  [`plot_prior_posterior()`](https://adrian-lison.github.io/EpiSewer/reference/plot_prior_posterior.md)
  supports uniform priors
  ([\#92](https://github.com/adrian-lison/EpiSewer/issues/92)).
- If the results of a fitted model cannot be summarized, `EpiSewer` now
  shows a warning, and the plotting functions return an informative
  error ([\#87](https://github.com/adrian-lison/EpiSewer/issues/87)).

### Bug fixes

- Growth rates and doubling times are now computed using infections
  weighted by the generation time distribution. Previously, the weights
  were ignored and the delay correction was one day too long, such that
  the estimated growth rate was delayed by about 2 to 4 days in
  synthetic examples. **Growth rates and doubling times from earlier
  versions should be re-estimated**
  ([\#99](https://github.com/adrian-lison/EpiSewer/issues/99)).
- [`suggest_load_per_case()`](https://adrian-lison.github.io/EpiSewer/reference/suggest_load_per_case.md)
  now shifts concentrations by days. Previously, they were shifted by
  rows, which gave wrong results if samples were not taken daily. This
  also affects
  [`load_per_case_calibrate()`](https://adrian-lison.github.io/EpiSewer/reference/load_per_case_calibrate.md)
  when used with case data
  ([\#99](https://github.com/adrian-lison/EpiSewer/issues/99)).
- Fixed the non-centered noise in the Gaussian process of
  [`R_estimate_gp()`](https://adrian-lison.github.io/EpiSewer/reference/R_estimate_gp.md),
  which was restricted to positive values. The effect on the smoothing
  prior was limited, except that its magnitude was inflated
  ([\#67](https://github.com/adrian-lison/EpiSewer/issues/67)).
- Fixed an error when combining
  [`outliers_estimate()`](https://adrian-lison.github.io/EpiSewer/reference/outliers_estimate.md)
  with a residence time distribution
  ([\#65](https://github.com/adrian-lison/EpiSewer/issues/65)).
- Printing a result now reports low E-BFMI values, which were previously
  never shown
  ([\#99](https://github.com/adrian-lison/EpiSewer/issues/99)).
- Distributions that do not sum to 1 are now normalized with a warning,
  as intended. Previously, they led to an error
  ([\#92](https://github.com/adrian-lison/EpiSewer/issues/92)).
- Fixed
  [`mark_outlier_spikes_median()`](https://adrian-lison.github.io/EpiSewer/reference/mark_outlier_spikes_median.md),
  where the lag of the window for the expected noise could be ignored
  ([\#92](https://github.com/adrian-lison/EpiSewer/issues/92)).

### Documentation and data

- New vignettes
  [`vignette("cmdstan-installation")`](https://adrian-lison.github.io/EpiSewer/articles/cmdstan-installation.md)
  and
  [`vignette("docker-backend")`](https://adrian-lison.github.io/EpiSewer/articles/docker-backend.md)
  on setting up the backend for model fitting
  ([\#69](https://github.com/adrian-lison/EpiSewer/issues/69),
  [\#74](https://github.com/adrian-lison/EpiSewer/issues/74)).
- The README is now also available as a Jupyter notebook, which can for
  example be run in Google Colab
  ([\#91](https://github.com/adrian-lison/EpiSewer/issues/91)).
- Added a fitted example model for SARS-CoV-2 in Zurich
  (`ww_result_SARS_CoV_2_Zurich`), and added the number of positive
  droplets to the influenza example data
  ([\#66](https://github.com/adrian-lison/EpiSewer/issues/66),
  [\#71](https://github.com/adrian-lison/EpiSewer/issues/71)).

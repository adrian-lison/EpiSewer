# EpiSewer (development version)

## Bug fixes

- `plot_R()` now uses a plain text axis label, such that the plot can be converted with `plotly::ggplotly()` in R versions before 4.5. As a result, the label is shown as "Rt" without a subscript. To restore the subscript, add `ylab(expression(R[t]))` to the plot.
- Models that are not listed in `model_levels` no longer affect the axis limits, colors, legend and input checks of result plots, and `plot_concentration()` no longer shows their measurements. If some or all of the models cannot be found, a warning or error is shown.
- `plot_R()` and `plot_infections()` with `draws = TRUE` now connect the forecast to the estimate for each model when comparing models with different estimation end dates.
- `plot_R()` and `plot_infections()` with `draws = TRUE` now limit the y-axis in a similar way as when showing credible intervals. Previously, no limits were applied, such that extreme draws could stretch the axis. If fewer than 20 draws are shown for a model, the axis is extended to show them completely.
- All result plots now have the same margin of half a day after the last date, such that observations on the last date are visible. Previously, `plot_concentration()` showed an additional day, which can be added back using `date_margin_right = 1`, and the other plots had no margin. Moreover, `plot_concentration()` now shows measurements after the forecast horizon (or after the estimation period if `forecast = FALSE`) only if `date_margin_right` is specified.
- `plot_doubling_time()` now accounts for `date_margin_left` and `date_margin_right`, which were previously ignored.
- `plot_concentration()` now supports measurements with dates of type `POSIXct`. Previously, observations were missing from the plot or the plot failed.
- `plot_concentration()` now shows marked outliers on top of the other observations. Previously, outliers were covered if results were provided.
- `plot_concentration()` no longer uses measurements before the plotted period, which could stretch the y-axis. To show earlier measurements, use `date_margin_left`.
- `plot_concentration()` with `normalized = TRUE` no longer fails if flows but no measurements are provided.
- `plot_R()` and `plot_infections()` with `draws = TRUE` no longer show an empty plot if only a single draw is available.
- `plot_R()` and `plot_infections()` now return an error if `color_by_chain = TRUE` is combined with a `base_model`. Previously, all draws were plotted twice.
- `plot_R()` and `plot_infections()` with `draws = TRUE` no longer join draws of different models if the model names start with digits (or if more than 10 unnamed results are provided).
- `plot_concentration()` now ignores flows with missing dates, and ignores `facet_models` if only measurements are plotted. Previously, both led to an error.

# EpiSewer 0.1.0

This version improves the modeling of digital PCR (dPCR) measurements, adds a Docker backend for model fitting, and fixes several bugs, including one that affected growth rate estimates.

## Breaking changes

See `vignette("what-has-changed")` for examples of how to update your code.

- The `distribution` argument of `concentrations_observe()` has been moved to the noise component. To use a distribution other than the default `"gamma"`, specify it in `noise_estimate()` or `noise_estimate_constant_var()`. The dPCR noise models select a suitable distribution automatically (#66).
- `noise_estimate_dPCR()` now assumes fixed assay parameters, which are specified via `max_partitions`, `partition_loss_mean`, and `volume_scaled`. The previous prior arguments (`total_partitions_prior_*`, `partition_variation_prior_*`, `volume_scaled_prior_*`) and `use_taylor_approx` have been removed. To estimate the assay parameters as before, use the new `noise_estimate_dPCR_params()` (#66).
- Outliers are now modeled by default via `outliers_estimate()`, which makes model fitting more robust. To restore the previous behavior, use `model_sampling(outliers = outliers_none())` (#65).
- The default magnitude priors of `R_estimate_gp()` are now smaller, following a bug fix in the Gaussian process (see below). If you use custom magnitude priors, we recommend checking whether they are still suitable (#67).
- Modeling functions no longer have a `modeldata` argument, and `modeldata_init()` has been removed. They now return a `model_component` object, which is only evaluated when all modules are combined in `EpiSewer()`. This only affects code that used `modeldata` directly, e.g. custom modeling functions (#85).
- The `profile` argument of `model_stan_opts()` and `get_stan_model()` has been removed, as `profile = FALSE` always failed (#99).

## Model

- New `concentrations_observe_partitions()` to fit the model directly to counts of positive partitions from dPCR using a binomial likelihood (#66).
- New `noise_estimate_dPCR_params()` to estimate uncertain dPCR assay parameters jointly with the other model parameters. Priors are specified via lower and upper values, and a maximum partition loss can be provided to account for quality control in the lab (#66).
- The dPCR noise models now describe the number of valid partitions via a maximum number of partitions and a relative partition loss. `noise_estimate_dPCR_params()` also accounts for variation in the partition loss between PCR runs (#66).

## Model fitting

- New Docker backend for users who cannot install CmdStan. The image with the precompiled model can be downloaded via `sewer_pull_docker()` and is used when specifying `model_stan_opts(use_docker = TRUE)`. See `vignette("docker-backend")` for details (#68, #69, #74, #84).
- The initial values selected from pathfinder are now reproducible when a `seed` is provided to the sampler (#93).
- `EpiSewer` is now compatible with `cmdstanr` 1.0.0 and recent versions of `data.table` (#87, #93).

## User interface and plotting

- Result plots now adapt the date axis to the length of the time period, which improves readability for long time series (#86).
- `plot_sample_effects()` now has an `intervals` argument, and `plot_prior_posterior()` supports uniform priors (#92).
- If the results of a fitted model cannot be summarized, `EpiSewer` now shows a warning, and the plotting functions return an informative error (#87).

## Bug fixes

- Growth rates and doubling times are now computed using infections weighted by the generation time distribution. Previously, the weights were ignored and the delay correction was one day too long, such that the estimated growth rate was delayed by about 2 to 4 days in synthetic examples. **Growth rates and doubling times from earlier versions should be re-estimated** (#99).
- `suggest_load_per_case()` now shifts concentrations by days. Previously, they were shifted by rows, which gave wrong results if samples were not taken daily. This also affects `load_per_case_calibrate()` when used with case data (#99).
- Fixed the non-centered noise in the Gaussian process of `R_estimate_gp()`, which was restricted to positive values. The effect on the smoothing prior was limited, except that its magnitude was inflated (#67).
- Fixed an error when combining `outliers_estimate()` with a residence time distribution (#65).
- Printing a result now reports low E-BFMI values, which were previously never shown (#99).
- Distributions that do not sum to 1 are now normalized with a warning, as intended. Previously, they led to an error (#92).
- Fixed `mark_outlier_spikes_median()`, where the lag of the window for the expected noise could be ignored (#92).

## Documentation and data

- New vignettes `vignette("cmdstan-installation")` and `vignette("docker-backend")` on setting up the backend for model fitting (#69, #74).
- The README is now also available as a Jupyter notebook, which can for example be run in Google Colab (#91).
- Added a fitted example model for SARS-CoV-2 in Zurich (`ww_result_SARS_CoV_2_Zurich`), and added the number of positive droplets to the influenza example data (#66, #71).

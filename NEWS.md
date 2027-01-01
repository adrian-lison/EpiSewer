# EpiSewer (development version)

## User interface and plotting

- Result plots of infections, Rt, growth rates, and doubling times no longer show dates before the first measurement by default, because estimates on these dates are mostly driven by the priors. For example, the growth rate reverts to 0 when using `R_estimate_gp()`. To show these dates, use `seeding = TRUE`. The `seeding` column in the result summaries has been changed accordingly.
- All result plots now end half a day after the last date, such that observations on the last date are visible. Previously, `plot_concentration()` showed an additional day, which can be added back using `date_margin_right = 1`, and the other plots had no margin.
- `plot_concentration()` now only shows measurements in the plotted period. To show earlier or later measurements, use `date_margin_left` and `date_margin_right`.
- `plot_R()` and `plot_infections()` with `draws = TRUE` now limit the y-axis in a similar way as when showing credible intervals, such that extreme draws do not stretch the axis. If fewer than 20 draws are shown for a model, the axis is extended to show them completely.
- `plot_R()` now uses a plain text axis label ("Rt" without a subscript), because the previous label caused an error in `plotly::ggplotly()` in R versions before 4.5. To restore the subscript, add `ylab(expression(R[t]))` to the plot.
- Result plots now show a warning if some of the models in `model_levels` cannot be found, and an error if none can be found. `plot_R()` and `plot_infections()` also return an error if `color_by_chain = TRUE` is combined with a `base_model`, as all draws were plotted twice in this case.

## Bug fixes

- Models that are not listed in `model_levels` no longer affect the axis limits, colors, legend and input checks of result plots, and `plot_concentration()` no longer shows their measurements.
- `plot_R()` and `plot_infections()` with `draws = TRUE` now connect the forecast to the estimate of each model when comparing models with different estimation end dates. Moreover, they no longer join draws of different models if the model names start with digits, and no longer show an empty plot if only a single draw is available.
- `plot_concentration()` now supports measurements with dates of type `POSIXct`. Previously, observations were missing from the plot or the plot failed.
- `plot_concentration()` now shows marked outliers on top of the other observations. Previously, outliers were covered if results were provided.
- `plot_concentration()` no longer fails if `normalized = TRUE` is used without measurements, if flow dates are missing, or if `facet_models = TRUE` is used without results.
- `plot_doubling_time()` now accounts for `date_margin_left` and `date_margin_right`, which were previously ignored.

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

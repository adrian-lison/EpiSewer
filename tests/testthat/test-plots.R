# Smoke tests for the plotting functions. Each function is run on a tiny test
# fit and must return a ggplot that can be built without error.

expect_plot <- function(p) {
  expect_s3_class(p, "ggplot")
  expect_no_error(suppressWarnings(ggplot2::ggplot_build(p)))
}

# we fit once and reuse the result across tests
fit_plot_example <- function(...) {
  job <- EpiSewer(
    data = ww_data_influenza_Zurich,
    assumptions = ww_assumptions_influenza_Zurich,
    measurements = model_measurements(
      concentrations = concentrations_observe(replicate_col = "replicate_id"),
      noise = noise_estimate_dPCR_params(),
      LOD = LOD_assume(limit = 2.56, prob = 0.95)
    ),
    sampling = model_sampling(
      sample_effects = sample_effects_estimate_weekday()
    ),
    forecast = model_forecast(horizon = horizon_assume(7)),
    run_fit = FALSE,
    ...
  )
  suppressWarnings(test_run(job))
}

res <- fit_plot_example()
res2 <- res # second model, used for model comparison plots
results <- list(model_a = res, model_b = res2)

# Time series ----

test_that("plot_R() works", {
  expect_plot(plot_R(res))
  expect_plot(plot_R(res, median = TRUE, seeding = TRUE, forecast = FALSE))
  expect_plot(plot_R(res, draws = TRUE, ndraws = 2))
  expect_plot(plot_R(res, date_margin_left = 3, date_margin_right = 3))
  expect_plot(plot_R(res, intervals = c(0.5, 0.95)))
  expect_plot(plot_R(results))
  expect_plot(plot_R(results, facet_models = TRUE))
  expect_plot(plot_R(results, base_model = "model_a", model_levels = names(results)))
})

test_that("plot_R() uses a plain text axis label", {
  # plotly::ggplotly() fails on expression labels in R < 4.5
  expect_type(plot_R(res)$labels$y, "character")
})

test_that("plot_infections() works", {
  expect_plot(plot_infections(res))
  expect_plot(plot_infections(res, median = TRUE, seeding = TRUE))
  expect_plot(plot_infections(res, draws = TRUE, ndraws = 2))
  expect_plot(plot_infections(res, forecast = FALSE))
  expect_plot(plot_infections(results, facet_models = TRUE))
})

test_that("plot_load(), plot_growth_rate() and plot_doubling_time() work", {
  expect_plot(plot_load(res))
  expect_plot(plot_load(res, median = TRUE))
  expect_plot(plot_load(results, facet_models = TRUE))
  expect_plot(plot_growth_rate(res))
  expect_plot(plot_growth_rate(res, seeding = TRUE))
  expect_plot(plot_growth_rate(results))
  expect_plot(plot_doubling_time(res))
  expect_plot(plot_doubling_time(results, facet_models = TRUE))
})

test_that("plot_time_series() works", {
  expect_plot(plot_time_series(res, variable = "R", variable_name = "R"))
  expect_plot(plot_time_series(
    res,
    variable = "R", yintercept = 1, median = TRUE, forecast = FALSE
  ))
  expect_plot(plot_time_series(
    results,
    variable = "R", facet_models = TRUE
  ))
})

test_that("plot_concentration() works", {
  expect_plot(plot_concentration(res))
  expect_plot(plot_concentration(res, include_noise = FALSE))
  expect_plot(plot_concentration(res, normalized = TRUE, median = TRUE))
  expect_plot(plot_concentration(res, mark_outliers = TRUE))
  expect_plot(plot_concentration(res, forecast = FALSE))
  expect_plot(plot_concentration(results, facet_models = TRUE))
})

test_that("plot_concentration() works on measurements only", {
  expect_plot(plot_concentration(
    measurements = ww_data_influenza_Zurich$measurements,
    flows = ww_data_influenza_Zurich$flows
  ))
})

test_that("plot_sample_effects() works", {
  expect_plot(plot_sample_effects(res))
  expect_plot(plot_sample_effects(res, intervals = c(0.5, 0.95)))
  expect_error(plot_sample_effects(res, intervals = 0.5), "exactly two")
  expect_plot(plot_sample_effects(results, facet_models = TRUE))
})

# Model checking ----

test_that("plot_prior_posterior() works", {
  expect_plot(plot_prior_posterior(res, "measurement_noise_cv"))
  expect_plot(plot_prior_posterior(res, "dPCR_partition_loss_mean"))
})

test_that("plot_prior_posterior() supports uniform priors", {
  expect_plot(plot_prior_posterior(res, "dPCR_maximum_partitions"))
})

test_that("plot_prior_posterior() validates input", {
  expect_error(plot_R(res, intervals = 0.5), "exactly two intervals")
  expect_error(plot_prior_posterior(list(), "R"), "results object")
  expect_error(
    plot_prior_posterior(res, "not_a_parameter"),
    "not found"
  )
})

test_that("plot_growth_report() works", {
  expect_plot(plot_growth_report(res))
  expect_plot(plot_growth_report(res, partial_prob = 0.9))
})

# Priors and assumptions ----

test_that("plot_LOD() works for components, modeldata and results", {
  expect_plot(plot_LOD(LOD_assume(limit = 2.56, prob = 0.95)))
  modeldata <- list(
    LOD_model = 1, LOD_scale = 1,
    .str = list(measurements = list(LOD = list(LOD_assume = c())))
  )
  expect_plot(plot_LOD(modeldata))
})

test_that("plot_LOD() rejects unsupported LOD models", {
  expect_error(plot_LOD(LOD_none()), "LOD_none")
  expect_error(plot_LOD(LOD_assume()), "provide a limit")
})

test_that("plot_prior_partitions() works", {
  expect_plot(plot_prior_partitions(noise_estimate_dPCR_params()))
  expect_plot(plot_prior_partitions(res, n_draws = 100, show_draws = 10))
})

test_that("plot_prior_partitions() rejects unsupported input", {
  expect_error(plot_prior_partitions(noise_estimate()), "only works")
})

# Further options and input checks ----

influenza_measurements_df <- function() {
  data.table::copy(ww_data_influenza_Zurich$measurements)
}

test_that("plot_concentration() overlays and marks supplied measurements", {
  # the outlier column of the example data is recomputed here
  skip_if_not_installed("dplyr")
  skip_if_not_installed("zoo")
  m <- mark_outlier_spikes_median(
    influenza_measurements_df()[, !"is_outlier"], concentration
  )
  expect_plot(plot_concentration(res, measurements = m))
  expect_plot(plot_concentration(res, measurements = m, mark_outliers = TRUE))
  expect_plot(plot_concentration(
    res,
    measurements = m, flows = ww_data_influenza_Zurich$flows,
    normalized = TRUE
  ))
  expect_plot(plot_concentration(res, measurements = m, forecast_horizon = 3))
  expect_plot(plot_concentration(results, measurements = m, base_model = "model_a"))
  expect_plot(plot_concentration(
    results,
    measurements = m, facet_models = TRUE, facet_direction = "cols"
  ))
})

test_that("plot_concentration() draws a posterior predictive check", {
  m <- influenza_measurements_df()
  expect_plot(plot_concentration(res, measurements = m, type = "pp_check"))
  expect_plot(plot_concentration(res, measurements = m, type = "pp_check", median = TRUE))
  expect_plot(plot_concentration(
    res,
    measurements = m, type = "pp_check", mark_outliers = TRUE
  ))
  expect_plot(plot_concentration(
    results,
    measurements = m, type = "pp_check", base_model = "model_a"
  ))
  expect_plot(plot_concentration(
    results,
    measurements = m, type = "pp_check", base_model = "model_a", median = TRUE
  ))
})

test_that("plot_concentration() validates its input", {
  m <- influenza_measurements_df()
  flows <- data.table::copy(ww_data_influenza_Zurich$flows)
  expect_error(plot_concentration(res, type = "histogram"), "must be either \"time\"")
  # the example data already mark outliers, so the column is removed here
  expect_error(
    plot_concentration(res, measurements = m[, !"is_outlier"], mark_outliers = TRUE),
    "a column indicating outliers is needed"
  )
  expect_error(
    plot_concentration(res, measurements = m, concentration_col = "conc"),
    "following columns must be present"
  )
  expect_error(
    plot_concentration(res, measurements = m, normalized = TRUE),
    "please provide flow data"
  )
  expect_error(
    plot_concentration(res, measurements = m, flows = flows, normalized = TRUE, flow_col = "q"),
    "following columns must be present"
  )
  ambiguous_flows <- rbind(flows, data.table::copy(flows)[1, flow := flow + 1])
  expect_error(
    plot_concentration(res, measurements = m, flows = ambiguous_flows, normalized = TRUE),
    "duplicate dates with different values"
  )
  expect_error(
    plot_concentration(res, include_noise = FALSE, normalized = TRUE),
    "only available with measurement noise"
  )
  expect_error(plot_concentration(res, type = "pp_check"), "must specify both")
  expect_error(plot_concentration(results, base_model = "model_c"), "could not be found")
  expect_error(
    plot_concentration(results, facet_models = TRUE, facet_direction = "diagonal"),
    "\"rows\" or \"cols\""
  )
})

test_that("plot_R() and plot_infections() support horizons and chain colors", {
  expect_plot(plot_R(res, forecast_horizon = 3))
  expect_plot(plot_infections(res, forecast_horizon = 3))
  expect_plot(plot_R(res, draws = TRUE, ndraws = 2, color_by_chain = TRUE))
  expect_plot(plot_infections(res, draws = TRUE, ndraws = 2, color_by_chain = TRUE))
  expect_plot(plot_infections(results, draws = TRUE, ndraws = 2, base_model = "model_a"))
  expect_plot(plot_infections(results, model_levels = rev(names(results))))
  expect_plot(plot_time_series(res, variable = "R", forecast_horizon = 3))
  expect_plot(plot_time_series(
    results,
    variable = "R", base_model = "model_a", facet_models = TRUE,
    facet_direction = "cols"
  ))
})

test_that("plot_R() and plot_infections() connect forecast draws for each model", {
  # second model ends 5 days earlier
  res_early <- res
  res_early$summary$samples <- data.table::copy(res$summary$samples)
  res_early$summary$samples[, date := date - 5]
  models <- list(model_a = res, model_b = res_early)
  for (plot_fun in list(plot_R, plot_infections)) {
    p <- plot_fun(models, draws = TRUE, ndraws = 2)
    expect_plot(p)
    data_forecast <- p$layers[[length(p$layers)]]$data
    connecting <- data_forecast[type == "estimate", ]
    expect_setequal(as.character(connecting$model), names(models))
    expect_equal(nrow(connecting), 4) # 2 models x 2 draws
  }
})

test_that("plot_R() and plot_infections() limit the y-axis when showing draws", {
  ylim_R <- plot_R(res, draws = TRUE)$coordinates$limits$y
  expect_lte(ylim_R[1], 0.6)
  expect_gte(ylim_R[2], 1.6)
  ylim_I <- plot_infections(res, draws = TRUE)$coordinates$limits$y
  expect_true(all(is.finite(ylim_I)))
})

test_that("get_ylimits() is not affected by a single extreme draw", {
  samples <- data.table::CJ(
    model = "a", date = as.Date("2024-01-01") + 0:199, .draw = 1:100
  )
  samples[, R := .draw / 100]
  limits <- get_ylimits(samples, "R", draws = TRUE)
  samples[.N, R := 1e6]
  expect_equal(get_ylimits(samples, "R", draws = TRUE), limits)
})

test_that("time series plots validate their input", {
  expect_error(
    plot_R(results, draws = TRUE, ndraws = 2, color_by_chain = TRUE),
    "only available when plotting a single model"
  )
  expect_error(
    plot_infections(results, draws = TRUE, ndraws = 2, color_by_chain = TRUE),
    "only available when plotting a single model"
  )
  expect_error(plot_R(results, base_model = "model_c"), "could not be found")
  expect_error(plot_infections(results, base_model = "model_c"), "could not be found")
  expect_error(plot_time_series(results, "R", base_model = "model_c"), "could not be found")
  expect_error(
    plot_R(results, facet_models = TRUE, facet_direction = "diagonal"),
    "\"rows\" or \"cols\""
  )
  expect_error(
    plot_infections(results, facet_models = TRUE, facet_direction = "diagonal"),
    "\"rows\" or \"cols\""
  )
})

test_that("plot_growth_report() works for a given date and validates it", {
  dates <- res$summary$days_growing[, unique(date)]
  expect_plot(plot_growth_report(res, date = as.character(dates[length(dates) - 5])))
  expect_error(plot_growth_report(list(), date = NULL), "To plot a growth report")
  expect_error(plot_growth_report(res, partial_prob = 1.5), "between 0 and 1")
  expect_error(plot_growth_report(res, date = "1900-01-01"), "not available in the model results")
  expect_error(plot_growth_report(res, date = "yesterday"), "format %Y-%m-%d")
})

test_that("plot_prior_posterior() accepts raw parameter names", {
  expect_plot(plot_prior_posterior(res, "nu_upsilon_a"))
})

test_that("plot_prior_posterior() requires the fitted model", {
  without_fit <- res
  without_fit$fitted <- NULL
  expect_error(plot_prior_posterior(without_fit, "measurement_noise_cv"), "fitted = TRUE")
})

test_that("plot_LOD() rejects modeldata without a usable LOD model", {
  expect_error(plot_LOD(LOD_estimate_dPCR()), "only supported for LOD_assume")
  expect_error(plot_LOD(list(.str = list(measurements = list()))), "No LOD model")
  expect_error(
    plot_LOD(list(.str = list(measurements = list(LOD = list(LOD_none = c()))))),
    "LOD_none"
  )
  expect_error(
    plot_LOD(list(.str = list(measurements = list(LOD = list(LOD_estimate_dPCR = c()))))),
    "only supported for LOD_assume"
  )
  expect_error(
    plot_LOD(list(.str = list(measurements = list(LOD = list(LOD_assume = c()))))),
    "must\\s+be present in model data"
  )
})

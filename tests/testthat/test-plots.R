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

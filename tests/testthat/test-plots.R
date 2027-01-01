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

# measurements continuing after the end of the estimation period of the test fit
measurements_future <- function() {
  T_end <- res$job$metainfo$T_end_date
  rbind(
    data.table::as.data.table(
      ww_data_influenza_Zurich$measurements
    )[, c("date", "concentration")],
    data.table::data.table(date = T_end + 1:12, concentration = 100)
  )
}
last_date_shown <- function(p) {
  x_range <- suppressWarnings(ggplot2::ggplot_build(p))$layout$panel_params[[1]]$x.range
  # plots have a margin of half a day on the right
  as.Date(x_range[2] - 0.5, origin = "1970-01-01")
}
last_point <- function(p) {
  max(do.call(c, lapply(p$layers, function(l) {
    if (inherits(l$geom, "GeomPoint") && nrow(l$data) > 0) max(l$data$date)
  })))
}

test_that("plot_concentration() does not show measurements after the forecast", {
  T_end <- res$job$metainfo$T_end_date
  m <- measurements_future()
  p <- plot_concentration(res, measurements = m, forecast_horizon = 3)
  expect_equal(last_date_shown(p), T_end + 3)
  expect_equal(last_point(p), T_end + 3)
  p <- plot_concentration(res, measurements = m, forecast = FALSE)
  expect_equal(last_date_shown(p), T_end)
  expect_equal(last_point(p), T_end)
  # unless the plot is explicitly expanded
  p <- plot_concentration(res, measurements = m, date_margin_right = 2)
  expect_equal(last_date_shown(p), T_end + 9)
  expect_equal(last_point(p), T_end + 9)
})

test_that("all result plots end half a day after the last date", {
  T_end <- res$job$metainfo$T_end_date
  m <- measurements_future()
  for (p in list(
    plot_R(res), plot_R(res, draws = TRUE), plot_infections(res), plot_load(res),
    plot_growth_rate(res), plot_time_series(res, "R"), plot_concentration(res),
    plot_concentration(res, measurements = m),
    plot_concentration(measurements = m[date <= T_end + 7, ])
  )) {
    expect_equal(last_date_shown(p), T_end + 7)
  }
  p <- plot_doubling_time(res)
  expect_equal(last_date_shown(p), p$coordinates$limits$x[2])
})

test_that("plot_concentration() supports POSIXct dates", {
  to_posix <- function(df) {
    df <- data.table::copy(df)
    df$date <- as.POSIXct(format(df$date), tz = "Europe/Zurich")
    df
  }
  m <- ww_data_influenza_Zurich$measurements
  flows <- ww_data_influenza_Zurich$flows
  p <- plot_concentration(res, measurements = m, flows = flows, normalized = TRUE)
  p_posix <- suppressMessages(plot_concentration(
    res,
    measurements = to_posix(m), flows = to_posix(flows), normalized = TRUE
  ))
  expect_plot(p_posix)
  expect_equal(last_point(p_posix), last_point(p))
  expect_equal(p_posix$coordinates$limits, p$coordinates$limits)
})

test_that("plot_concentration() ignores missing dates in measurements and flows", {
  add_missing_date <- function(df) {
    df_missing <- df[1, ]
    df_missing$date <- as.Date(NA)
    rbind(df, df_missing)
  }
  m <- ww_data_influenza_Zurich$measurements
  flows <- ww_data_influenza_Zurich$flows
  p <- plot_concentration(res, measurements = m, flows = flows, normalized = TRUE)
  p_missing <- plot_concentration(
    res,
    measurements = add_missing_date(m), flows = add_missing_date(flows), normalized = TRUE
  )
  expect_plot(p_missing)
  expect_equal(last_point(p_missing), last_point(p))
  expect_equal(p_missing$coordinates$limits, p$coordinates$limits)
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

# copy of the test result with the default number of draws (scaled first draw)
add_draws <- function(result, n_draws = 50, scale = 1) {
  samples <- result$summary$samples
  samples <- samples[.draw == min(.draw), ]
  result$summary$samples <- data.table::rbindlist(lapply(
    seq_len(n_draws), function(i) {
      s <- data.table::copy(samples)
      s[, .draw := i]
      s[, c("R", "I") := lapply(.SD, `*`, scale * (1 + i / 100)), .SDcols = c("R", "I")]
      s
    }
  ))
  result
}
get_ylim <- function(plot) plot$coordinates$limits$y
plot_funs <- list(R = plot_R, I = plot_infections)

test_that("plot_R() and plot_infections() limit the y-axis when showing draws", {
  ylim_R <- get_ylim(plot_R(res, draws = TRUE))
  expect_lte(ylim_R[1], 0.6)
  expect_gte(ylim_R[2], 1.6)

  # an extreme draw on a single date should not stretch the axis
  res_draws <- add_draws(res)
  res_extreme <- add_draws(res)
  res_extreme$summary$samples[.N, c("R", "I") := 1e12]
  for (plot_fun in plot_funs) {
    ylim <- get_ylim(plot_fun(res_draws, draws = TRUE))
    ylim_extreme <- get_ylim(plot_fun(res_extreme, draws = TRUE))
    expect_true(all(is.finite(ylim)))
    expect_lt(ylim_extreme[2], 2 * ylim[2])
  }
})

test_that("plot_R() and plot_infections() fully show a small number of draws", {
  for (variable in names(plot_funs)) {
    p <- plot_funs[[variable]](add_draws(res), draws = TRUE, ndraws = 2)
    expect_length(unique(p$data$.draw), 2)
    expect_lte(get_ylim(p)[1], min(p$data[[variable]]))
    expect_gte(get_ylim(p)[2], max(p$data[[variable]]))
  }
})

# copy of the test result with all dates shifted
shift_dates <- function(result, days) {
  result$summary <- lapply(result$summary, function(x) {
    if (is.data.frame(x) && "date" %in% names(x)) {
      x <- data.table::copy(x)
      x$date <- x$date + days
    }
    x
  })
  for (d in c("measured_dates", "T_start_date", "T_end_date")) {
    result$job$metainfo[[d]] <- result$job$metainfo[[d]] + days
  }
  result
}

test_that("models not in model_levels do not affect the plot", {
  # second model has a different time period and much larger estimates
  models <- list(a = add_draws(res), b = shift_dates(add_draws(res, scale = 100), 365))
  for (plot_fun in plot_funs) {
    p <- plot_fun(models, draws = TRUE, model_levels = "a")
    expect_plot(p)
    expect_equal(p$coordinates$limits, plot_fun(models["a"], draws = TRUE)$coordinates$limits)
  }
  for (plot_fun in list(plot_R, plot_infections, plot_load, plot_concentration)) {
    p <- plot_fun(models, model_levels = "a")
    expect_plot(p)
    expect_equal(p$coordinates$limits, plot_fun(models["a"])$coordinates$limits)
    expect_equal(p$theme$legend.position, "none")
  }
  expect_plot(plot_sample_effects(models, model_levels = "a"))
})

test_that("select_models() selects and orders models", {
  models <- list(a = 1, b = 2, c = 3)
  expect_equal(select_models(models, NULL), models)
  expect_equal(select_models(models, c("c", "a")), list(c = 3, a = 1))
  expect_equal(select_models(list(1, 2), "2"), list("2" = 2)) # unnamed list
  expect_warning(select_models(models, c("a", "x")), "could not be found .* ignored: x")
  expect_error(select_models(models, "x"), "could be found")
})

test_that("base_model must be included in model_levels", {
  expect_error(
    plot_R(results, base_model = "model_b", model_levels = "model_a"),
    "must also be included in `model_levels`"
  )
})

test_that("color_by_chain cannot be combined with a base_model", {
  for (plot_fun in plot_funs) {
    expect_error(
      plot_fun(list(a = res), draws = TRUE, base_model = "a", color_by_chain = TRUE),
      "cannot be combined"
    )
  }
})

test_that("plot_concentration() normalizes by flow without measurements", {
  expect_plot(plot_concentration(
    res,
    flows = ww_data_influenza_Zurich$flows, normalized = TRUE
  ))
})

test_that("plot_concentration() shows outliers on top of other points", {
  T_end <- res$job$metainfo$T_end_date
  m <- measurements_future()
  # one outlier in the estimation period and one in the forecast period
  m$is_outlier <- m$date %in% (T_end + c(0, 2))
  p <- plot_concentration(res, measurements = m, mark_outliers = TRUE)
  top_layers <- utils::tail(p$layers, 2)
  expect_equal(unique(top_layers[[1]]$data$date), T_end + 2)
  expect_equal(unique(top_layers[[2]]$data$date), T_end)
  for (layer in top_layers) expect_equal(layer$aes_params$colour, "red")
})

test_that("plot_concentration() only uses measurements in the plotted period", {
  first_date <- min(res$summary$concentration$date)
  m <- rbind(
    data.table::data.table(date = first_date - 10, concentration = 1e6),
    data.table::as.data.table(
      ww_data_influenza_Zurich$measurements
    )[, c("date", "concentration")]
  )
  max_y <- function(...) {
    p <- plot_concentration(res, measurements = m, ...)
    suppressWarnings(ggplot2::ggplot_build(p))$layout$panel_params[[1]]$y.range[2]
  }
  expect_lt(max_y(), 1e5)
  expect_gt(max_y(date_margin_left = 10), 1e6)
})

test_that("plot_doubling_time() supports date margins", {
  limits <- plot_doubling_time(res)$coordinates$limits
  limits_margin <- plot_doubling_time(
    res,
    date_margin_left = 2, date_margin_right = -3
  )$coordinates$limits
  expect_equal(limits_margin$x, limits$x + c(-2, -3))
  expect_equal(limits_margin$y, c(-100, 100))
})

test_that("draws of only a base model can be plotted", {
  expect_plot(plot_R(list(a = res), draws = TRUE, base_model = "a"))
})

test_that("time series plots validate their input", {
  expect_error(plot_R(res, draws = TRUE, ndraws = 1000), "maximum number of available draws")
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

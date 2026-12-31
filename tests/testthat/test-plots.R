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

test_that("plot_concentration() does not show dates after the forecast", {
  T_end <- res$job$metainfo$T_end_date
  # without observations
  expect_equal(last_date_shown(plot_concentration(res)), T_end + 7)
  expect_equal(last_date_shown(plot_concentration(res, forecast_horizon = 3)), T_end + 3)
  expect_equal(last_date_shown(plot_concentration(res, forecast = FALSE)), T_end)

  # with observations on and after the last date
  m <- measurements_future()
  p <- plot_concentration(res, measurements = m)
  expect_equal(last_date_shown(p), T_end + 7)
  expect_equal(last_point(p), T_end + 7)
  p <- plot_concentration(res, measurements = m, forecast_horizon = 3)
  expect_equal(last_date_shown(p), T_end + 3)
  expect_equal(last_point(p), T_end + 3)
  p <- plot_concentration(res, measurements = m, forecast = FALSE)
  expect_equal(last_date_shown(p), T_end)
  expect_equal(last_point(p), T_end)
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

test_that("plot_concentration() uses a user-specified date_margin_right", {
  T_end <- res$job$metainfo$T_end_date
  m <- measurements_future()
  for (margin in c(-2, 0, 2)) {
    p <- plot_concentration(res, measurements = m, date_margin_right = margin)
    expect_equal(last_date_shown(p), T_end + 7 + margin)
    expect_equal(last_point(p), T_end + 7 + margin)
  }
})

test_that("plot_concentration() supports POSIXct dates", {
  m <- measurements_future()
  flows <- data.table::data.table(date = unique(m$date), flow = 1:2)
  point_data <- function(p) {
    lapply(p$layers, function(l) if (inherits(l$geom, "GeomPoint")) as.data.frame(l$data))
  }
  for (tz in c("UTC", "Europe/Zurich", "America/New_York")) {
    to_posix <- function(df) {
      df <- data.table::copy(df)
      df$date <- as.POSIXct(format(df$date), tz = tz)
      df
    }
    m_posix <- to_posix(m)
    flows_posix <- to_posix(flows)
    for (args in list(
      list(),
      list(results = res),
      list(results = res, type = "pp_check"),
      list(flows = flows, normalized = TRUE),
      list(results = res, flows = flows, normalized = TRUE)
    )) {
      p <- do.call(plot_concentration, c(list(measurements = m), args))
      if (!is.null(args$flows)) args$flows <- flows_posix
      p_posix <- suppressMessages(
        do.call(plot_concentration, c(list(measurements = m_posix), args))
      )
      expect_plot(p_posix)
      expect_equal(point_data(p_posix), point_data(p))
      expect_equal(p_posix$coordinates$limits, p$coordinates$limits)
    }
    expect_s3_class(m_posix$date, "POSIXct") # input is not modified
  }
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
  res_draws <- add_draws(res)
  for (variable in names(plot_funs)) {
    for (ndraws in 1:2) {
      p <- plot_funs[[variable]](res_draws, draws = TRUE, ndraws = ndraws)
      expect_length(unique(p$data$.draw), ndraws)
      expect_lte(get_ylim(p)[1], min(p$data[[variable]]))
      expect_gte(get_ylim(p)[2], max(p$data[[variable]]))
    }
  }
})

test_that("y-axis limits do not depend on the selection of draws", {
  res_draws <- add_draws(res)
  for (plot_fun in plot_funs) {
    expect_equal(
      get_ylim(plot_fun(res_draws, draws = TRUE, ndraws = 20)),
      get_ylim(plot_fun(res_draws, draws = TRUE))
    )
  }
})

test_that("models not in model_levels do not affect the plot", {
  models <- list(a = add_draws(res), b = add_draws(res, scale = 100))
  models$b$summary$infections <- data.table::copy(res$summary$infections)
  models$b$summary$infections[, upper_0.95 := upper_0.95 * 100]
  for (plot_fun in plot_funs) {
    for (draws in c(TRUE, FALSE)) {
      p <- plot_fun(models, draws = draws, model_levels = "a")
      p_single <- plot_fun(models["a"], draws = draws)
      expect_equal(get_ylim(p), get_ylim(p_single))
      expect_equal(p$theme$legend.position, "none")
    }
    expect_plot(plot_fun(
      models,
      draws = TRUE, model_levels = "a", color_by_chain = TRUE
    ))
    expect_error(plot_fun(models, model_levels = "c"), "could be found")
  }
  for (p in list(
    plot_load(models, model_levels = "a"),
    plot_concentration(
      models,
      measurements = ww_data_influenza_Zurich$measurements, model_levels = "a"
    ),
    plot_sample_effects(models, model_levels = "a")
  )) {
    expect_plot(p)
    expect_equal(p$theme$legend.position, "none")
    layer_models <- unlist(lapply(p$layers, function(l) {
      if (is.data.frame(l$data)) as.character(l$data$model)
    }))
    expect_true(all(layer_models == "a"))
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

test_that("models not in model_levels do not affect the date range", {
  models <- list(a = res, b = shift_dates(res, 365))
  for (plot_fun in list(
    plot_R, plot_infections, plot_load, plot_growth_rate, plot_doubling_time,
    plot_concentration
  )) {
    for (model in names(models)) {
      expect_equal(
        plot_fun(models, model_levels = model)$coordinates$limits$x,
        plot_fun(models[model])$coordinates$limits$x
      )
    }
  }
})

test_that("plot_concentration() works if measurements do not cover the selected model", {
  models <- list(a = res, b = shift_dates(res, 365))
  m <- data.table::copy(ww_data_influenza_Zurich$measurements)
  m$date <- m$date + 365
  p <- plot_concentration(models, measurements = m, model_levels = "a")
  expect_plot(p)
  expect_equal(p$coordinates$limits$x, plot_concentration(res)$coordinates$limits$x)
})

test_that("ndraws is only checked for models in model_levels", {
  models <- list(a = add_draws(res), b = res) # b has only 2 draws
  for (plot_fun in plot_funs) {
    expect_plot(plot_fun(models, draws = TRUE, ndraws = 10, model_levels = "a"))
    expect_error(plot_fun(models, draws = TRUE, ndraws = 10), "maximum number")
  }
})

test_that("select_models() selects and orders models", {
  models <- list(a = 1, b = 2, c = 3)
  expect_equal(select_models(models, NULL), models)
  expect_equal(select_models(models, c("c", "a")), list(c = 3, a = 1))
  expect_warning(
    selected <- select_models(models, c("c", "a", "x")),
    "could not be found .* ignored: x"
  )
  expect_equal(selected, list(c = 3, a = 1))
  expect_equal(select_models(list(1, 2), "2"), list("2" = 2))
  expect_error(select_models(models, "x"), "could be found")
  # names with braces are not evaluated
  expect_warning(select_models(models, c("a", "m{x}")), "ignored: m\\{x\\}")
  expect_error(check_base_model("m{x}", "a", NULL), "m\\{x\\}.* could not be found")
  expect_error(check_base_model("m{x}", "a", "a"), "m\\{x\\}.* must also be included")
})

test_that("base_model must be included in model_levels", {
  for (plot_fun in list(plot_R, plot_infections, plot_load, plot_concentration)) {
    expect_error(
      plot_fun(results, base_model = "model_b", model_levels = "model_a"),
      "must also be included in `model_levels`"
    )
  }
})

test_that("few draws of one model are fully shown next to a model with many draws", {
  res_few <- add_draws(res, n_draws = 2, scale = 100)
  models <- list(a = res_few, b = add_draws(res))
  for (variable in names(plot_funs)) {
    ylim <- get_ylim(plot_funs[[variable]](models, draws = TRUE))
    ylim_few <- get_ylim(plot_funs[[variable]](models["a"], draws = TRUE))
    expect_equal(ylim[2], ylim_few[2])
  }
})

test_that("color_by_chain cannot be combined with a base_model", {
  for (plot_fun in plot_funs) {
    expect_error(
      plot_fun(list(a = res), draws = TRUE, base_model = "a", color_by_chain = TRUE),
      "cannot be combined"
    )
  }
})

test_that("plot_concentration() ignores measurements with missing dates", {
  m <- data.table::as.data.table(
    ww_data_influenza_Zurich$measurements
  )[, c("date", "concentration")]
  m_missing <- rbind(m, data.table::data.table(date = as.Date(NA), concentration = 1))
  for (results_arg in list(NULL, res)) {
    p <- plot_concentration(results_arg, measurements = m)
    p_missing <- plot_concentration(results_arg, measurements = m_missing)
    expect_plot(p_missing)
    expect_equal(p_missing$coordinates$limits, p$coordinates$limits)
    expect_equal(
      lapply(p_missing$layers, function(l) as.data.frame(l$data)),
      lapply(p$layers, function(l) as.data.frame(l$data))
    )
  }
})

test_that("a single stored draw can be plotted", {
  res_single <- add_draws(res, n_draws = 1)
  res_single$summary$samples[, .draw := 1000L]
  for (plot_fun in plot_funs) {
    p <- plot_fun(res_single, draws = TRUE, ndraws = 1)
    expect_equal(unique(p$data$.draw), 1000L)
  }
})

test_that("plot_concentration() normalizes by flow without measurements", {
  flows <- ww_data_influenza_Zurich$flows
  p <- plot_concentration(res, flows = flows, normalized = TRUE)
  expect_plot(p)
  p_measurements <- plot_concentration(
    res,
    measurements = ww_data_influenza_Zurich$measurements,
    flows = flows, normalized = TRUE
  )
  # predictions are repeated for dates with several measurements
  ribbon_data <- function(p) {
    unique(as.data.frame(p$layers[[1]]$data)[, c("date", "lower_outer", "upper_outer")])
  }
  expect_equal(ribbon_data(p), ribbon_data(p_measurements), ignore_attr = TRUE)
})

test_that("plot_concentration() shows outliers on top of other points", {
  m <- data.table::copy(ww_data_influenza_Zurich$measurements)
  m$is_outlier <- seq_len(nrow(m)) == which(!is.na(m$concentration))[10]
  p <- plot_concentration(res, measurements = m, mark_outliers = TRUE)
  outliers <- p$layers[[length(p$layers)]]
  expect_equal(outliers$aes_params$colour, "red")
  expect_equal(nrow(outliers$data), 1)
})

test_that("outliers in the forecast period have the shape of forecasted observations", {
  T_end <- res$job$metainfo$T_end_date
  m <- measurements_future()
  m$is_outlier <- m$date %in% (T_end + c(0, 2)) & !is.na(m$concentration)
  p <- plot_concentration(res, measurements = m, mark_outliers = TRUE)
  is_red <- vapply(p$layers, function(l) identical(l$aes_params$colour, "red"), logical(1))
  red_layers <- p$layers[is_red]
  expect_length(red_layers, 2)
  expect_equal(unique(red_layers[[1]]$data$date), T_end + 2)
  expect_equal(red_layers[[1]]$aes_params$shape, 8)
  expect_equal(unique(red_layers[[2]]$data$date), T_end)
  expect_equal(red_layers[[2]]$aes_params$shape, 4)
  # facets and measurements only
  expect_plot(plot_concentration(
    results,
    measurements = m, mark_outliers = TRUE, facet_models = TRUE
  ))
  expect_plot(plot_concentration(measurements = m, mark_outliers = TRUE))
})

test_that("draws of different models are not joined", {
  models <- stats::setNames(rep(list(add_draws(res, n_draws = 11)), 2), c("1", "11"))
  for (plot_fun in plot_funs) {
    p <- suppressWarnings(ggplot2::ggplot_build(plot_fun(models, draws = TRUE)))
    expect_length(unique(p$data[[length(p$data)]]$group), 22)
  }
})

test_that("plot_concentration() ignores flows with missing dates", {
  flows <- data.table::as.data.table(ww_data_influenza_Zurich$flows)[, c("date", "flow")]
  flows_missing <- rbind(flows, data.table::data.table(date = as.Date(NA), flow = 1e9))
  p <- plot_concentration(res, flows = flows, normalized = TRUE)
  p_missing <- plot_concentration(res, flows = flows_missing, normalized = TRUE)
  expect_equal(p_missing$layers[[1]]$data, p$layers[[1]]$data)
})

test_that("plot_concentration() ignores facet_models without results", {
  expect_plot(plot_concentration(
    measurements = ww_data_influenza_Zurich$measurements, facet_models = TRUE
  ))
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

test_that("plotting draws of only a base model does not give a max() warning", {
  for (plot_fun in plot_funs) {
    expect_no_warning(
      plot_fun(list(a = res), draws = TRUE, base_model = "a"),
      message = "no non-missing arguments"
    )
  }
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

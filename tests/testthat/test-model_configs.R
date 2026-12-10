# Contract tests for the jobs built from the configurations of the battery
# (helper-model_configs.R). The tests check properties that every job must
# have independent of the model specification, e.g. that the job provides
# all data and inits required by the Stan model, and that the dimensions of
# the modeled time series are consistent.

battery <- model_config_battery()
stan_vars <- stan_model_variables()
jobs <- list()

test_that("every configuration can be built", {
  for (config_name in names(battery)) {
    job <- tryCatch(
      build_config_job(battery[[config_name]]()),
      error = function(e) e
    )
    if (inherits(job, "error")) {
      fail(paste0(config_name, ": ", conditionMessage(job)))
    } else {
      succeed()
      # the remaining tests only check configurations that could be built
      jobs[[config_name]] <<- job
    }
  }
})

test_that("every configuration provides all Stan data variables", {
  for (config_name in names(jobs)) {
    data <- jobs[[config_name]]$data
    expect_equal(
      setdiff(names(stan_vars$data), names(data)), character(0),
      info = config_name
    )
    is_scalar <- vapply(
      stan_vars$data, function(v) v$dimensions == 0, logical(1)
    )
    for (v in names(stan_vars$data)[is_scalar]) {
      expect_length(data[[v]], 1)
    }
  }
})

test_that("every configuration provides inits for all Stan parameters", {
  for (config_name in names(jobs)) {
    expect_equal(
      setdiff(names(stan_vars$parameters), names(jobs[[config_name]]$init)),
      character(0),
      info = config_name
    )
  }
})

test_that("the dimensions of all configurations are consistent", {
  for (config_name in names(jobs)) {
    data <- jobs[[config_name]]$data
    meta <- jobs[[config_name]]$metainfo
    init <- jobs[[config_name]]$init
    info <- config_name

    # time series of measurements and forecast
    expect_equal(
      data$T, as.integer(meta$T_end_date - meta$T_start_date) + 1,
      info = info
    )
    expect_equal(meta$forecast_horizon, data$h, info = info)
    expect_length(data$flow, data$T + data$h)
    if (data$K > 0) {
      expect_equal(nrow(data$X), data$T + data$h, info = info)
    }

    # time series of infections and Rt
    expect_equal(
      meta$length_I, data$L + data$S + data$D + data$T,
      info = info
    )
    expect_equal(meta$length_R, meta$length_I - data$G, info = info)
    expect_equal(meta$length_seeding, data$G + data$se, info = info)
    expect_equal(meta$length_R_modeled, meta$length_R - data$se, info = info)

    # the total delay from infection to measurement
    expect_length(meta$total_delay_dist, data$L + data$S + data$D + 1)
    expect_equal(sum(meta$total_delay_dist), 1, info = info)

    # inits
    if (data$I_sample) {
      expect_length(init$I, meta$length_I)
    }
    if (data$outliers) {
      expect_length(init$epsilon, data$T)
    }
  }
})

test_that("data passed to the helpers and centrally give the same job", {
  data <- ww_data_SARS_CoV_2_Zurich
  direct <- build_config_job(list(
    assumptions = ww_assumptions_SARS_CoV_2_Zurich,
    measurements = model_measurements(
      concentrations = concentrations_observe(measurements = data$measurements)
    ),
    sewage = model_sewage(flows = flows_observe(flows = data$flows)),
    shedding = model_shedding(
      load_per_case = load_per_case_calibrate(cases = data$cases)
    )
  ))
  central <- build_config_job(list(
    data = sewer_data(
      measurements = data$measurements, flows = data$flows, cases = data$cases
    ),
    assumptions = ww_assumptions_SARS_CoV_2_Zurich
  ))
  expect_equal(direct$data, central$data)
  expect_equal(direct$init, central$init)
})

# Tests for the modeldata set by the components of the shedding module.

test_that("shedding referenced by infection needs no incubation period", {
  assumptions <- ww_assumptions_SARS_CoV_2_Zurich
  assumptions$shedding_reference <- "infection"
  data <- build_config_job(list(
    data = ww_data_SARS_CoV_2_Zurich,
    assumptions = assumptions
  ))$data
  # the incubation period is set to zero days
  expect_equal(data$L, 1)
  expect_equal(data$incubation_dist, c(1, 0))
})

test_that("shedding_dist_estimate() sets the priors of a mixture", {
  assumptions <- ww_assumptions_influenza_Zurich
  assumptions$shedding_dist <- NULL
  assumptions$shedding_reference <- "symptom_onset"
  job <- build_config_job(list(
    data = ww_data_influenza_Zurich,
    assumptions = assumptions,
    measurements = influenza_measurements(),
    shedding = model_shedding(
      shedding_dist = shedding_dist_estimate(
        shedding_dist_mean_prior_mean = c(0.1, 0.12),
        shedding_dist_mean_prior_sd = c(0.002, 0.001),
        shedding_dist_cv_prior_mean = c(0.5, 0.6),
        shedding_dist_cv_prior_sd = c(0.02, 0.01),
        shedding_dist_type = "gamma",
        shedding_reference = "symptom_onset",
        prior_weights = c(0.7, 0.3),
        weight_alpha = 1
      ),
      incubation_dist = incubation_dist_assume(incubation_dist = c(1))
    )
  ))
  data <- job$data
  expect_equal(data$shedding_dist_type, 2)
  expect_equal(data$shedding_dist_n, 2)
  expect_equal(
    data$shedding_dist_mean_prior, cbind(c(0.1, 0.12), c(0.002, 0.001))
  )
  expect_equal(data$shedding_dist_cv_prior, cbind(c(0.5, 0.6), c(0.02, 0.01)))
  # the prior weights are scaled to sum to the number of components
  expect_equal(data$shedding_dist_weights_prior, c(1.4, 0.6))
})

test_that("load_per_case_assume() uses the assumed load per case", {
  job <- build_example_job(shedding = model_shedding(
    load_per_case = load_per_case_assume(load_per_case = 1e11)
  ))
  expect_equal(job$data$load_mean, 1e11)
  expect_equal(job$metainfo$load_per_case, 1e11)
})

test_that("load_per_case_calibrate() is calibrated to the case data", {
  job <- build_example_job()
  data <- ww_data_SARS_CoV_2_Zurich
  expected <- suggest_load_per_case(
    measurements = data$measurements, cases = data$cases, flows = data$flows
  )
  expect_equal(job$data$load_mean, expected)
  expect_equal(job$metainfo$load_per_case, expected)
})

test_that("load_variation_estimate() and load_variation_none() set the model", {
  expect_equal(build_example_job()$data$load_vari, 1)
  data <- build_example_job(shedding = model_shedding(
    load_variation = load_variation_none()
  ))$data
  expect_equal(data$load_vari, 0)
  expect_length(data$nu_zeta_prior, 0)
})

# the shedding distribution is estimated below, so it is removed from the
# assumptions of the example data
assumptions_no_shedding_dist <- function() {
  assumptions <- ww_assumptions_SARS_CoV_2_Zurich
  assumptions$shedding_dist <- NULL
  assumptions
}

build_shedding_estimate_job <- function(...) {
  build_config_job(list(
    data = ww_data_SARS_CoV_2_Zurich,
    assumptions = assumptions_no_shedding_dist(),
    shedding = model_shedding(
      shedding_dist = shedding_dist_estimate(
        shedding_reference = "symptom_onset", ...
      )
    )
  ))
}

test_that("shedding_dist_estimate() supports an exponential shedding profile", {
  data <- build_shedding_estimate_job(
    shedding_dist_mean_prior_mean = 4,
    shedding_dist_mean_prior_sd = 0.5,
    shedding_dist_cv_prior_mean = 1,
    shedding_dist_cv_prior_sd = 0.1,
    shedding_dist_type = "exponential"
  )$data
  expect_equal(data$shedding_dist_type, 1)
  expect_equal(data$shedding_dist_n, 1)
  # the initial shedding profile is the discretized exponential with the
  # prior mean, truncated at S days
  expect_equal(data$shedding_dist, get_discrete_exponential(4, maxX = data$S))
  expect_length(data$shedding_dist, data$S + 1)
  # an exponential distribution has no cv parameter, and a single prior needs
  # no mixture weights
  expect_length(data$shedding_dist_cv_prior, 0)
  expect_length(data$shedding_dist_weights_prior, 0)
})

test_that("shedding_dist_estimate() supports a log-normal shedding profile", {
  data <- build_shedding_estimate_job(
    shedding_dist_mean_prior_mean = c(4, 5),
    shedding_dist_mean_prior_sd = c(0.5, 0.5),
    shedding_dist_cv_prior_mean = c(0.8, 0.9),
    shedding_dist_cv_prior_sd = c(0.1, 0.1),
    shedding_dist_type = "log-normal"
  )$data
  expect_equal(data$shedding_dist_type, 3)
  expect_equal(data$shedding_dist_n, 2)
  # the initial profile uses the average of the prior means
  expect_equal(
    data$shedding_dist,
    get_discrete_lognormal(unit_mean = 4.5, unit_cv = 0.85, maxX = data$S)
  )
  expect_equal(data$shedding_dist_cv_prior, cbind(c(0.8, 0.9), c(0.1, 0.1)))
  # without prior weights, all priors are weighted equally
  expect_equal(data$shedding_dist_weights_prior, c(1, 1))
})

test_that("shedding_dist_estimate() validates its arguments", {
  valid_priors <- list(
    shedding_dist_mean_prior_mean = c(4, 5),
    shedding_dist_mean_prior_sd = c(0.5, 0.5),
    shedding_dist_cv_prior_mean = c(0.8, 0.9),
    shedding_dist_cv_prior_sd = c(0.1, 0.1)
  )
  build_with <- function(...) {
    args <- utils::modifyList(valid_priors, list(...))
    do.call(build_shedding_estimate_job, args)
  }
  expect_error(
    build_with(shedding_dist_type = "weibull"),
    "`shedding_dist_type` argument is invalid"
  )
  expect_error(build_with(shedding_dist_cv_prior_sd = 0.1), "lengths of the provided priors")
  expect_error(
    build_with(prior_weights = c(1, 2, 3)),
    "`prior_weights` argument must have the same length"
  )
})

test_that("shedding_dist_estimate() rejects an invalid shedding reference", {
  assumptions <- assumptions_no_shedding_dist()
  assumptions$shedding_reference <- NULL
  expect_error(
    build_config_job(list(
      data = ww_data_SARS_CoV_2_Zurich,
      assumptions = assumptions,
      shedding = model_shedding(
        shedding_dist = shedding_dist_estimate(
          shedding_dist_mean_prior_mean = 4,
          shedding_dist_mean_prior_sd = 0.5,
          shedding_dist_cv_prior_mean = 0.8,
          shedding_dist_cv_prior_sd = 0.1,
          shedding_reference = "excretion"
        )
      )
    )),
    "`shedding_reference` argument is invalid"
  )
})

test_that("load_per_case_calibrate() supports custom column names", {
  data <- lapply(
    ww_data_SARS_CoV_2_Zurich[c("measurements", "flows", "cases")], data.table::copy
  )
  data.table::setnames(data$measurements, c("date", "concentration"), c("day", "conc"))
  data.table::setnames(data$flows, c("date", "flow"), c("day", "volume"))
  data.table::setnames(data$cases, c("date", "cases"), c("day", "n"))
  job <- build_config_job(list(
    data = data,
    assumptions = ww_assumptions_SARS_CoV_2_Zurich,
    measurements = model_measurements(
      concentrations = concentrations_observe(date_col = "day", concentration_col = "conc")
    ),
    sewage = model_sewage(flows = flows_observe(date_col = "day", flow_col = "volume")),
    shedding = model_shedding(
      load_per_case = load_per_case_calibrate(date_col = "day", case_col = "n")
    )
  ))
  expect_equal(job$data$load_mean, build_example_job()$data$load_mean)
})

test_that("load_per_case_calibrate() needs observed flows and the case column", {
  expect_error(
    build_example_job(sewage = model_sewage(flows = flows_assume(flow_constant = 1e8))),
    "requires\\s+observed\\s+flows"
  )
  expect_error(
    build_example_job(shedding = model_shedding(
      load_per_case = load_per_case_calibrate(case_col = "n")
    )),
    "provided\\s+cases"
  )
})

test_that("load_per_case_calibrate() reports an unused load per case assumption", {
  assumptions <- ww_assumptions_SARS_CoV_2_Zurich
  assumptions$load_per_case <- 1e11
  res <- build_job_with_messages(list(
    data = ww_data_SARS_CoV_2_Zurich, assumptions = assumptions
  ))
  expect_match(res$messages, "You supplied a `load_per_case` assumption")
  expect_equal(res$job$data$load_mean, build_example_job()$data$load_mean)
})

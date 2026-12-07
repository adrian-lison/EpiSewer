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

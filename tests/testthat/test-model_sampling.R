# Tests for the modeldata set by the components of the sampling module.

test_that("outliers_estimate() sets a GEV prior and inits for each date", {
  job <- build_example_job(sampling = model_sampling(
    outliers = outliers_estimate(
      gev_prior_mu = 0, gev_prior_sigma = 1e-8, gev_prior_xi = 3
    )
  ))
  expect_true(job$data$outliers)
  expect_equal(job$data$epsilon_prior, c(0, 1e-8, 3))
  expect_equal(job$init$epsilon, rep(1e-4, job$data$T))
})

test_that("outliers_none() deactivates the outlier model", {
  job <- build_example_job(sampling = model_sampling(
    outliers = outliers_none()
  ))
  expect_false(job$data$outliers)
  expect_length(job$data$epsilon_prior, 0)
  expect_length(job$init$epsilon, 0)
})

test_that("sample_effects_none() has no covariates", {
  data <- build_example_job()$data
  expect_equal(data$K, 0)
  expect_length(data$X, 0)
})

test_that("sample_effects_estimate_weekday() has one covariate per weekday", {
  data <- build_example_job(sampling = model_sampling(
    sample_effects = sample_effects_estimate_weekday()
  ))$data
  # the first weekday is the baseline
  expect_equal(data$K, 6)
  expect_equal(dim(data$X), c(data$T + data$h, 6))
  expect_true(all(rowSums(data$X) <= 1))
})

test_that("sample_effects_estimate_matrix() uses the design matrix", {
  dates <- ww_data_SARS_CoV_2_Zurich$measurements$date
  n_days <- as.integer(max(dates) - min(dates)) + 1
  design_matrix <- cbind(
    sinus = sin(2 * pi * seq_len(n_days) / 7),
    cosinus = cos(2 * pi * seq_len(n_days) / 7)
  )
  data <- build_example_job(sampling = model_sampling(
    sample_effects = sample_effects_estimate_matrix(
      design_matrix = design_matrix
    )
  ))$data
  expect_equal(data$K, 2)
  expect_equal(unname(data$X), unname(design_matrix))
})

test_that("sample_effects_estimate_matrix() needs a row for each modeled and forecasted day", {
  n_days <- build_example_job()$data$T
  sampling <- model_sampling(sample_effects = sample_effects_estimate_matrix(
    design_matrix = matrix(seq_len(n_days) / n_days, ncol = 1)
  ))
  expect_equal(build_example_job(sampling = sampling)$data$K, 1)
  expect_error(
    build_example_job(
      sampling = sampling, forecast = model_forecast(horizon = horizon_assume(7))
    ),
    "Mismatch: Modeled time period"
  )
})

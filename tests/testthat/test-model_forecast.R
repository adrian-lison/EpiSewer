# Tests for the modeldata set by the components of the forecast module.

test_that("horizon_assume() and horizon_none() set the forecast horizon", {
  job <- build_example_job()
  expect_equal(job$data$h, 0)
  expect_equal(job$metainfo$forecast_horizon, 0)

  job <- build_example_job(forecast = model_forecast(
    horizon = horizon_assume(7)
  ))
  expect_equal(job$data$h, 7)
  expect_equal(job$metainfo$forecast_horizon, 7)
})

test_that("the damping components set the damping of the forecast", {
  expect_equal(build_example_job()$data$forecast_damping, 0.95)
  data <- build_example_job(forecast = model_forecast(
    horizon = horizon_assume(7), damping = damping_assume(damping = 0.9)
  ))$data
  expect_equal(data$forecast_damping, 0.9)
  # without damping, the forecast continues the last trend
  data <- build_example_job(forecast = model_forecast(
    horizon = horizon_assume(7), damping = damping_none()
  ))$data
  expect_equal(data$forecast_damping, 1)
})

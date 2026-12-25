# Tests for the modeldata set by the components of the sewage module. See
# test-flows_observe.R for the imputation of missing flows.

test_that("flows_assume() uses a constant flow for all dates", {
  # calibrating the load per case to case data requires observed flows
  data <- build_example_job(
    sewage = model_sewage(flows = flows_assume(flow_constant = 1e8)),
    shedding = model_shedding(load_per_case = load_per_case_assume(1e11))
  )$data
  expect_equal(data$flow, rep(1e8, data$T + data$h))
})

test_that("flows_observe() uses the observed flows of the modeled dates", {
  job <- build_example_job()
  flows <- ww_data_SARS_CoV_2_Zurich$flows
  modeled <- flows$date >= job$metainfo$T_start_date &
    flows$date <= job$metainfo$T_end_date
  expect_equal(job$data$flow, flows$flow[modeled])
})

test_that("residence_dist_assume() sets the residence time distribution", {
  # by default, the residence time is less than one day
  data <- build_example_job()$data
  expect_equal(data$D, 0)
  expect_equal(data$residence_dist, 1)

  data <- build_example_job(sewage = model_sewage(
    residence_dist = residence_dist_assume(residence_dist = c(0.8, 0.2))
  ))$data
  expect_equal(data$D, 1)
  expect_equal(data$residence_dist, c(0.8, 0.2))
})

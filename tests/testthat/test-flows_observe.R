# partial compilation with the components that flows_observe() depends on
compile_with_flows <- function(flows_component) {
  modeldata_compile(list(
    concentrations_observe(
      measurements = ww_data_SARS_CoV_2_Zurich$measurements[date <= "2022-04-07", ]
    ),
    horizon_assume(horizon = 7),
    flows_component
  ))
}

test_that("flows_observe() throws error when flow is missing on sampled dates", {
  # take 5 dates from the sampled dates
  missing_dates <- ww_data_SARS_CoV_2_Zurich$measurements$date[c(1, 5, 7, 8, 12)]
  flow_missing <- ww_data_SARS_CoV_2_Zurich$flows[!(date %in% missing_dates), ]
  expect_error(
    compile_with_flows(flows_observe(flows = flow_missing)),
    "Missing flow values for the following sampled dates: 2022-01-03,"
  )
})

test_that("flows_observe() imputes flow values missing for unsampled dates", {
  # take 5 unsampled dates
  missing_dates <- 1 + ww_data_SARS_CoV_2_Zurich$measurements$date[c(1, 5, 7, 8, 12)]
  flow_missing <- ww_data_SARS_CoV_2_Zurich$flows[!(date %in% missing_dates), ]
  expect_message(
    md_flow <- compile_with_flows(flows_observe(flows = flow_missing)),
    "EpiSewer will impute missing flow data for 5 unsampled dates"
  )
  expect_equal(
    length(md_flow$flow), md_flow$T + md_flow$h
  )
  expect_true(
    all(!is.na(md_flow$flow))
  )
})

test_that("flows_observe() imputes flow values missing for future dates", {
  # take 5 unsampled dates
  flow_missing <- ww_data_SARS_CoV_2_Zurich$flows[date <= "2022-04-07", ]
  expect_message(
    md_flow <- compile_with_flows(flows_observe(flows = flow_missing)),
    "EpiSewer will impute missing flow data for 7 forecasting dates"
  )
  expect_equal(
    length(md_flow$flow), md_flow$T + md_flow$h
  )
  expect_true(
    all(!is.na(md_flow$flow))
  )
})

test_that("flows_observe() imputes flow values missing for unsampled and future dates", {
  # take 5 unsampled dates
  missing_dates <- 1 + ww_data_SARS_CoV_2_Zurich$measurements$date[c(1, 5, 7, 8, 12)]
  flow_missing <- ww_data_SARS_CoV_2_Zurich$flows[
    !(date %in% missing_dates) & date <= "2022-04-07",
  ]
  expect_message(
    md_flow <- compile_with_flows(flows_observe(flows = flow_missing)),
    "EpiSewer will impute missing flow data for 5 unsampled and 7 forecasting dates"
  )
  expect_equal(
    length(md_flow$flow), md_flow$T + md_flow$h
  )
  expect_true(
    all(!is.na(md_flow$flow))
  )
})

test_that("flows_observe() only accepts duplicate dates with identical flows", {
  flows <- data.table::copy(ww_data_SARS_CoV_2_Zurich$flows)
  md_flow <- compile_with_flows(flows_observe(flows = flows))
  md_duplicates <- compile_with_flows(flows_observe(flows = rbind(flows, flows[1:5])))
  expect_equal(md_duplicates$flow, md_flow$flow)
  ambiguous <- rbind(flows, data.table::copy(flows)[1, flow := flow + 1])
  expect_error(
    compile_with_flows(flows_observe(flows = ambiguous)),
    "duplicate dates with different values"
  )
})

test_that("flows_observe() rejects zero flows and missing columns", {
  flows <- data.table::copy(ww_data_SARS_CoV_2_Zurich$flows)
  expect_error(
    compile_with_flows(flows_observe(flows = flows, flow_col = "volume")),
    "provided flow"
  )
  flows[3, flow := 0]
  expect_error(
    compile_with_flows(flows_observe(flows = flows)),
    "must not contain zero flows"
  )
})

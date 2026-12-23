# Print methods of jobs and results ----

# a job without fitting, and result objects assembled from it
example_job <- function(...) {
  suppressWarnings(suppressMessages(EpiSewer(
    data = ww_data_SARS_CoV_2_Zurich,
    assumptions = ww_assumptions_SARS_CoV_2_Zurich,
    run_fit = FALSE,
    ...
  )))
}

example_result <- function(job, ...) {
  structure(c(list(job = job), list(...)), class = c("EpiSewerJobResult", "list"))
}

# same structure as returned by the diagnostic_summary() method of cmdstanr
example_diagnostics <- function(divergent = 0, treedepth = 0, ebfmi = 0.5) {
  list(
    num_divergent = c(divergent, 0),
    num_max_treedepth = c(treedepth, 0),
    ebfmi = c(ebfmi, 0.5)
  )
}

example_runtime <- function() {
  list(total = 12.3, chains = data.frame(chain_id = 1:2))
}

test_that("print.EpiSewerJob() summarizes period and observations", {
  job <- example_job()$job
  out <- paste(capture.output(print(job)), collapse = "\n")
  expect_match(out, job$job_name, fixed = TRUE)
  expect_match(out, paste0(
    "Time period: ", job$metainfo$T_start_date, " to ", job$metainfo$T_end_date
  ))
  expect_match(out, paste0(
    "Observations: ", job$data$n_measured, " measurements on ",
    length(unique(job$data$sample_to_date)), " days"
  ))
  expect_no_match(out, "Forecast horizon")
})

test_that("print.EpiSewerJob() reports the forecast horizon", {
  job <- example_job(forecast = model_forecast(horizon = horizon_assume(7)))$job
  out <- paste(capture.output(print(job)), collapse = "\n")
  expect_match(out, "Forecast horizon: 7 days")
})

test_that("print.EpiSewerJobResult() reports perfect diagnostics", {
  job <- example_job()$job
  res <- example_result(job, runtime = example_runtime(), diagnostics = example_diagnostics())
  out <- paste(capture.output(print(res)), collapse = "\n")
  expect_match(out, "Model fitted in 12 seconds \\(2 chains")
  expect_match(out, "All diagnostics are perfect")
})

test_that("print.EpiSewerJobResult() reports sampling problems", {
  job <- example_job()$job
  res <- example_result(
    job,
    runtime = example_runtime(),
    diagnostics = example_diagnostics(divergent = 3, treedepth = 2, ebfmi = 0.1)
  )
  out <- paste(capture.output(print(res)), collapse = "\n")
  expect_match(out, "Divergent transitions: 3")
  expect_match(out, "Maximum treedepth reached: 2")
  expect_match(out, "E-BFMI problems: 1")
  expect_no_match(out, "All diagnostics are perfect")
})

test_that("print.EpiSewerJobResult() works if the E-BFMI is not available", {
  job <- example_job()$job
  res <- example_result(
    job,
    runtime = example_runtime(), diagnostics = example_diagnostics(ebfmi = NA)
  )
  expect_output(print(res), "Model fitted in 12 seconds")
})

test_that("print.EpiSewerJobResult() reports a failed fit", {
  job <- example_job()$job
  res <- example_result(job, errors = c("first error", "second error"))
  out <- paste(capture.output(print(res)), collapse = "\n")
  expect_match(out, "Model fitting failed:\n  first error\n  second error")
  expect_match(out, "\\$sampler_output")
})

# Plausibility checks of the crude infection curve ----

# the crude infection curve is the crude load curve divided by the load per
# case, so an implausible load per case leads to implausible infection numbers
build_job_with_load_per_case <- function(load_per_case) {
  build_job_with_messages(list(
    data = ww_data_SARS_CoV_2_Zurich,
    assumptions = ww_assumptions_SARS_CoV_2_Zurich,
    shedding = model_shedding(
      load_per_case = load_per_case_assume(load_per_case = load_per_case)
    )
  ))
}

test_that("far too few infections are an error", {
  expect_error(
    build_job_with_load_per_case(1e18),
    "estimated number of infections will be too low"
  )
})

test_that("few infections give a message", {
  res <- build_job_with_load_per_case(1e14)
  expect_match(res$messages, "estimated number of infections will be quite low")
})

test_that("extremely many infections give a message", {
  res <- build_job_with_load_per_case(1e7)
  expect_match(res$messages, "estimated number of infections will be extremely high")
})

test_that("a plausible load per case gives no warning about infection numbers", {
  res <- build_job_with_load_per_case(1e11)
  expect_no_match(res$messages, "estimated number of infections")
})

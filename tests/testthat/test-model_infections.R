# Tests for the modeldata set by the components of the infections module.

test_that("each Rt model sets its model id and smoothing components", {
  # expected R_model id and the R_use_* flags that are TRUE
  rt_models <- list(
    gp = list(R_estimate_gp(), 5, "R_use_gp"),
    rw = list(R_estimate_rw(), 0, "R_use_ets"),
    ets = list(R_estimate_ets(), 0, "R_use_ets"),
    splines = list(R_estimate_splines(), 1, c("R_use_bs", "R_use_bs2")),
    changepoint_splines = list(
      R_estimate_changepoint_splines(), 3, c("R_use_bs", "R_use_scp")
    ),
    smooth_derivative = list(R_estimate_smooth_derivative(), 4, "R_use_bs"),
    piecewise = list(R_estimate_piecewise(), 2, "R_use_scp")
  )
  use_flags <- c("R_use_gp", "R_use_ets", "R_use_bs", "R_use_bs2", "R_use_scp")

  for (name in names(rt_models)) {
    data <- build_example_job(
      infections = model_infections(R = rt_models[[name]][[1]])
    )$data
    expect_equal(data$R_model, rt_models[[name]][[2]], info = name)
    used <- use_flags[vapply(use_flags, function(f) data[[f]], logical(1))]
    expect_setequal(used, rt_models[[name]][[3]])
  }
})

test_that("each seeding model sets its model id", {
  seeding_models <- list(
    list(seeding_estimate_constant(), 0),
    list(seeding_estimate_rw(), 1),
    list(seeding_estimate_growth(), 2)
  )
  for (seeding in seeding_models) {
    data <- build_example_job(
      infections = model_infections(seeding = seeding[[1]])
    )$data
    expect_equal(data$seeding_model, seeding[[2]])
  }
})

test_that("infection_noise_none() deactivates the infection noise", {
  job <- build_example_job()
  expect_true(job$data$I_sample)
  expect_length(job$init$I, job$metainfo$length_I)

  job <- build_example_job(infections = model_infections(
    infection_noise = infection_noise_none()
  ))
  expect_false(job$data$I_sample)
  expect_false(job$data$I_overdispersion)
  expect_length(job$init$I, 0)
})

test_that("non-detects at the start extend the seeding phase", {
  # measurements during the first three weeks are all non-detects, which is
  # longer than the maximum generation time
  measurements <- data.table::copy(ww_data_influenza_Zurich$measurements)
  measurements[date <= min(date) + 20, concentration := 0]
  data <- sewer_data(
    measurements = measurements, flows = ww_data_influenza_Zurich$flows
  )

  extended <- build_job_with_messages(list(
    data = data, assumptions = ww_assumptions_influenza_Zurich,
    measurements = influenza_measurements()
  ))
  job <- extended$job
  expect_gt(job$data$se, 0)
  expect_gt(job$metainfo$date_triple_detect, job$metainfo$T_start_date)
  expect_equal(job$metainfo$length_seeding, job$data$G + job$data$se)
  expect_equal(
    job$metainfo$length_R_modeled, job$metainfo$length_R - job$data$se
  )
  expect_match(
    extended$messages, "Due to non-detects at the start",
    fixed = TRUE
  )

  not_extended <- build_job_with_messages(list(
    data = data, assumptions = ww_assumptions_influenza_Zurich,
    measurements = influenza_measurements(),
    infections = model_infections(seeding = seeding_estimate_rw(extend = FALSE))
  ))
  expect_equal(not_extended$job$data$se, 0)
  expect_no_match(
    not_extended$messages, "Due to non-detects at the start",
    fixed = TRUE
  )
})

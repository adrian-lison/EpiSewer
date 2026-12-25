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

# Link functions ----

build_R_job <- function(R) {
  build_example_job(infections = model_infections(R = R))
}

test_that("the scaled logit link passes R_max and the logistic parameters to Stan", {
  data <- build_R_job(R_estimate_gp(link = "scaled_logit", R_max = 4))$data
  a_k <- logistic_find_a_k(4)
  expect_equal(data$R_link, c(1, 4, a_k$a, a_k$k))
})

test_that("the inverse softplus link is the default", {
  data <- build_R_job(R_estimate_gp())$data
  expect_equal(data$R_link, c(0, 4, 0, 0))
})

test_that("invalid link functions and too small R_max are rejected", {
  expect_error(
    build_R_job(R_estimate_gp(link = "scaled_logit", R_max = 2)),
    "maximum R value greater or equal to 3"
  )
  expect_error(
    build_R_job(R_estimate_gp(link = "probit")),
    "'probit' is not a valid link function"
  )
})

# Seeding intercept prior ----

# builds a job with a random walk seeding and records the warnings
build_seeding_job <- function(...) {
  warnings <- character(0)
  job <- withCallingHandlers(
    suppressMessages(EpiSewer(
      data = ww_data_SARS_CoV_2_Zurich,
      assumptions = ww_assumptions_SARS_CoV_2_Zurich,
      infections = model_infections(seeding = seeding_estimate_rw(...)),
      run_fit = FALSE
    )$job),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(
    prior = job$data$iota_log_seed_intercept_prior,
    cases_crude = job$metainfo$initial_cases_crude,
    warnings = gsub("\\s+", " ", paste(warnings, collapse = " "))
  )
}

test_that("both seeding quantiles define a log-normal intercept prior", {
  res <- build_seeding_job(intercept_prior_q5 = 10, intercept_prior_q95 = 100)
  # the prior is specified on the log scale, so the quantiles are recovered
  # by exponentiating the normal quantiles
  expect_equal(
    exp(qnorm(c(0.05, 0.95), res$prior[1], res$prior[2])), c(10, 100),
    tolerance = 1e-6
  )
  expect_equal(res$warnings, "")
})

test_that("very low seeding quantiles give a warning", {
  res <- build_seeding_job(intercept_prior_q5 = 0.5, intercept_prior_q95 = 1.5)
  expect_match(res$warnings, "5% quantile \\(`intercept_prior_q5`\\) is very low")
  expect_match(res$warnings, "95% quantile \\(`intercept_prior_q95`\\) is very low")
})

test_that("a single seeding quantile is combined with the crude estimate", {
  res <- build_seeding_job(intercept_prior_q5 = 5)
  expect_equal(res$warnings, "")
  # the median of the prior stays at the crude estimate of initial cases
  expect_equal(exp(res$prior[1]), res$cases_crude, tolerance = 1e-6)
  expect_equal(exp(qnorm(0.05, res$prior[1], res$prior[2])), 5, tolerance = 1e-6)

  res <- build_seeding_job(intercept_prior_q95 = 1e6)
  expect_equal(res$warnings, "")
  expect_equal(exp(res$prior[1]), res$cases_crude, tolerance = 1e-6)
  expect_equal(exp(qnorm(0.95, res$prior[1], res$prior[2])), 1e6, tolerance = 1e-6)
})

test_that("a single seeding quantile that conflicts with the crude estimate moves the median", {
  res <- build_seeding_job(intercept_prior_q5 = 1e6)
  expect_match(res$warnings, "lower quantile \\(`intercept_prior_q5=1e\\+06`\\)")
  # the median is set to two times the 5% quantile
  expect_equal(exp(res$prior[1]), 2e6, tolerance = 1e-6)

  res <- build_seeding_job(intercept_prior_q95 = 3)
  expect_match(res$warnings, "upper quantile \\(`intercept_prior_q95=3`\\)")
  # the median is set to half of the 95% quantile
  expect_equal(exp(res$prior[1]), 1.5, tolerance = 1e-6)
})

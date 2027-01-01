# summarize_fit() ----

# The summaries are tested on a mock fit, in which all draws are identical and
# follow known infection and Rt trajectories. This allows to compare the
# summaries with their exact values.

# minimal stand-in for a cmdstanr fit, using the same value for all draws
mock_fit <- function(values, ndraws = 4) {
  draws <- do.call(cbind, lapply(names(values), function(variable) {
    x <- values[[variable]]
    matrix(
      rep(x, each = ndraws),
      nrow = ndraws,
      dimnames = list(NULL, paste0(variable, "[", seq_along(x), "]"))
    )
  }))
  draws <- posterior::as_draws_array(draws)
  list(
    draws = function(variables, format = "array") {
      res <- posterior::subset_draws(draws, variable = variables)
      if (format == "df") posterior::as_draws_df(res) else res
    },
    summary = function(variables, ...) {
      posterior::summarise_draws(
        posterior::subset_draws(draws, variable = variables), ...
      )
    }
  )
}

# summarize a mock fit with an oscillating growth rate, optionally with
# estimated outliers `epsilon` for each day and a seeding extension `se`
summarize_mock_fit <- function(epsilon = NULL, se = 0) {
  job <- build_example_job()
  data <- job$data
  data$K <- 0 # no sample effects
  data$se <- se
  data$outliers <- !is.null(epsilon)
  n_infections <- data$L + data$S + data$D + data$T
  n_measured <- data$T

  truth <- data.table::data.table(
    date = seq(job$metainfo$T_end_date, by = "-1 day", length.out = n_infections)
  )[order(date)]
  truth[, growth_rate := 0.1 * cos(2 * pi * seq_len(n_infections) / 60)]
  truth[, infections := 1000 * exp(cumsum(growth_rate))]
  # Rt is modeled from day G + 1 onwards
  truth[, R := ifelse(seq_len(n_infections) > data$G, 1 + growth_rate, NA)]

  values <- list(
    R = truth[!is.na(R), R],
    iota = truth$infections,
    I = truth$infections,
    pi_log = rep(0, n_measured),
    kappa_log = rep(0, n_measured),
    predicted_concentration = rep(1, n_measured),
    predicted_concentration_norm = rep(1, n_measured)
  )
  values$epsilon <- epsilon
  list(
    summary = summarize_fit(mock_fit(values), data, job$metainfo),
    truth = truth, metainfo = job$metainfo, data = data
  )
}

test_that("the summarized growth rate follows the infections without delay", {
  res <- summarize_mock_fit()
  estimated <- merge(
    res$summary$growth_rate[!is.na(median), c("date", "median")],
    res$truth,
    by = "date"
  )
  expect_gt(nrow(estimated), 50)
  # the growth rate oscillates between -0.1 and 0.1
  expect_lt(mean(abs(estimated$median - estimated$growth_rate)), 0.005)
  # the estimates agree better with the true growth rate than with a shifted one
  errors <- sapply(-5:5, function(delay) {
    delayed <- data.table::shift(res$truth$growth_rate, delay)
    names(delayed) <- res$truth$date
    mean(abs(estimated$median - delayed[as.character(estimated$date)]), na.rm = TRUE)
  })
  expect_equal((-5:5)[which.min(errors)], 0)
})

test_that("the summarized doubling time is consistent with the growth rate", {
  summary <- summarize_mock_fit()$summary
  expect_equal(summary$doubling_time$median, log(2) / summary$growth_rate$median)
})

test_that("dates before the first measurement are flagged as seeding", {
  res <- summarize_mock_fit()
  # the first measurement is later than the first two generation times
  expect_gt(res$metainfo$T_start_date, min(res$truth$date) + 2 * res$data$G)
  for (variable in c("R", "infections", "growth_rate", "doubling_time", "samples")) {
    summary <- res$summary[[variable]]
    expect_equal(summary$seeding, summary$date < res$metainfo$T_start_date, info = variable)
  }
})

test_that("a seeding phase that ends after the first measurement is fully flagged", {
  res <- summarize_mock_fit(se = 30)
  seeding_end <- min(res$truth$date) + 2 * res$data$G + 30
  expect_gt(seeding_end, res$metainfo$T_start_date)
  expect_equal(res$summary$R$seeding, res$summary$R$date < seeding_end)
})

test_that("days_growing counts the days since Rt was last below one", {
  res <- summarize_mock_fit()
  growing <- merge(res$summary$days_growing, res$truth[!is.na(R)], by = "date")
  # the start of the first growth period is unknown
  growing <- growing[cumsum(R <= 1) > 0]
  expected <- growing[, if (R[1] > 1) seq_len(.N) else rep(0L, .N), by = rleid(R > 1)]$V1
  expect_gt(max(expected), 14)
  expect_equal(as.numeric(growing$median), as.numeric(expected))
  # all draws are identical, so the probabilities are either zero or one
  expect_equal(growing$at_least_7, as.numeric(expected >= 7))
  expect_equal(growing$at_least_14, as.numeric(expected >= 14))
})

test_that("potential outliers among the most recent measurements give a warning", {
  n_measured <- build_example_job()$data$T
  epsilon <- rep(0, n_measured)
  epsilon[1] <- 5
  expect_no_warning(res <- summarize_mock_fit(epsilon))
  expect_equal(res$summary$outliers[(is_outlier), date], res$metainfo$T_start_date)
  epsilon[n_measured] <- 5
  expect_warning(summarize_mock_fit(epsilon), "most recent 7 measurements could be an outlier")
})

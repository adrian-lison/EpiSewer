# mark_outlier_spikes_median() ----

make_measurements <- function(n = 60, seed = 1) {
  set.seed(seed)
  data.frame(
    date = as.Date("2024-01-01") + 0:(n - 1),
    concentration = 100 + rnorm(n, 0, 2)
  )
}

test_that("mark_outlier_spikes_median() flags an isolated spike", {
  skip_if_not_installed("dplyr")
  skip_if_not_installed("zoo")
  df <- make_measurements()
  df$concentration[30] <- 1000
  res <- mark_outlier_spikes_median(df, concentration, date)
  expect_s3_class(res, "data.frame")
  expect_true("is_outlier" %in% names(res))
  expect_equal(nrow(res), nrow(df))
  expect_true(res$is_outlier[30])
  # no other measurement is flagged
  expect_equal(sum(res$is_outlier, na.rm = TRUE), 1)
  # the helper columns are removed again
  expect_false(any(c("rolling_median", "rolling_mad", "lower_rolling_mad") %in% names(res)))
})

test_that("mark_outlier_spikes_median() flags nothing in a calm series", {
  skip_if_not_installed("dplyr")
  skip_if_not_installed("zoo")
  res <- mark_outlier_spikes_median(make_measurements(), concentration, date)
  expect_equal(sum(res$is_outlier, na.rm = TRUE), 0)
})

test_that("mark_outlier_spikes_median() handles replicates per day", {
  skip_if_not_installed("dplyr")
  skip_if_not_installed("zoo")
  df <- make_measurements()
  df2 <- rbind(df, transform(df, concentration = concentration + 1))
  df2$concentration[df2$date == as.Date("2024-01-30")] <- c(1000, 1001)
  res <- mark_outlier_spikes_median(df2, concentration, date)
  expect_equal(nrow(res), nrow(df2))
  expect_true(all(res$is_outlier[df2$date == as.Date("2024-01-30")]))
})

test_that("mark_outlier_spikes_median() is more sensitive with a lower threshold", {
  skip_if_not_installed("dplyr")
  skip_if_not_installed("zoo")
  df <- make_measurements()
  df$concentration[30] <- 112
  strict <- mark_outlier_spikes_median(df, concentration, date, threshold_factor = 50)
  loose <- mark_outlier_spikes_median(df, concentration, date, threshold_factor = 1)
  expect_lte(sum(strict$is_outlier, na.rm = TRUE), sum(loose$is_outlier, na.rm = TRUE))
})

# suggest_load_per_case() ----

make_case_data <- function(n = 40, load_per_case = 1000, flow = 50) {
  dates <- as.Date("2024-01-01") + 0:(n - 1)
  cases <- 10 + 5 * sin(seq_len(n) / 4) + seq_len(n) / 4
  list(
    cases = data.frame(date = dates, cases = cases),
    measurements = data.frame(
      date = dates, concentration = load_per_case * cases / flow
    ),
    flows = data.frame(date = dates, flow = flow)
  )
}

test_that("suggest_load_per_case() recovers the load per case without shifts", {
  d <- make_case_data(load_per_case = 1000, flow = 50)
  res <- suggest_load_per_case(
    d$measurements, d$cases,
    flows = d$flows, measurement_shift = 0, shift_weights = 1,
    signif_fig = 6
  )
  expect_equal(res, 1000)
})

test_that("suggest_load_per_case() shifts by days if samples are not taken daily", {
  d <- make_case_data(load_per_case = 1000, flow = 50)
  # concentrations lag behind cases by three days, sampled every third day
  m <- d$measurements
  m$date <- m$date + 3
  m <- m[seq(1, nrow(m), by = 3), ]
  res <- suggest_load_per_case(
    m, d$cases,
    flow_constant = 50, measurement_shift = 3, shift_weights = 1,
    signif_fig = 6
  )
  expect_equal(res, 1000)
})

test_that("suggest_load_per_case() works with a constant flow", {
  d <- make_case_data(load_per_case = 1000, flow = 50)
  res <- suggest_load_per_case(
    d$measurements, d$cases,
    flow_constant = 50, measurement_shift = 0, shift_weights = 1,
    signif_fig = 6
  )
  expect_equal(res, 1000)
})

test_that("suggest_load_per_case() accounts for ascertainment and rounds", {
  d <- make_case_data(load_per_case = 1000, flow = 50)
  res <- suggest_load_per_case(
    d$measurements, d$cases,
    flows = d$flows, measurement_shift = 0, shift_weights = 1,
    ascertainment_prop = 0.5, signif_fig = 6
  )
  # if only half of the infections are reported, the load per infection halves
  expect_equal(res, 500)
  rounded <- suggest_load_per_case(d$measurements, d$cases, flows = d$flows)
  expect_equal(rounded, signif(rounded, 2))
  expect_equal(rounded, 1000, tolerance = 0.3)
})

test_that("suggest_load_per_case() averages replicates and supports custom columns", {
  d <- make_case_data(load_per_case = 1000, flow = 50)
  m <- rbind(d$measurements, d$measurements)
  names(m) <- c("day", "conc")
  names(d$cases) <- c("day", "n")
  names(d$flows) <- c("day", "q")
  res <- suggest_load_per_case(
    m, d$cases,
    flows = d$flows,
    date_col = "day", concentration_col = "conc", case_col = "n", flow_col = "q",
    measurement_shift = 0, shift_weights = 1, signif_fig = 6
  )
  expect_equal(res, 1000)
})

test_that("suggest_load_per_case() validates its input", {
  d <- make_case_data()
  expect_error(
    suggest_load_per_case(d$measurements[, "date", drop = FALSE], d$cases, flows = d$flows),
    "provided measurements"
  )
  expect_error(
    suggest_load_per_case(d$measurements, d$cases[, "date", drop = FALSE], flows = d$flows),
    "provided cases"
  )
  expect_error(
    suggest_load_per_case(d$measurements, d$cases, flows = d$flows[, "date", drop = FALSE]),
    "provided flows"
  )
  expect_error(
    suggest_load_per_case(d$measurements, d$cases),
    "Please supply one of the following"
  )
  expect_error(
    suggest_load_per_case(d$measurements, d$cases, flows = d$flows, ascertainment_prop = 0),
    "between 0 and 1"
  )
  expect_error(
    suggest_load_per_case(d$measurements, d$cases, flows = d$flows, ascertainment_prop = 1.5),
    "between 0 and 1"
  )
})

test_that("suggest_load_per_case() warns if flows and flow_constant are both given", {
  d <- make_case_data()
  expect_warning(
    suggest_load_per_case(
      d$measurements, d$cases,
      flows = d$flows, flow_constant = 10
    ),
    "Only the `flows` argument will be used"
  )
})

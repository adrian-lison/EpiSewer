# get_load_curve_crude() ----

# a synthetic time series of daily measurements with constant flow
crude_load_curve <- function(concentrations, ..., flow = 10) {
  n <- length(concentrations)
  get_load_curve_crude(
    measured_concentrations = concentrations,
    measure_to_sample = seq_len(n),
    sample_to_date = seq_len(n),
    flow = rep(flow, n),
    total_delay_dist = c(0, 0, 0, 1), # a fixed delay of three days
    T_start_date = as.Date("2024-01-01"),
    ...
  )
}

test_that("get_load_curve_crude() shifts a constant load back by the total delay", {
  res <- crude_load_curve(rep(5, 30))
  # the smoothed load equals concentration times flow
  expect_equal(res$load, rep(50, nrow(res)), tolerance = 1e-6)
  # the curve covers the measured period, shifted back by three days
  expect_equal(range(res$date_index), c(1 - 3, 30))
  expect_equal(min(res$date), as.Date("2024-01-01") - 1 + (1 - 3))
})

test_that("get_load_curve_crude() counts consecutive detects", {
  conc <- rep(5, 30)
  conc[c(10, 20, 21)] <- 0
  res <- crude_load_curve(conc, impute_zero = 1)
  observed <- res[!is.na(detect)]
  expect_equal(sum(!observed$detect), 3)
  # before the first non-detect, there are nine detects in a row
  expect_equal(observed$detect_next_n[1], 9)
  expect_equal(observed$detect_next_n[10], 0)
})

test_that("get_load_curve_crude() drops or imputes zero measurements", {
  conc <- rep(5, 30)
  conc[20:22] <- 0
  # by default, zeros are dropped and the gap is interpolated
  dropped <- crude_load_curve(conc)
  expect_true(all(is.finite(dropped$load)))
  # imputed zeros pull the smoothed load down around the non-detects
  imputed <- crude_load_curve(conc, impute_zero = 1)
  runs <- crude_load_curve(conc, impute_zero = 1, impute_zero_runs = TRUE)
  expect_true(all(is.finite(imputed$load)))
  at_zeros <- dropped$date_index %in% 20:22
  expect_true(all(imputed$load[at_zeros] < dropped$load[at_zeros]))
  # within a run of zeros, the imputed value decreases with the run length,
  # so the load is even lower than with a constant imputed value
  expect_true(all(runs$load[at_zeros] <= imputed$load[at_zeros] + 1e-8))
})

test_that("get_load_curve_crude() works without interpolation", {
  conc <- rep(5, 30)
  res <- crude_load_curve(conc, interpolate = FALSE)
  expect_equal(res$load, rep(50, nrow(res)), tolerance = 1e-6)
})

test_that("get_load_curve_crude() rejects invalid values for impute_zero", {
  expect_error(crude_load_curve(rep(5, 30), impute_zero = -1), "must be NA or a positive number")
})

test_that("get_load_curve_crude() can plot the smoothed curve", {
  pdf(NULL)
  on.exit(dev.off())
  expect_no_error(crude_load_curve(rep(5, 30), plot_smoothed_curve = TRUE))
})

# rename_intervals_plotting() ----

example_intervals <- function() {
  data.table::data.table(
    lower_0.95 = 0, lower_0.5 = 1, upper_0.5 = 2, upper_0.95 = 3
  )
}

test_that("rename_intervals_plotting() assigns inner and outer intervals in any order", {
  for (intervals in list(c(0.5, 0.95), c(0.95, 0.5))) {
    res <- rename_intervals_plotting(example_intervals(), intervals)
    expect_equal(
      as.list(res),
      list(lower_outer = 0, lower_inner = 1, upper_inner = 2, upper_outer = 3)
    )
  }
})

test_that("rename_intervals_plotting() rejects unavailable or invalid intervals", {
  expect_error(
    rename_intervals_plotting(example_intervals(), c(0.5, 0.8)),
    "Cannot plot specified intervals: 50% and 80%"
  )
  expect_error(
    rename_intervals_plotting(example_intervals(), c(50, 95)),
    "between 0 and 1"
  )
})

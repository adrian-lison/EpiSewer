test_that("fence() clips values to bounds", {
  expect_equal(fence(c(-5, 0, 5, 10), LB = 0, UB = 6), c(0, 0, 5, 6))
  expect_equal(fence(c(-5, 5)), c(-5, 5))
  expect_equal(fence(c(-5, 5), UB = 0), c(-5, 0))
})

test_that("compareNA() treats NA pairs as equal and other NA comparisons as FALSE", {
  expect_equal(
    compareNA(c(1, NA, 3, NA, 5), c(1, NA, 4, 2, NA)),
    c(TRUE, TRUE, FALSE, FALSE, FALSE)
  )
})

test_that("weighted.median() respects weights", {
  expect_equal(weighted.median(c(1, 2, 3), c(1, 1, 1)), 2)
  # 10 carries 5/7 of the weight, so it is the weighted median
  expect_equal(weighted.median(c(1, 2, 10), c(1, 1, 5)), 10)
  expect_equal(weighted.median(c(10, 2, 1), c(5, 1, 1)), 10) # order independent
  expect_equal(weighted.median(c(1, 2, 3), c(10, 1, 1)), 1)
  # selects the value where the cumulative weight first reaches 0.5
  expect_equal(weighted.median(c(1, 2, 3, 4), c(1, 2, 3, 4)), 3)
  # with a tie at exactly half the weight, the lower median is returned
  expect_equal(weighted.median(c(1, 2, 3, 4), c(1, 1, 1, 1)), 2)
})

test_that("rep_each_v() repeats with vectorized each", {
  expect_equal(rep_each_v(1:3, c(1, 2, 0)), c(1, 2, 2))
  expect_equal(
    unname(rep_each_v(c("a", "b"), c(2, 3))), c("a", "a", "b", "b", "b")
  )
})

test_that("list_except() drops named elements", {
  l <- list(a = 1, b = 2, c = 3)
  expect_equal(list_except(l, "b"), list(a = 1, c = 3))
  expect_equal(list_except(l, c("a", "c")), list(b = 2))
  expect_equal(list_except(l, "z"), l)
})

# Knots ----

test_that("place_knots_partial_window() spreads knots over the window", {
  expect_equal(place_knots_partial_window(6), c(2, 4, 6))
  expect_equal(place_knots_partial_window(7), c(2, 4, 7))
  expect_equal(place_knots_partial_window(8), c(2, 5, 8))
  # window shorter than number of knots is extended
  expect_equal(place_knots_partial_window(1), c(1, 2, 3))
})

test_that("place_knots() returns sorted interior knots within boundary knots", {
  k <- place_knots(
    50,
    forecast_horizon = 7, knot_distance = 7, partial_window = 6,
    partial_generation = 3
  )
  expect_named(k, c("interior", "boundary"))
  expect_false(is.unsorted(k$interior, strictly = TRUE))
  expect_equal(k$boundary[1], 0)
  expect_gt(k$boundary[2], max(k$interior))
  expect_gt(min(k$interior), k$boundary[1])
})

test_that("place_knots() with fix_forecast places forecast knots near the present", {
  k <- place_knots(
    50,
    forecast_horizon = 7, knot_distance = 7, partial_window = 6,
    partial_generation = 3, fix_forecast = TRUE
  )
  expect_true(all(c(51, 52) %in% k$interior))
  expect_equal(k$boundary[2], max(k$interior) + 1)
  # a short horizon still gets at least three days of forecast knots
  k0 <- place_knots(
    50,
    forecast_horizon = 0, knot_distance = 7, partial_window = 6,
    partial_generation = 3, fix_forecast = TRUE
  )
  expect_equal(max(k0$interior), 53)
})

test_that("place_knots() validates its input", {
  expect_error(place_knots(50, 7, 1, 6, 3), "Knot distance")
  expect_error(place_knots(50, 7, 7, 0, 3), "partial_window")
  expect_error(place_knots(5, 7, 7, 6, 3), "too short")
})

# Regression ----

test_that("get_regression_linear_trend() reproduces lm() slopes", {
  x <- 1:6
  y <- c(2.1, 3.9, 6.2, 7.8, 10.1, 12.2)
  expect_equal(
    as.vector(get_regression_linear_trend(x) %*% y),
    unname(coef(lm(y ~ x))["x"])
  )
  w <- c(0.1, 0.1, 0.1, 0.2, 0.2, 0.3)
  expect_equal(
    as.vector(get_regression_linear_trend(x, weights = w) %*% y),
    unname(coef(lm(y ~ x, weights = w))["x"])
  )
})

test_that("get_regression_linear_trend() checks weights", {
  expect_error(get_regression_linear_trend(1:5, weights = 1:3), "do not match")
})

# Logistic ----

test_that("logistic() and logistic_deriv() are consistent", {
  x <- c(-1, 0, 1, 2)
  c0 <- 3
  a <- 2
  k <- 1.2
  expect_equal(logistic(0, c0, a, k), c0 / (1 + a))
  expect_equal(logistic(100, c0, a, k), c0, tolerance = 1e-6)
  eps <- 1e-6
  numeric_deriv <- (logistic(x + eps, c0, a, k) - logistic(x - eps, c0, a, k)) / (2 * eps)
  expect_equal(logistic_deriv(x, c0, a, k), numeric_deriv, tolerance = 1e-5)
})

test_that("logistic_find_a_k() yields R = 1 at x = 1 with unit slope", {
  for (c_max in c(3, 4, 6, 10)) {
    p <- logistic_find_a_k(c_max)
    expect_equal(logistic(1, c_max, p$a, p$k), 1, tolerance = 1e-3)
    expect_equal(logistic_deriv(1, c_max, p$a, p$k), 1, tolerance = 1e-3)
  }
})

test_that("logistic_find_k() solves the unit slope equation", {
  k <- logistic_find_k(a = 8.96, c = 3)
  expect_equal(logistic_deriv(1, 3, 8.96, k), 1, tolerance = 1e-2)
})

# CLI ----

test_that("cli_help() builds a help link", {
  expect_equal(cli_help("EpiSewer"), "{.help [EpiSewer()](EpiSewer::EpiSewer)}")
  expect_equal(
    cli_help("EpiSewer", label = "the main function"),
    "{.help [the main function](EpiSewer::EpiSewer)}"
  )
  # cli appends the parentheses, so the rendered topic has exactly one pair
  withr::local_options(cli.hyperlink = FALSE, cli.hyperlink_help = FALSE)
  expect_match(cli::format_inline(cli_help("sewer_compile")), "EpiSewer::sewer_compile\\(\\)`")
  expect_no_match(cli::format_inline(cli_help("sewer_compile")), "\\(\\)\\(\\)")
})

# Sparse matrices ----

test_that("extract_sparse_parts() returns the CSR representation", {
  skip_if_not_installed("Matrix")
  m <- matrix(c(1, 0, 2, 0, 0, 3), nrow = 2, byrow = TRUE)
  parts <- extract_sparse_parts(m)
  expect_equal(parts$w, c(1, 2, 3))
  expect_equal(parts$v, c(1L, 3L, 3L))
  expect_equal(parts$u, c(1L, 3L, 4L))
  # sparse input of a different class gives the same result
  expect_equal(extract_sparse_parts(Matrix::Matrix(m, sparse = TRUE)), parts)
  expect_equal(extract_sparse_parts(methods::as(m, "RsparseMatrix")), parts)
})

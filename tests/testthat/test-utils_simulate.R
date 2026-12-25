test_that("holt_damped_process() without trend only follows the weighted cumulated noise", {
  noise <- c(0.1, -0.2, 0.3)
  y <- holt_damped_process(c(1, 0.5), alpha = 0.5, beta_star = 0.5, phi = 0, noise, 0)
  expect_length(y, length(noise) + 1)
  # for phi = 0 there is no trend, and the level follows the cumulated past noise weighted by alpha
  eps <- c(0, noise)
  level <- 1 + 0.5 * c(0, cumsum(eps[1:3]))
  expect_equal(y, level + eps)
})

test_that("holt_damped_process() is constant without noise and trend", {
  y <- holt_damped_process(c(2, 0), 0.3, 0.3, 0.9, rep(0, 5), 0)
  expect_equal(y, rep(2, 6))
})

test_that("holt_damped_process() propagates a trend", {
  # an undamped trend without noise leads to growth with a positive slope
  y <- holt_damped_process(c(1, 0.5), 0.3, 0.3, 1, rep(0, 5), 0)
  expect_true(all(diff(y) > 0))
  # damped trend grows more slowly than the undamped one
  y_damped <- holt_damped_process(c(1, 0.5), 0.3, 0.3, 0.5, rep(0, 5), 0)
  expect_lt(y_damped[6], y[6])
})

test_that("holt_damped_process() is deterministic for fixed inputs", {
  args <- list(c(1, 0.5), 0.5, 0.5, 0.8, c(0.1, -0.2, 0.3), 0)
  expect_equal(do.call(holt_damped_process, args), do.call(holt_damped_process, args))
})

test_that("holt_damped_process() integrates for higher difference orders", {
  noise <- c(0.1, -0.2, 0.3)
  # for first order, the zero-order process is cumulated over the differences
  y1 <- holt_damped_process(c(1, 0.5, 0.1), 0.5, 0.5, 0.8, noise, 1)
  diffs <- holt_damped_process(c(0.5, 0.1), 0.5, 0.5, 0.8, noise, 0)
  expect_equal(y1, cumsum(c(1, diffs)))
  # second order
  y2 <- holt_damped_process(c(1, 0.5, 0.1, 0), 0.5, 0.5, 0.8, noise, 2)
  expect_equal(
    y2,
    cumsum(c(1, holt_damped_process(c(0.5, 0.1, 0), 0.5, 0.5, 0.8, noise, 1)))
  )
  # without noise and with zero start differences, the series stays constant
  expect_equal(
    holt_damped_process(c(3, 0, 0), 0.5, 0.5, 0.8, rep(0, 4), 1),
    rep(3, 6)
  )
})

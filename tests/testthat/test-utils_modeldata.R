# set_prior_trunc_normal() ----

test_that("set_prior_trunc_normal() uses mu and sigma directly", {
  p <- set_prior_trunc_normal("x", mu = 1, sigma = 0.5)
  expect_equal(p$dist, "truncated-normal")
  expect_equal(p$params, list(mu = 1, sigma = 0.5))
})

test_that("set_prior_trunc_normal() derives sigma from the two-sigma range", {
  p <- set_prior_trunc_normal("x", mu = 1, two_sigma = 2)
  expect_equal(p$params, list(mu = 1, sigma = 1))
})

test_that("set_prior_trunc_normal() matches the quantiles of the truncated normal", {
  p <- set_prior_trunc_normal("x", q5 = 1, q95 = 3)
  mu <- p$params$mu
  sigma <- p$params$sigma
  # quantile function of a normal distribution truncated below zero
  qtrunc <- function(q) {
    p0 <- pnorm(0, mu, sigma)
    qnorm(p0 + q * (1 - p0), mu, sigma)
  }
  expect_equal(qtrunc(c(0.05, 0.95)), c(1, 3), tolerance = 1e-4)
})

test_that("set_prior_trunc_normal() validates its arguments", {
  expect_error(set_prior_trunc_normal("x", q5 = 3, q95 = 1), "must be smaller than the upper")
  expect_error(set_prior_trunc_normal("x"), "mu must be supplied")
  expect_error(set_prior_trunc_normal("x", mu = 1), "Either sigma or two_sigma")
})

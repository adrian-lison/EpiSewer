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

test_that("set_prior_trunc_normal() warns if the quantiles cannot be matched", {
  expect_warning(
    set_prior_trunc_normal("x", q5 = 1e-4, q95 = 1000),
    "could not be exactly calibrated"
  )
})

test_that("find_mu_sigma_truncnorm() handles equal and invalid quantiles", {
  expect_equal(find_mu_sigma_truncnorm(3, 3), list(mu = 3, sigma = 0))
  expect_error(find_mu_sigma_truncnorm(3, 1), "quantiles are invalid")
})

test_that("set_prior_normal() supports the two-sigma range and checks quantiles", {
  expect_equal(set_prior_normal("x", mu = 1, two_sigma = 4)$params$sigma, 2)
  expect_error(set_prior_normal("x", q5 = 2, q95 = 1), "must be smaller than")
})

test_that("set_prior_normal_log() derives sigma from the maximum factor", {
  prior <- set_prior_normal_log("x", unit_median = 10, unit_factor = 2)
  # the factor corresponds to two standard deviations on the log scale
  expect_equal(prior$params$mu + 2 * prior$params$sigma, log(20))
  expect_error(set_prior_normal_log("x", unit_median = 10), "one additional argument")
  expect_error(set_prior_normal_log("x", unit_q5 = 1), "both `unit_q5` and")
})

# component_functions() ----

test_that("component_functions() lists the modeling functions of a component", {
  expect_equal(
    component_functions("LOD"),
    c("LOD_none()", "LOD_assume()", "LOD_estimate_dPCR()")
  )
  # internal functions ending with an underscore are not listed
  expect_false("noise_estimate_()" %in% component_functions("noise"))
  expect_error(component_functions("unknown"), "No valid component provided")
})

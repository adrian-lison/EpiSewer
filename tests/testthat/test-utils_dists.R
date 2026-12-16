# Exponential ----

test_that("get_discrete_exponential() returns a valid PMF", {
  p <- get_discrete_exponential(exponential_mean = 3)
  expect_equal(sum(p), 1)
  expect_true(all(p >= 0))
  # the last bin holds less than 0.5% of the mass by construction
  expect_lt(p[length(p)], 0.005)
  # an exponential distribution decreases monotonically
  expect_true(all(diff(p[-length(p)]) <= 0))
})

test_that("get_discrete_exponential() respects maxX", {
  p <- get_discrete_exponential(exponential_mean = 3, maxX = 5)
  expect_length(p, 6)
  expect_equal(sum(p), 1)
  expect_true(all(p >= 0))
})

test_that("get_discrete_exponential() assigns each day the mass of its interval", {
  # bin k holds P(k <= X < k + 1), and the last bin holds P(X >= maxX)
  p <- get_discrete_exponential(exponential_mean = 3, maxX = 5)
  rate <- 1 / 3
  expect_equal(p, c(pexp(1:5, rate) - pexp(0:4, rate), 1 - pexp(5, rate)))
})

test_that("get_discrete_exponential() informs if 100 days are not enough", {
  expect_message(
    p <- get_discrete_exponential(exponential_mean = 100),
    "Maximum length of distribution was set to 100"
  )
  expect_length(p, 101)
})

# Gamma parameterization ----

test_that("Gamma parameter conversions are consistent", {
  m <- 5
  s <- 2
  shape <- get_gamma_shape_alternative(m, s)
  rate <- get_gamma_rate_alternative(m, s)
  scale <- get_gamma_scale_alternative(m, s)
  expect_equal(shape, 6.25)
  expect_equal(rate, 1.25)
  expect_equal(scale, 1 / rate)
  expect_equal(shape / rate, m)
  expect_equal(get_gamma_mean_alternative(shape, scale), m)
  expect_equal(get_gamma_sd_alternative(shape, scale), s)
})

# Discretized gamma ----

test_that("get_discrete_gamma() returns a valid PMF", {
  p <- get_discrete_gamma(gamma_mean = 5, gamma_sd = 2)
  expect_equal(sum(p), 1)
  expect_true(all(p >= 0))
  expect_lt(p[length(p)], 0.005 + 1e-8)
  # bins are indexed by the floor of the delay, so the mean is about 0.5 lower
  expect_equal(dist_mean(p), 5 - 0.5, tolerance = 0.01)
})

test_that("get_discrete_gamma() assigns each day the mass of its interval", {
  # bin k holds P(k <= X < k + 1), and the last bin holds P(X >= maxX)
  p <- get_discrete_gamma(gamma_shape = 6.25, gamma_rate = 1.25, maxX = 10)
  cdf <- function(x) pgamma(x, shape = 6.25, rate = 1.25)
  expect_equal(p, c(cdf(1:10) - cdf(0:9), 1 - cdf(10)))
})

test_that("get_discrete_gamma() parameterizations agree", {
  ref <- get_discrete_gamma(gamma_mean = 5, gamma_sd = 2, maxX = 20)
  expect_equal(
    get_discrete_gamma(gamma_mean = 5, gamma_cv = 0.4, maxX = 20), ref
  )
  expect_equal(
    get_discrete_gamma(gamma_shape = 6.25, gamma_rate = 1.25, maxX = 20), ref
  )
  expect_equal(
    get_discrete_gamma(gamma_shape = 6.25, gamma_scale = 0.8, maxX = 20), ref
  )
})

test_that("get_discrete_gamma() handles include_zero and maxX", {
  with_zero <- get_discrete_gamma(gamma_mean = 5, gamma_sd = 2, maxX = 15)
  expect_length(with_zero, 16)
  without_zero <- get_discrete_gamma(
    gamma_mean = 5, gamma_sd = 2, maxX = 15, include_zero = FALSE
  )
  expect_length(without_zero, 15)
  expect_equal(sum(without_zero), 1)
  # first bin combines days 0 and 1
  expect_equal(without_zero[1], sum(with_zero[1:2]))
})

test_that("get_discrete_gamma() can print parameters", {
  expect_output(
    get_discrete_gamma(gamma_shape = 2, gamma_rate = 1, print_params = TRUE),
    "Shape = 2 \\| Rate = 1"
  )
})

test_that("get_discrete_gamma() rejects incomplete parameterizations", {
  expect_error(get_discrete_gamma(), "No valid combination")
  expect_error(get_discrete_gamma(gamma_mean = 5), "No valid combination")
  expect_error(
    get_discrete_gamma(gamma_shape = 2), "No valid combination"
  )
})

test_that("get_discrete_gamma() informs if 100 days are not enough", {
  expect_message(
    p <- get_discrete_gamma(gamma_mean = 100, gamma_sd = 50),
    "Maximum length of distribution was set to 100"
  )
  expect_length(p, 101)
})

# Shifted gamma ----

test_that("get_discrete_gamma_shifted() returns a PMF starting at one with the given mean", {
  p <- get_discrete_gamma_shifted(gamma_mean = 5, gamma_sd = 2)
  expect_equal(sum(p), 1)
  expect_true(all(p >= 0))
  # index 1 corresponds to a delay of one day, so the mean is sum(k * p)
  expect_equal(dist_mean(p, include_zero = FALSE), 5, tolerance = 0.01)
})

test_that("get_discrete_gamma_shifted() validates input", {
  expect_error(
    get_discrete_gamma_shifted(gamma_mean = 1, gamma_sd = 1),
    "gamma_mean must be >1"
  )
  expect_error(
    get_discrete_gamma_shifted(gamma_mean = 5, gamma_sd = -1),
    "gamma_sd must be >=0"
  )
})

# Log-normal parameterization ----

test_that("Log-normal mu and sigma from mean and sd recover the moments", {
  mu <- get_lognormal_mu_alternative(unit_mean = 4, unit_sd = 2)
  sigma <- get_lognormal_sigma_alternative(
    mu,
    unit_mean = 4, unit_sd = 2
  )
  # the moments of the log-normal recover the inputs
  expect_equal(exp(mu + sigma^2 / 2), 4)
  expect_equal(
    sqrt((exp(sigma^2) - 1) * exp(2 * mu + sigma^2)), 2
  )
})

test_that("get_lognormal_mu_alternative() works from quantiles", {
  mu <- get_lognormal_mu_alternative(unit_q5 = 1, unit_q95 = 9)
  expect_equal(mu, log(3), tolerance = 1e-6) # geometric mean of q5 and q95
})

test_that("get_lognormal_mu_alternative() validates input", {
  expect_error(get_lognormal_mu_alternative(), "must be supplied")
  expect_error(get_lognormal_mu_alternative(unit_mean = 3), "must be supplied")
  expect_error(
    get_lognormal_mu_alternative(unit_q5 = 9, unit_q95 = 1),
    "must not be larger"
  )
})

test_that("get_lognormal_sigma_alternative() works from quantiles", {
  mu <- log(3)
  sigma95 <- get_lognormal_sigma_alternative(mu, unit_q95 = 9)
  expect_equal(qlnorm(0.95, mu, sigma95), 9, tolerance = 1e-6)
  sigma5 <- get_lognormal_sigma_alternative(mu, unit_q5 = 1)
  expect_equal(qlnorm(0.05, mu, sigma5), 1, tolerance = 1e-6)
  expect_equal(sigma95, sigma5, tolerance = 1e-6)
})

test_that("get_lognormal_sigma_alternative() warns if both quantiles given", {
  expect_warning(
    s <- get_lognormal_sigma_alternative(log(3), unit_q5 = 1, unit_q95 = 9),
    "using only `unit_q95`"
  )
  expect_equal(s, get_lognormal_sigma_alternative(log(3), unit_q95 = 9))
})

test_that("get_lognormal_sigma_alternative() validates input", {
  expect_error(get_lognormal_sigma_alternative(0), "must be supplied")
  expect_error(
    get_lognormal_sigma_alternative(log(3), unit_q95 = 1),
    "must not be less than"
  )
  expect_error(
    get_lognormal_sigma_alternative(log(3), unit_q5 = 10),
    "must not be greater than"
  )
})

# Discretized log-normal ----

test_that("get_discrete_lognormal() returns a valid PMF", {
  p <- get_discrete_lognormal(meanlog = 1, sdlog = 0.5)
  expect_equal(sum(p), 1)
  expect_true(all(p >= 0))
  expect_lt(p[length(p)], 0.005 + 1e-8)
})

test_that("get_discrete_lognormal() parameterizations agree", {
  mu <- get_lognormal_mu_alternative(unit_mean = 4, unit_sd = 2)
  sigma <- get_lognormal_sigma_alternative(mu, unit_mean = 4, unit_sd = 2)
  ref <- get_discrete_lognormal(meanlog = mu, sdlog = sigma, maxX = 20)
  expect_equal(
    get_discrete_lognormal(unit_mean = 4, unit_sd = 2, maxX = 20), ref
  )
  expect_equal(
    get_discrete_lognormal(unit_mean = 4, unit_cv = 0.5, maxX = 20), ref
  )
  # bins are indexed by the floor of the delay, so the mean is about 0.5 lower
  expect_equal(dist_mean(ref), 4 - 0.5, tolerance = 0.01)
})

test_that("get_discrete_lognormal() assigns each day the mass of its interval", {
  # bin k holds P(k <= X < k + 1), and the last bin holds P(X >= maxX)
  p <- get_discrete_lognormal(meanlog = 1, sdlog = 0.5, maxX = 10)
  cdf <- function(x) plnorm(x, meanlog = 1, sdlog = 0.5)
  expect_equal(p, c(cdf(1:10) - cdf(0:9), 1 - cdf(10)))
  # without zero, the first bin holds P(X < 2)
  p1 <- get_discrete_lognormal(meanlog = 1, sdlog = 0.5, maxX = 10, include_zero = FALSE)
  expect_equal(p1, c(cdf(2), cdf(3:10) - cdf(2:9), 1 - cdf(10)))
})

test_that("get_discrete_lognormal() handles include_zero and maxX", {
  with_zero <- get_discrete_lognormal(1, 0.5, maxX = 15)
  expect_length(with_zero, 16)
  without_zero <- get_discrete_lognormal(
    1, 0.5,
    maxX = 15, include_zero = FALSE
  )
  expect_length(without_zero, 15)
  expect_equal(sum(without_zero), 1)
  expect_equal(without_zero[1], sum(with_zero[1:2]))
})

test_that("get_discrete_lognormal() can print parameters", {
  expect_output(
    get_discrete_lognormal(1, 0.5, print_params = TRUE),
    "meanlog = 1 \\| sdlog = 0.5"
  )
})

test_that("get_discrete_lognormal() informs if 100 days are not enough", {
  expect_message(
    p <- get_discrete_lognormal(unit_mean = 100, unit_sd = 100),
    "Maximum length of distribution was set to 100"
  )
  expect_length(p, 101)
})

# Truncated normal ----

test_that("trunc_normal_mean() behaves as expected", {
  expect_equal(trunc_normal_mean(3, 0), 3)
  # far from zero, truncation has no effect
  expect_equal(trunc_normal_mean(10, 1), 10, tolerance = 1e-6)
  # truncation below zero raises the mean
  expect_gt(trunc_normal_mean(0, 1), 0)
  expect_equal(trunc_normal_mean(0, 1), sqrt(2 / pi))
})

# Beta ----

test_that("Beta parameter conversions recover mean and sd", {
  a <- get_beta_alpha_alternative(0.3, 0.1)
  b <- get_beta_beta_alternative(0.3, 0.1)
  expect_equal(a / (a + b), 0.3)
  expect_equal(sqrt(a * b / ((a + b)^2 * (a + b + 1))), 0.1)
})

test_that("check_beta_alternative() validates parameters", {
  expect_silent(check_beta_alternative(0.3, 0.1))
  expect_silent(check_beta_alternative(0, 0))
  expect_silent(check_beta_alternative(1, 0))
  expect_error(check_beta_alternative(0.3, 0.5), "Invalid beta distribution")
  expect_error(check_beta_alternative(1.5, 0.1), "Invalid beta distribution")
  expect_error(check_beta_alternative(0.3, -0.1), "Invalid beta distribution")
})

# Exponential-Gamma ----

test_that("qexpgamma() returns named, increasing quantiles", {
  q <- qexpgamma(c(0.05, 0.5, 0.95), shape = 3, scale = 2)
  expect_named(q, c("5%", "50%", "95%"))
  expect_true(all(diff(q) > 0))
  # quantile function of the Lomax distribution with shape 3 and scale 2
  p <- c(0.05, 0.5, 0.95)
  expect_equal(unname(q), round(2 * ((1 - p)^(-1 / 3) - 1), 3))
})

# Validation ----

test_that("check_dist() accepts valid distributions", {
  expect_no_warning(d <- check_dist(c(0.2, 0.3, 0.5)))
  expect_equal(d, c(0.2, 0.3, 0.5))
})

test_that("check_dist() pads short distributions", {
  expect_equal(check_dist(c(0.5, 0.5), min_length = 4), c(0.5, 0.5, 0, 0))
})

test_that("check_dist() warns and normalizes if probabilities do not sum to 1", {
  expect_warning(
    d <- check_dist(c(1, 1, 2)),
    "does not sum to 1"
  )
  expect_equal(d, c(0.25, 0.25, 0.5))
})

test_that("check_dist() rejects invalid distributions", {
  expect_error(check_dist("a"), "not a numeric vector")
  expect_error(check_dist(c(-0.1, 1.1)), "negative entries")
})

# Mean ----

test_that("dist_mean() respects include_zero", {
  d <- c(0.25, 0.5, 0.25)
  expect_equal(dist_mean(d), 1)
  expect_equal(dist_mean(d, include_zero = FALSE), 2)
})

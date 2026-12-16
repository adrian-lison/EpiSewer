# Stan model digest ----

test_that("the shipped Stan digest matches the Stan source files", {
  # the digest is checked against docker images before fitting, so it must be
  # regenerated with write_stan_digest() whenever the Stan code changes
  stan_folder <- system.file("stan", package = "EpiSewer")
  shipped <- readLines(file.path(stan_folder, "stan_digest.txt"))
  expect_equal(get_stan_files_digest(modelfolder = stan_folder), shipped)
})

test_that("the Stan digest changes when an included file changes", {
  stan_folder <- system.file("stan", package = "EpiSewer")
  tmp <- withr::local_tempdir()
  file.copy(stan_folder, tmp, recursive = TRUE)
  tmp_folder <- file.path(tmp, basename(stan_folder))
  before <- get_stan_files_digest(modelfolder = tmp_folder)
  included <- list.files(file.path(tmp_folder, "functions"), full.names = TRUE)[1]
  write("// modified", file = included, append = TRUE)
  expect_false(get_stan_files_digest(modelfolder = tmp_folder) == before)
})

# fit_stan() ----

# minimal stand-ins for a cmdstanr model, used to test the error handling
# without fitting
mock_stanmodel <- function(sample) {
  list(sample = sample, pathfinder = sample)
}

test_that("fit_stan() returns the errors if sampling fails", {
  model <- mock_stanmodel(function(...) stop("sampler crashed"))
  expect_warning(
    res <- fit_stan(model, list(), fit_method = "mcmc"),
    "There was an error while fitting the model"
  )
  expect_named(res, c("errors", "sampler_output"))
  expect_match(conditionMessage(res$errors), "sampler crashed")
  expect_null(res$sampler_output)
})

test_that("fit_stan() reports sampler errors silently if requested", {
  model <- mock_stanmodel(function(...) stop("sampler crashed"))
  expect_no_warning(res <- fit_stan(model, list(), fit_method = "pathfinder", silent = TRUE))
  expect_match(conditionMessage(res$errors), "sampler crashed")
})

test_that("fit_stan() returns warnings of the sampler as errors", {
  model <- mock_stanmodel(function(...) {
    warning("chain 1 failed")
    list(output = function() "sampler log")
  })
  expect_warning(
    res <- fit_stan(model, list(), fit_method = "mcmc"),
    "Only the model input is returned"
  )
  expect_equal(res$errors, "chain 1 failed")
  expect_equal(res$sampler_output, "sampler log")
})

test_that("fit_stan() rejects unknown sampler types", {
  model <- mock_stanmodel(function(...) NULL)
  expect_warning(
    res <- fit_stan(model, list(), fit_method = "laplace"),
    "Unknown sampler type"
  )
})

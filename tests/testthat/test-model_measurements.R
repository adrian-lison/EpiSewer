# Tests for the components of the measurements module. The first part checks
# the modeldata set by each component, the second part the errors and notes
# shown to users when the observation type, the dPCR noise model, the total
# partition counts, or the LOD model are inconsistent.

# Build the job for the influenza example data without suppressing messages.
build_influenza_job <- function(measurements) {
  EpiSewer(
    data = ww_data_influenza_Zurich,
    assumptions = ww_assumptions_influenza_Zurich,
    measurements = measurements,
    run_fit = FALSE
  )$job
}

# Error message with normalized whitespace, because cli may wrap long lines.
build_error <- function(measurements) {
  err <- tryCatch(
    suppressWarnings(suppressMessages(build_influenza_job(measurements))),
    error = function(e) e
  )
  if (!inherits(err, "error")) {
    return(NA_character_)
  }
  gsub("\\s+", " ", conditionMessage(err))
}

partitions_observe <- function(total_partitions_col = "total_droplets") {
  concentrations_observe_partitions(
    positive_partitions_col = "positive_droplets",
    total_partitions_col = total_partitions_col,
    replicate_col = "replicate_id"
  )
}

# Modeldata of the components ---------------------------------------------

test_that("noise_estimate() uses a gamma distribution with constant cv", {
  data <- build_example_job()$data
  expect_equal(data$cv_type, 0)
  expect_equal(data$obs_dist, match_obs_dist("gamma"))
  expect_false(data$pr_noise)
})

test_that("noise_estimate_constant_var() uses the given distribution", {
  data <- build_example_job(measurements = model_measurements(
    noise = noise_estimate_constant_var(
      distribution = "log-normal", warn = FALSE
    )
  ))$data
  expect_equal(data$cv_type, 2)
  expect_equal(data$obs_dist, match_obs_dist("log-normal"))
})

test_that("noise_estimate_dPCR() with fixed assay parameters is binomial", {
  job <- build_example_job(
    measurements = influenza_measurements(
      noise = noise_estimate_dPCR(replicates = TRUE),
      LOD = LOD_estimate_dPCR()
    ),
    pathogen = "influenza"
  )
  expect_equal(job$data$cv_type, 1)
  expect_true(job$data$pr_noise)
  # with fixed partition numbers and conversion factor, the concentrations
  # imply the number of positive partitions
  expect_equal(job$data$obs_dist, match_obs_dist("binomial (implied)"))
  expect_length(job$init$concentration_with_noise_raw, job$data$n_measured)
})

test_that("noise_estimate_dPCR_params() approximates with a gamma", {
  job <- build_example_job(
    measurements = influenza_measurements(
      noise = noise_estimate_dPCR_params(),
      LOD = LOD_estimate_dPCR()
    ),
    pathogen = "influenza"
  )
  expect_equal(job$data$cv_type, 1)
  # with estimated partition numbers, the number of positive partitions is
  # unknown, so the concentrations are modeled with a continuous distribution
  expect_equal(job$data$obs_dist, match_obs_dist("gamma"))
  expect_length(job$init$concentration_with_noise_raw, 0)
})

test_that("concentrations_observe_partitions() models positive partitions", {
  data <- build_example_job(
    measurements = influenza_measurements(
      concentrations = partitions_observe(),
      noise = noise_estimate_dPCR(total_partitions_observe = TRUE),
      LOD = LOD_estimate_dPCR()
    ),
    pathogen = "influenza"
  )$data
  expect_equal(data$obs_dist, match_obs_dist("binomial"))
  expect_true(data$total_partitions_observe)
  expect_length(data$dPCR_total_partitions, data$n_measured)
  expect_length(data$positive_partitions, data$n_measured)
})

test_that("the expected LOD scale uses observed or assumed partitions", {
  # the scale is the expected number of partitions times the expected
  # conversion factor times the median number of averaged measurements
  expected_conversion <- function(data) mean(data$nu_upsilon_c_prior[1:2])

  observed <- build_example_job(
    measurements = influenza_measurements(
      concentrations = concentrations_observe(
        replicate_col = "replicate_id", total_partitions_col = "total_droplets"
      ),
      noise = noise_estimate_dPCR_params(total_partitions_observe = TRUE),
      LOD = LOD_estimate_dPCR()
    ),
    pathogen = "influenza"
  )
  data <- observed$data
  expect_true(data$total_partitions_observe)
  expect_length(data$dPCR_total_partitions, data$n_measured)
  expect_equal(
    observed$metainfo$LOD_expected_scale,
    median(data$dPCR_total_partitions) * expected_conversion(data) *
      median(data$n_averaged)
  )

  assumed <- build_example_job(
    measurements = influenza_measurements(
      noise = noise_estimate_dPCR_params(),
      LOD = LOD_estimate_dPCR()
    ),
    pathogen = "influenza"
  )
  data <- assumed$data
  expect_false(data$total_partitions_observe)
  expect_length(data$dPCR_total_partitions, 0)
  expected_partitions <- mean(data$max_partitions_prior[1:2]) *
    (1 - plogis(data$partition_loss_mu_prior[1]))
  expect_equal(
    assumed$metainfo$LOD_expected_scale,
    expected_partitions * expected_conversion(data) * median(data$n_averaged)
  )
})

test_that("the expected LOD scale is set for observed positive partitions", {
  # the binomial partition model implicitly models non-detects, so the
  # expected LOD scale must be available although LOD_model is 0
  job <- build_example_job(
    measurements = influenza_measurements(
      concentrations = partitions_observe(),
      noise = noise_estimate_dPCR(total_partitions_observe = TRUE),
      LOD = LOD_estimate_dPCR()
    ),
    pathogen = "influenza"
  )
  data <- job$data
  expect_equal(data$LOD_model, 0)
  expect_equal(data$obs_dist, match_obs_dist("binomial"))
  expect_equal(
    job$metainfo$LOD_expected_scale,
    median(data$dPCR_total_partitions) * mean(data$nu_upsilon_c_prior[1:2]) *
      median(data$n_averaged)
  )
  expect_false(is.na(job$metainfo$LOD_expected_scale))
})

test_that("LOD_none() and LOD_estimate_dPCR() set the LOD model", {
  expect_equal(build_example_job()$data$LOD_model, 0)
  data <- build_example_job(
    measurements = influenza_measurements(
      noise = noise_estimate_dPCR(),
      LOD = LOD_estimate_dPCR()
    ),
    pathogen = "influenza"
  )$data
  expect_equal(data$LOD_model, 2)
})

test_that("LOD_assume() derives the LOD scale from limit and probability", {
  data <- build_example_job(measurements = model_measurements(
    LOD = LOD_assume(limit = 2.5, prob = 0.95)
  ))$data
  expect_equal(data$LOD_model, 1)
  # a measurement at the limit is detected with the given probability
  expect_equal(data$LOD_scale, -log(1 - 0.95) / 2.5)
})

# Errors and notes for inconsistent specifications -------------------------

test_that("total_partitions_observe = TRUE requires a total partitions column", {
  msg <- build_error(model_measurements(
    concentrations = concentrations_observe(replicate_col = "replicate_id"),
    noise = noise_estimate_dPCR(total_partitions_observe = TRUE),
    LOD = LOD_estimate_dPCR()
  ))
  expect_match(
    msg, "You specified `total_partitions_observe = TRUE`, but this requires",
    fixed = TRUE
  )
})

test_that("partition observations without total partitions are an error", {
  msg <- build_error(model_measurements(
    concentrations = partitions_observe(total_partitions_col = NULL),
    noise = noise_estimate_dPCR(total_partitions_observe = FALSE),
    LOD = LOD_estimate_dPCR()
  ))
  expect_match(
    msg, paste(
      "You specified `total_partitions_observe = FALSE`, but total",
      "partition counts are required"
    ),
    fixed = TRUE
  )
})

test_that("partition observations use available total partitions", {
  # total_partitions_observe = FALSE is overridden for partition observations
  # if the total partition counts are available
  job <- suppressWarnings(suppressMessages(build_influenza_job(
    model_measurements(
      concentrations = partitions_observe(),
      noise = noise_estimate_dPCR(total_partitions_observe = FALSE),
      LOD = LOD_estimate_dPCR()
    )
  )))
  expect_true(job$data$total_partitions_observe)
  expect_gt(length(job$data$dPCR_total_partitions), 0)
})

test_that("an unused total partitions column is reported", {
  measurements <- model_measurements(
    concentrations = concentrations_observe(
      replicate_col = "replicate_id", total_partitions_col = "total_droplets"
    ),
    noise = noise_estimate_dPCR(total_partitions_observe = FALSE),
    LOD = LOD_estimate_dPCR()
  )
  msgs <- build_job_with_messages(list(
    data = ww_data_influenza_Zurich,
    assumptions = ww_assumptions_influenza_Zurich,
    measurements = measurements
  ))$messages
  expect_match(msgs, "so this column is currently ignored", fixed = TRUE)
})

test_that("partition observations require a dPCR noise model", {
  msg <- build_error(model_measurements(
    concentrations = partitions_observe(),
    noise = noise_estimate(),
    LOD = LOD_estimate_dPCR()
  ))
  expect_match(
    msg, "the noise model is not compatible with this observation type",
    fixed = TRUE
  )
})

test_that("partition observations cannot be combined with LOD_none()", {
  msg <- build_error(model_measurements(
    concentrations = partitions_observe(),
    noise = noise_estimate_dPCR(total_partitions_observe = TRUE),
    LOD = LOD_none()
  ))
  expect_match(msg, "non-detects (zero positive partitions) must be", fixed = TRUE)
  expect_match(msg, "LOD_estimate_dPCR()", fixed = TRUE)
})

# Input validation of the concentration measurements ----

# example data without measurements, so that measurements can be passed
# directly to concentrations_observe()
data_without_measurements <- function() {
  data <- ww_data_SARS_CoV_2_Zurich
  data$measurements <- NULL
  data
}

build_concentrations_job <- function(concentrations) {
  data <- if (is.null(concentrations$args$measurements)) {
    ww_data_SARS_CoV_2_Zurich
  } else {
    data_without_measurements()
  }
  build_config_job(list(
    data = data,
    assumptions = ww_assumptions_SARS_CoV_2_Zurich,
    measurements = model_measurements(concentrations = concentrations)
  ))
}

measurements_sars <- function() {
  data.table::copy(ww_data_SARS_CoV_2_Zurich$measurements)
}

test_that("concentrations_observe() requires an integer composite window", {
  expect_error(
    concentrations_observe(composite_window = 1.5),
    "must be a positive integer"
  )
  expect_error(
    concentrations_observe(composite_window = 0),
    "must be a positive integer"
  )
})

test_that("concentrations_observe() checks the measurement columns and rows", {
  expect_error(
    build_concentrations_job(concentrations_observe(
      measurements = measurements_sars(), concentration_col = "conc"
    )),
    "following columns must be present"
  )
  expect_error(
    build_concentrations_job(concentrations_observe(
      measurements = measurements_sars()[0]
    )),
    "contains no measurements"
  )
})

test_that("duplicated dates require a replicate column", {
  m <- measurements_sars()
  expect_error(
    build_concentrations_job(concentrations_observe(measurements = rbind(m, m[1]))),
    "Duplicated dates found"
  )
})

test_that("n_averaged can be given as a column, a scalar, or a vector", {
  m <- measurements_sars()
  m[, n_avg := 2]
  data <- build_concentrations_job(concentrations_observe(
    measurements = m, n_averaged_col = "n_avg"
  ))$data
  expect_equal(data$n_averaged, rep(2, data$n_measured))

  data <- build_concentrations_job(concentrations_observe(n_averaged = 3))$data
  expect_equal(data$n_averaged, rep(3, data$n_measured))

  n <- data$n_measured
  data <- build_concentrations_job(concentrations_observe(n_averaged = seq_len(n)))$data
  expect_equal(data$n_averaged, seq_len(n))
})

test_that("invalid n_averaged specifications are rejected", {
  m <- measurements_sars()
  m[, n_avg := 2]
  m[which(!is.na(concentration))[1], n_avg := NA]
  expect_error(
    build_concentrations_job(concentrations_observe(
      measurements = m, n_averaged_col = "n_avg"
    )),
    "contains missing values"
  )
  expect_error(
    build_concentrations_job(concentrations_observe(n_averaged = c(1, 2))),
    "length of `n_averaged` must be either 1 or equal to the"
  )
})

test_that("LOD_estimate_dPCR() requires a dPCR noise model", {
  err <- build_error(influenza_measurements(
    noise = noise_estimate(), LOD = LOD_estimate_dPCR()
  ))
  expect_match(err, "you must specify noise")
})

test_that("pre-replicate noise requires replicate measurements", {
  expect_error(
    build_example_job(measurements = model_measurements(
      noise = noise_estimate(replicates = TRUE)
    )),
    "can\\s+only\\s+be\\s+estimated\\s+with\\s+replicate"
  )
})

# match_obs_dist() --------------------------------------------------------

test_that("match_obs_dist() supports aliases and ignores the case", {
  expect_equal(match_obs_dist("lnorm"), match_obs_dist("log-normal"))
  expect_equal(match_obs_dist("LogNormal"), match_obs_dist("log-normal"))
  expect_error(match_obs_dist("weibull"), "following distributions are supported")
})

test_that("match_obs_dist() advises against misspecified distributions", {
  expect_message(dist <- match_obs_dist("truncated_normal"), "biased mean")
  expect_equal(dist, 2)
  expect_message(dist <- match_obs_dist("norm"), "negative concentrations")
  expect_equal(dist, 3)
})

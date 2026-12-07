# Tests for the errors and notes shown to users when the specification of the
# measurements module is inconsistent with regard to the observation type, the
# dPCR noise model, the total partition counts, or the LOD model.

build_job <- function(measurements) {
  EpiSewer(
    data = ww_data_influenza_Zurich,
    assumptions = ww_assumptions_influenza_Zurich,
    measurements = measurements,
    run_fit = FALSE
  )$job
}

# error message with whitespace normalized (cli may wrap long lines)
build_error <- function(measurements) {
  err <- tryCatch(
    suppressWarnings(suppressMessages(build_job(measurements))),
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
  job <- suppressWarnings(suppressMessages(build_job(model_measurements(
    concentrations = partitions_observe(),
    noise = noise_estimate_dPCR(total_partitions_observe = FALSE),
    LOD = LOD_estimate_dPCR()
  ))))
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
  msgs <- character(0)
  withCallingHandlers(
    suppressWarnings(build_job(measurements)),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  msgs <- gsub("\\s+", " ", paste(msgs, collapse = " "))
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

# Battery of model configurations for the contract tests in
# test-model_configs.R.
#
# Each entry is a function without arguments that returns a list of arguments
# for EpiSewer(). Together, the configurations use every model component
# helper at least once, either explicitly or as the default of a module
# (except for the deprecated R_estimate_approx()).

model_config_battery <- function() {
  list(
    # 1: all defaults (concentrations_observe, noise_estimate, LOD_none,
    # outliers_estimate, sample_effects_none, flows_observe, residence default,
    # shedding/incubation assume via symptom_onset, load_per_case_calibrate
    # via cases data, R_estimate_gp, seeding_estimate_rw,
    # infection_noise_estimate, horizon_none, damping default)
    default_sars = function() {
      list(
        data = ww_data_SARS_CoV_2_Zurich,
        assumptions = ww_assumptions_SARS_CoV_2_Zurich
      )
    },

    # 2: dPCR noise with replicates
    dpcr_replicates = function() {
      list(
        data = ww_data_influenza_Zurich,
        assumptions = ww_assumptions_influenza_Zurich,
        measurements = model_measurements(
          concentrations = concentrations_observe(replicate_col = "replicate_id"),
          noise = noise_estimate_dPCR(replicates = TRUE),
          LOD = LOD_estimate_dPCR()
        )
      )
    },

    # 3: dPCR noise with estimated assay params, total partitions observed
    dpcr_params_partitions_observed = function() {
      list(
        data = ww_data_influenza_Zurich,
        assumptions = ww_assumptions_influenza_Zurich,
        measurements = model_measurements(
          concentrations = concentrations_observe(
            replicate_col = "replicate_id",
            total_partitions_col = "total_droplets",
            n_averaged = 2
          ),
          noise = noise_estimate_dPCR_params(total_partitions_observe = TRUE),
          LOD = LOD_estimate_dPCR()
        )
      )
    },

    # 4: dPCR noise with estimated assay params, partition number estimated
    # (max_partitions / partition_loss prior branch)
    dpcr_params_estimated = function() {
      list(
        data = ww_data_influenza_Zurich,
        assumptions = ww_assumptions_influenza_Zurich,
        measurements = model_measurements(
          concentrations = concentrations_observe(replicate_col = "replicate_id"),
          noise = noise_estimate_dPCR_params(),
          LOD = LOD_estimate_dPCR()
        )
      )
    },

    # 5: binomial likelihood on positive partition counts
    partitions_likelihood = function() {
      list(
        data = ww_data_influenza_Zurich,
        assumptions = ww_assumptions_influenza_Zurich,
        measurements = model_measurements(
          concentrations = concentrations_observe_partitions(
            positive_partitions_col = "positive_droplets",
            total_partitions_col = "total_droplets",
            replicate_col = "replicate_id"
          ),
          noise = noise_estimate_dPCR(total_partitions_observe = TRUE),
          LOD = LOD_estimate_dPCR()
        )
      )
    },

    # 6: assumed limit of detection
    lod_assume = function() {
      list(
        data = ww_data_SARS_CoV_2_Zurich,
        assumptions = ww_assumptions_SARS_CoV_2_Zurich,
        measurements = model_measurements(
          LOD = LOD_assume(limit = 2.5, prob = 0.95)
        )
      )
    },

    # 7: constant variance noise, log-normal observation distribution
    constant_var = function() {
      list(
        data = ww_data_SARS_CoV_2_Zurich,
        assumptions = ww_assumptions_SARS_CoV_2_Zurich,
        measurements = model_measurements(
          noise = noise_estimate_constant_var(
            distribution = "log-normal", warn = FALSE
          )
        )
      )
    },

    # 8: ETS Rt model with forecast, no damping
    ets_forecast = function() {
      list(
        data = ww_data_SARS_CoV_2_Zurich,
        assumptions = ww_assumptions_SARS_CoV_2_Zurich,
        infections = model_infections(R = R_estimate_ets()),
        forecast = model_forecast(
          horizon = horizon_assume(7),
          damping = damping_none()
        )
      )
    },

    # 9: random walk Rt model
    rw = function() {
      list(
        data = ww_data_SARS_CoV_2_Zurich,
        assumptions = ww_assumptions_SARS_CoV_2_Zurich,
        infections = model_infections(R = R_estimate_rw())
      )
    },

    # 10: spline Rt model
    splines = function() {
      list(
        data = ww_data_SARS_CoV_2_Zurich,
        assumptions = ww_assumptions_SARS_CoV_2_Zurich,
        infections = model_infections(R = R_estimate_splines())
      )
    },

    # 11: changepoint spline Rt model with damped forecast
    changepoint_splines = function() {
      list(
        data = ww_data_SARS_CoV_2_Zurich,
        assumptions = ww_assumptions_SARS_CoV_2_Zurich,
        infections = model_infections(R = R_estimate_changepoint_splines()),
        forecast = model_forecast(
          horizon = horizon_assume(14),
          damping = damping_assume(damping = 0.9)
        )
      )
    },

    # 12: smooth derivative Rt model
    smooth_derivative = function() {
      list(
        data = ww_data_SARS_CoV_2_Zurich,
        assumptions = ww_assumptions_SARS_CoV_2_Zurich,
        infections = model_infections(R = R_estimate_smooth_derivative())
      )
    },

    # 13: piecewise Rt model
    piecewise = function() {
      list(
        data = ww_data_SARS_CoV_2_Zurich,
        assumptions = ww_assumptions_SARS_CoV_2_Zurich,
        infections = model_infections(R = R_estimate_piecewise())
      )
    },

    # 14: alternative components (assumed flows, weekday sample effects, no
    # outliers, constant seeding, no infection noise, no load variation,
    # residence distribution, shedding referenced by infection)
    alt_components = function() {
      assumptions <- ww_assumptions_SARS_CoV_2_Zurich
      assumptions$shedding_reference <- "infection"
      list(
        data = sewer_data(
          measurements = ww_data_SARS_CoV_2_Zurich$measurements
        ),
        assumptions = assumptions,
        sampling = model_sampling(
          outliers = outliers_none(),
          sample_effects = sample_effects_estimate_weekday()
        ),
        sewage = model_sewage(
          flows = flows_assume(flow_constant = 1e8),
          residence_dist = residence_dist_assume(residence_dist = c(0.8, 0.2))
        ),
        shedding = model_shedding(
          shedding_dist = shedding_dist_assume(
            shedding_dist = ww_assumptions_SARS_CoV_2_Zurich$shedding_dist,
            shedding_reference = "infection"
          ),
          load_variation = load_variation_none()
        ),
        infections = model_infections(
          seeding = seeding_estimate_constant(),
          infection_noise = infection_noise_none()
        )
      )
    },

    # 15: estimated shedding distribution (mixture), growth seeding, assumed
    # load per case, design-matrix sample effects, forecast
    estimate_dists_growth = function() {
      assumptions <- ww_assumptions_influenza_Zurich
      assumptions$shedding_reference <- "symptom_onset"
      assumptions$shedding_dist <- NULL
      measurements <- ww_data_influenza_Zurich$measurements
      T_days <- as.integer(
        max(measurements$date, na.rm = TRUE) -
          min(measurements$date, na.rm = TRUE)
      ) + 1L
      h <- 7L
      day_index <- seq_len(T_days + h)
      design_matrix <- cbind(
        sinus = sin(2 * pi * day_index / 7),
        cosinus = cos(2 * pi * day_index / 7)
      )
      list(
        data = ww_data_influenza_Zurich,
        assumptions = assumptions,
        measurements = model_measurements(
          concentrations = concentrations_observe(replicate_col = "replicate_id")
        ),
        sampling = model_sampling(
          sample_effects = sample_effects_estimate_matrix(
            design_matrix = design_matrix
          )
        ),
        shedding = model_shedding(
          shedding_dist = shedding_dist_estimate(
            shedding_dist_mean_prior_mean = c(0.1, 0.12),
            shedding_dist_mean_prior_sd = c(0.002, 0.001),
            shedding_dist_cv_prior_mean = c(0.5, 0.6),
            shedding_dist_cv_prior_sd = c(0.02, 0.01),
            shedding_dist_type = "gamma",
            shedding_reference = "symptom_onset",
            prior_weights = c(0.7, 0.3),
            weight_alpha = 1
          ),
          incubation_dist = incubation_dist_assume(incubation_dist = c(1)),
          load_per_case = load_per_case_assume(load_per_case = 1e11)
        ),
        infections = model_infections(
          seeding = seeding_estimate_growth()
        ),
        forecast = model_forecast(horizon = horizon_assume(h))
      )
    },

    # 16: calibration to case data, data passed directly to helpers,
    # leading non-detects triggering the seeding extension
    calibrate_cases_direct = function() {
      measurements <- data.table::copy(ww_data_influenza_Zurich$measurements)
      zero_until <- min(measurements$date, na.rm = TRUE) + 13
      measurements[
        date <= zero_until & !is.na(concentration),
        c("concentration", "positive_droplets") := list(0, 0)
      ]
      flows <- ww_data_influenza_Zurich$flows
      cases <- data.frame(
        date = sort(unique(flows$date)),
        cases = 25 + 10 * sin(seq_along(unique(flows$date)) / 20)
      )
      list(
        assumptions = ww_assumptions_influenza_Zurich,
        measurements = model_measurements(
          concentrations = concentrations_observe(
            measurements = measurements,
            replicate_col = "replicate_id"
          )
        ),
        sewage = model_sewage(
          flows = flows_observe(flows = flows)
        ),
        shedding = model_shedding(
          load_per_case = load_per_case_calibrate(cases = cases)
        )
      )
    },

    # 17: estimated exponential shedding profile with a single prior
    shedding_exponential = function() {
      assumptions <- ww_assumptions_SARS_CoV_2_Zurich
      assumptions$shedding_dist <- NULL
      list(
        data = ww_data_SARS_CoV_2_Zurich,
        assumptions = assumptions,
        shedding = model_shedding(
          shedding_dist = shedding_dist_estimate(
            shedding_dist_mean_prior_mean = 4,
            shedding_dist_mean_prior_sd = 0.5,
            shedding_dist_cv_prior_mean = 1,
            shedding_dist_cv_prior_sd = 0.1,
            shedding_dist_type = "exponential",
            shedding_reference = "symptom_onset"
          )
        )
      )
    },

    # 18: estimated log-normal shedding profile with equally weighted priors
    shedding_lognormal = function() {
      assumptions <- ww_assumptions_SARS_CoV_2_Zurich
      assumptions$shedding_dist <- NULL
      list(
        data = ww_data_SARS_CoV_2_Zurich,
        assumptions = assumptions,
        shedding = model_shedding(
          shedding_dist = shedding_dist_estimate(
            shedding_dist_mean_prior_mean = c(4, 5),
            shedding_dist_mean_prior_sd = c(0.5, 0.5),
            shedding_dist_cv_prior_mean = c(0.8, 0.9),
            shedding_dist_cv_prior_sd = c(0.1, 0.1),
            shedding_dist_type = "lognormal",
            shedding_reference = "symptom_onset"
          )
        )
      )
    },

    # 19: scaled logit link for Rt, seeding prior from a single quantile
    scaled_logit_link = function() {
      list(
        data = ww_data_SARS_CoV_2_Zurich,
        assumptions = ww_assumptions_SARS_CoV_2_Zurich,
        infections = model_infections(
          R = R_estimate_splines(link = "scaled_logit", R_max = 4),
          seeding = seeding_estimate_constant(intercept_prior_q95 = 1e5)
        )
      )
    }
  )
}

# Build the EpiSewer job (without fitting) for a list of arguments to
# EpiSewer(), such as a configuration of the battery. Messages and warnings
# are suppressed.
build_config_job <- function(config_args) {
  suppressWarnings(suppressMessages(
    do.call(EpiSewer, c(config_args, list(run_fit = FALSE)))$job
  ))
}

# Build the EpiSewer job (without fitting) for the example data of
# SARS-CoV-2 or influenza in Zurich. Modules passed via `...` replace the
# default modules. Messages and warnings are suppressed.
build_example_job <- function(..., pathogen = "SARS-CoV-2") {
  if (pathogen == "SARS-CoV-2") {
    data <- ww_data_SARS_CoV_2_Zurich
    assumptions <- ww_assumptions_SARS_CoV_2_Zurich
  } else if (pathogen == "influenza") {
    data <- ww_data_influenza_Zurich
    assumptions <- ww_assumptions_influenza_Zurich
  } else {
    stop("Unknown pathogen: ", pathogen)
  }
  build_config_job(c(list(data = data, assumptions = assumptions), list(...)))
}

# Build the job (without fitting) for a list of arguments to EpiSewer() and
# collect the messages shown to the user. Returns a list with the job and
# the messages, pasted together with normalized whitespace (cli may wrap long
# lines).
build_job_with_messages <- function(config_args) {
  messages <- character(0)
  job <- withCallingHandlers(
    suppressWarnings(
      do.call(EpiSewer, c(config_args, list(run_fit = FALSE)))$job
    ),
    message = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  messages <- gsub("\\s+", " ", paste(messages, collapse = " "))
  list(job = job, messages = messages)
}

# Measurements module for the influenza example data, which has replicates.
# The components passed via `...` replace the default components.
influenza_measurements <- function(...) {
  args <- list(...)
  if (is.null(args$concentrations)) {
    args$concentrations <- concentrations_observe(replicate_col = "replicate_id")
  }
  do.call(model_measurements, args)
}

# Data and parameter variables declared in the Stan model. The model is only
# parsed by stanc, not compiled. cmdstanr >= 1.0.0 removed the `compile`
# argument of cmdstan_model() and provides variables_stan_file() instead.
stan_model_variables <- function() {
  stan_file <- system.file("stan", "EpiSewer_main.stan", package = "EpiSewer")
  include_paths <- dirname(stan_file)
  if (exists("variables_stan_file", envir = asNamespace("cmdstanr"))) {
    return(cmdstanr::variables_stan_file(
      stan_file,
      include_paths = include_paths
    ))
  }
  model <- cmdstanr::cmdstan_model(
    stan_file,
    include_paths = include_paths, compile = FALSE
  )
  model$variables()
}

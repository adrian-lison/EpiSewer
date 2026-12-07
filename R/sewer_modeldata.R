modeldata_descriptions <- function() {
  descriptions <- list(
    ".metainfo$composite_window" =
      "window length for composite samples in days",
    ".metainfo$length_seeding" =
      "length of seeding phase for infections",
    ".metainfo$length_I" =
      "number of days over which infections are modeled",
    ".metainfo$length_R" =
      "number of days over which Rt is estimated (including extended seeding)",
    ".metainfo$length_R_modeled" =
      "number of days over which Rt is explicitly modeled",
    ".metainfo$load_per_case" =
      "assumed overall load shed per individual",
    ".metainfo$initial_cases_crude" =
      "empirical estimate for #cases at start of time period"
  )
  return(descriptions)
}

modeldata_defaults <- function() {
  defaults <- list(
    "K" = 0,
    "X" = numeric(0),
    ".priors$eta" = set_prior_none("eta"),
    ".init$eta" = numeric(0)
  )
  return(defaults)
}

#' Names of all model component slots
#'
#' @description Returns the names of the slots that model components can fill
#'   (see [model_component()]). The order in which the slots are executed
#'   during compilation is given by [component_slot_order()].
#'
#' @return A character vector with the slot names.
#' @keywords internal
all_components <- function() {
  components <- c(
    "concentrations",
    "partitions",
    "LOD",
    "load_per_case",
    "load_variation",
    "flows",
    "generation_dist",
    "incubation_dist",
    "shedding_dist",
    "residence_dist",
    "R",
    "seeding",
    "infection_noise",
    "outliers",
    "sample_effects",
    "noise",
    "horizon",
    "damping"
  )
  return(components)
}

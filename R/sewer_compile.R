# Compilation of model components into modeldata.
#
# Model components (see model_component()) only describe a part of the model
# and do nothing until they are executed. modeldata_compile() first publishes
# the arguments of all components (and the central data and assumptions of
# the user) to the spec tree md$.spec, and then executes the components on a
# single modeldata environment in a fixed slot order. Derived variables that
# depend on several components are resolved on demand via the derivation
# registry (see sewer_derivations.R).

#' Create a fresh compile-time modeldata environment
#'
#' @description The environment has `emptyenv()` as its parent. Any accidental
#'   use of `with(modeldata, ...)`-style scoping therefore fails immediately,
#'   rather than silently resolving symbols in another environment.
#' @keywords internal
md_new <- function() {
  md <- new.env(parent = emptyenv())
  md$.init <- list()
  md$.metainfo <- list()
  md$.checks <- list()
  md$.spec <- list()
  md$.staging <- list()
  class(md) <- c("modeldata_env", "modeldata")
  md
}

#' The execution order of component slots
#'
#' @description Model components are executed in this fixed order, which is
#'   the only place where an execution order is defined. Each slot comes after
#'   the slots whose results its component bodies read (see the comments next
#'   to each entry). Derived variables are resolved on demand via [md_get()]
#'   and therefore do not affect the order.
#' @keywords internal
component_slot_order <- function() {
  c(
    "horizon",         # provides h and the forecast horizon, which are used
                       # by flows, sample_effects and R
    "concentrations",  # provides T, the dates, the sample counts and the
                       # measured concentrations, and stages the raw
                       # measurements and partition counts for later slots
    "noise",           # reads the observation type and decides whether the
                       # staged partition counts are used
    "LOD",             # LOD_estimate_dPCR reads cv_type and obs_dist of noise
    "flows",           # needs the dates from concentrations and the forecast
                       # horizon
    "residence_dist",  # independent (provides D and residence_dist)
    "shedding_dist",   # independent (provides S, shedding_dist and
                       # shedding_reference)
    "incubation_dist", # depends on shedding_reference from shedding_dist
    "generation_dist", # independent (provides G, which is needed to derive
                       # the length of the seeding phase)
    "load_per_case",   # calibration needs the staged measurements and flows
                       # (case data) or the crude load curve (min_cases)
    "load_variation",  # estimation needs the crude infection and case
                       # curves, which depend on load_per_case
    "outliers",        # needs T
    "sample_effects",  # needs T, the dates and the forecast horizon
    "seeding",         # needs initial_cases_crude, length_seeding and se
    "R",               # needs length_R_modeled, length_seeding,
                       # partial_window, partial_generation and the forecast
                       # horizon
    "infection_noise", # the inits need infection_curve_crude and length_I
    "damping"          # independent (provides forecast_damping)
  )
}

#' Map component slots to their modules (for the model structure summary)
#' @keywords internal
slot_module_map <- function() {
  c(
    concentrations = "measurements", noise = "measurements",
    LOD = "measurements",
    outliers = "sampling", sample_effects = "sampling",
    flows = "sewage", residence_dist = "sewage",
    incubation_dist = "shedding", shedding_dist = "shedding",
    load_per_case = "shedding", load_variation = "shedding",
    generation_dist = "infections", R = "infections",
    seeding = "infections", infection_noise = "infections",
    horizon = "forecast", damping = "forecast"
  )
}

#' Flatten modules and components into a single list keyed by slot
#' @keywords internal
flatten_components <- function(x) {
  components <- list()
  add_component <- function(comp) {
    if (!inherits(comp, "model_component")) {
      cli::cli_abort(
        "All model specifications must be model_component objects.",
        .internal = TRUE
      )
    }
    if (!is.null(components[[comp$slot]])) {
      cli::cli_abort(paste0(
        "The `", comp$slot, "` component was specified twice (via `",
        components[[comp$slot]]$name, "()` and `", comp$name, "()`)."
      ))
    }
    components[[comp$slot]] <<- comp
  }
  for (element in x) {
    if (inherits(element, "model_component")) {
      add_component(element)
    } else if (inherits(element, "EpiSewer_module") || is.list(element)) {
      for (comp in element) {
        add_component(comp)
      }
    } else {
      cli::cli_abort(
        "All model specifications must be model_component objects.",
        .internal = TRUE
      )
    }
  }
  components
}

#' Compile model components into a modeldata object
#'
#' @description This function first publishes the arguments of all components
#'   and the central inputs to the spec tree, and checks whether all required
#'   user inputs are available. It then executes the component bodies in the
#'   order given by [component_slot_order()], resolves the remaining
#'   derivations, inserts defaults for optional Stan variables, and finally
#'   runs the registered checks.
#'
#' @param components A list of `model_component` objects and module bundles.
#'   Slots may be missing, which allows partial compilation (e.g. in tests),
#'   but each slot may only be specified once.
#' @param data Central observation data, as provided by [sewer_data()].
#' @param assumptions Central assumptions, as provided by
#'   [sewer_assumptions()].
#'
#' @return A `modeldata` object (plain list) with the Stan data variables at
#'   the top level, together with `.init`, `.metainfo`, `.checks`, `.str` and
#'   a trimmed `.spec`.
#' @keywords internal
modeldata_compile <- function(components, data = list(), assumptions = list()) {
  components <- flatten_components(components)
  md <- md_new()

  # publish the central data and assumptions and the captured arguments of
  # all components to the spec tree
  spec <- list(data = data, assumptions = assumptions)
  for (comp in components) {
    spec[[comp$slot]] <- c(list(.helper = comp$name), comp$args)
  }
  md$.spec <- spec

  preflight_inputs(components, md)

  for (slot in component_slot_order()) {
    if (!is.null(components[[slot]])) {
      apply_component(components[[slot]], md)
    }
  }

  settle_derivations(md)

  # optional Stan variables that no component has set get zero-length
  # defaults
  defaults <- modeldata_defaults()
  for (i in seq_along(defaults)) {
    path <- names(defaults)[[i]]
    if (!md_has_path(md, path)) {
      md_set_path(md, path, defaults[[i]])
    }
  }

  for (check in md$.checks) {
    check(md, data, assumptions)
  }

  md$.str <- spec_to_structure(md$.spec)
  md$.spec <- trim_spec(md$.spec)

  as_modeldata_list(md)
}

#' Execute one component body against the modeldata environment
#' @keywords internal
apply_component <- function(comp, md) {
  md$.current <- comp$name
  result <- tryCatch(
    comp$component(modeldata = md),
    error = function(e) {
      rlang::abort(
        paste0("Error in '", comp$name, "': ", conditionMessage(e)),
        call = NULL
      )
    }
  )
  if (!inherits(result, "modeldata")) {
    cli::cli_abort(
      paste0(
        "The component `", comp$name, "()` did not return the modeldata ",
        "object. Component expressions must end with (or explicitly ",
        "return) the modeldata."
      ),
      .internal = TRUE
    )
  }
  md$.current <- NULL
  invisible(md)
}

#' Check the required user inputs of all components
#'
#' @description For every component, the inputs declared in `requires_data`
#'   and `requires_assumptions` are looked up in the arguments of the
#'   component and in the central data and assumptions. All missing inputs are
#'   reported together in a single error, so that users can supply them at
#'   once.
#' @keywords internal
preflight_inputs <- function(components, md) {
  spec <- md$.spec
  provided <- function(slot, item) {
    options <- stringr::str_split(item, "\\|")[[1]]
    for (o in options) {
      if (!is.null(spec[[slot]][[o]]) ||
          !is.null(spec$data[[o]]) ||
          !is.null(spec$assumptions[[o]])) {
        return(TRUE)
      }
    }
    FALSE
  }
  resolve_reqs <- function(reqs) {
    if (is.function(reqs)) {
      reqs <- reqs(spec)
    }
    reqs
  }

  error_msg <- c()
  for (comp in components) {
    missing_data <- c()
    missing_assumptions <- c()
    for (item in resolve_reqs(comp$requires_data)) {
      if (!provided(comp$slot, item)) {
        missing_data <- c(missing_data, item)
      }
    }
    for (item in resolve_reqs(comp$requires_assumptions)) {
      if (!provided(comp$slot, item)) {
        missing_assumptions <- c(missing_assumptions, item)
      }
    }
    if (length(missing_data) + length(missing_assumptions) > 0) {
      message_data <- c()
      message_assumptions <- c()
      if (length(missing_data) > 0) {
        message_data <- paste(
          "Data (also via sewer_data()):",
          paste(
            "`",
            stringr::str_replace_all(missing_data, "\\|", " or "),
            "`",
            sep = "", collapse = ", "
          )
        )
      }
      if (length(missing_assumptions) > 0) {
        message_assumptions <- paste(
          "Assumptions (also via sewer_assumptions()):",
          paste(
            "`",
            stringr::str_replace_all(missing_assumptions, "\\|", " or "),
            "`",
            sep = "", collapse = ", "
          )
        )
      }
      error_msg <- c(
        error_msg,
        paste0(
          "Please provide the following information to ", comp$name, "():"
        ),
        message_data,
        message_assumptions
      )
    }
  }
  if (length(error_msg) > 0) {
    cli::cli_abort(error_msg, call = NULL)
  }
  invisible(md)
}

#' Resolve all remaining satisfiable derivations
#'
#' @description This step runs after all component bodies. It resolves every
#'   registered derivation whose requirements can be (recursively) satisfied,
#'   so that the derived metainfo is complete even if no component requested
#'   it. Derivations with unsatisfiable requirements are skipped silently,
#'   which is needed for partial compilation.
#' @keywords internal
settle_derivations <- function(md) {
  units <- md_registry(md)
  for (id in names(units)) {
    unit <- units[[id]]
    all_provided <- all(vapply(
      unit$provides, function(p) md_has_path(md, p), logical(1)
    ))
    if (all_provided) {
      next
    }
    satisfiable <- all(vapply(
      unit$requires, function(r) md_can(md, r), logical(1)
    ))
    if (satisfiable) {
      # requesting the first path is sufficient, because the unit provides
      # all of its paths at once
      md_get(unit$provides[[1]], modeldata = md)
    }
  }
  invisible(md)
}

#' Generate the model structure summary from the spec tree
#'
#' @description Builds the `modelstructure` object (used in `job$model` and by
#'   the print methods) from the helper names and the non-default scalar
#'   arguments recorded in the spec tree.
#' @keywords internal
spec_to_structure <- function(spec) {
  modules <- slot_module_map()
  str <- list(
    measurements = list(), sampling = list(), sewage = list(),
    shedding = list(), infections = list(), forecast = list()
  )
  for (slot in names(modules)) {
    slot_spec <- spec[[slot]]
    if (is.null(slot_spec)) {
      next
    }
    helper <- slot_spec$.helper
    details <- component_str_details(helper, slot_spec)
    # wrapping details in a list keeps the element if details is NULL or
    # empty
    str[[modules[[slot]]]][[slot]] <- setNames(list(details), helper)
  }
  class(str) <- "modelstructure"
  str
}

#' Get the non-default scalar arguments of a component for display
#' @keywords internal
component_str_details <- function(helper, slot_spec) {
  f <- get0(helper, envir = rlang::ns_env("EpiSewer"))
  if (is.null(f)) {
    return(c())
  }
  defaults <- formals(f)
  details <- c()
  for (nm in intersect(names(slot_spec), names(defaults))) {
    val <- slot_spec[[nm]]
    if (is.null(val) || !is.atomic(val) || length(val) != 1) {
      next
    }
    default_value <- tryCatch(
      eval(defaults[[nm]], envir = rlang::ns_env("EpiSewer")),
      error = function(e) NULL
    )
    same <- !is.null(default_value) && is.atomic(default_value) &&
      length(default_value) == 1 && isTRUE(all.equal(val, default_value))
    if (!same) {
      details[[nm]] <- val
    }
  }
  details
}

#' Trim large objects from the spec tree after compilation
#' @keywords internal
trim_spec <- function(spec) {
  trim_entry <- function(entry) {
    keep <- vapply(
      entry,
      function(a) {
        is.null(a) || (is.atomic(a) && length(a) <= 8) || is.character(a)
      },
      logical(1)
    )
    entry[keep]
  }
  for (nm in names(spec)) {
    spec[[nm]] <- trim_entry(spec[[nm]])
  }
  spec
}

#' Convert the compile-time environment to a plain modeldata list
#' @keywords internal
as_modeldata_list <- function(md) {
  internal <- c(".staging", ".current", ".deriving", ".derivation_index")
  nms <- setdiff(ls(md, all.names = TRUE), internal)
  out <- mget(nms, envir = md, ifnotfound = list(NULL))
  out <- out[!vapply(out, is.null, logical(1))]
  out <- out[sort(names(out), method = "radix")]
  class(out) <- "modeldata"
  out
}

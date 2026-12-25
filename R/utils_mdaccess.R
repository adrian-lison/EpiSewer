# Accessors for the compile-time modeldata environment.
#
# During compilation (see modeldata_compile()), the modeldata is an
# environment. This allows md_get() to store derived values by reference, so
# that each derived value is computed at most once. After compilation, the
# modeldata is converted to a plain list.

#' Split a `$`-path into its levels
#' @keywords internal
md_path_levels <- function(path) {
  stringr::str_split(path, "\\$")[[1]]
}

#' Get a (possibly nested) modeldata variable by `$`-path
#'
#' @param md Modeldata, either the environment used during compilation or a
#'   plain list.
#' @param path A `$`-separated path, e.g. `"T"` or `".metainfo$length_I"`.
#' @return The value, or `NULL` if any level of the path is absent.
#' @keywords internal
md_get_path <- function(md, path) {
  levels <- md_path_levels(path)
  value <- if (is.environment(md)) {
    get0(levels[1], envir = md, inherits = FALSE)
  } else {
    md[[levels[1]]]
  }
  for (l in levels[-1]) {
    if (is.null(value)) {
      return(NULL)
    }
    value <- value[[l]]
  }
  value
}

#' Set a (possibly nested) modeldata variable by `$`-path
#' @keywords internal
md_set_path <- function(md, path, value) {
  levels <- md_path_levels(path)
  if (length(levels) == 1) {
    if (is.environment(md)) {
      assign(levels[1], value, envir = md)
    } else {
      md[[levels[1]]] <- value
    }
  } else {
    top <- if (is.environment(md)) {
      get0(levels[1], envir = md, inherits = FALSE)
    } else {
      md[[levels[1]]]
    }
    if (is.null(top)) {
      top <- list()
    }
    # paths in the modeldata have at most two levels (e.g. .metainfo$x)
    if (length(levels) > 2) {
      cli::cli_abort("md_set_path supports at most 2 levels", .internal = TRUE)
    }
    top[[levels[2]]] <- value
    if (is.environment(md)) {
      assign(levels[1], top, envir = md)
    } else {
      md[[levels[1]]] <- top
    }
  }
  invisible(md)
}

#' Check presence of a modeldata variable by `$`-path
#' @keywords internal
md_has_path <- function(md, path) {
  !is.null(md_get_path(md, path))
}

#' Read a component argument from the spec tree
#'
#' @description The spec tree (`md$.spec`) contains the arguments of all model
#'   components, which are published before any component body is executed.
#'   You can therefore use `md_spec()` to read an argument of another
#'   component (e.g. the `observation_type` of the concentrations component),
#'   also from within a derivation.
#'
#' @param md Modeldata environment.
#' @param slot The component slot to read from (e.g. `"noise"`).
#' @param name The argument name. If missing, the whole specification of the
#'   slot is returned, including the name of the helper function in `.helper`.
#' @param default Value returned when the slot or argument is absent, which is
#'   also the case when the helper chosen for the slot does not have this
#'   argument. If `default` is missing, an absent argument raises an error.
#' @keywords internal
md_spec <- function(md, slot, name, default) {
  spec <- md_get_path(md, ".spec")[[slot]]
  if (missing(name)) {
    return(spec)
  }
  value <- spec[[name]]
  if (is.null(value)) {
    if (missing(default)) {
      helper <- spec[[".helper"]]
      cli::cli_abort(
        paste0(
          "The model specification does not provide `", name, "` for the `",
          slot, "` component",
          if (!is.null(helper)) paste0(" (specified via ", helper, "())"),
          "."
        ),
        .internal = TRUE
      )
    }
    return(default)
  }
  value
}

#' Find the modeldata environment of the calling component
#'
#' @description This function provides the default for the `modeldata`
#'   argument of [md_get()] and friends, which allows you to write
#'   `md_get("T")` instead of `md_get("T", modeldata = modeldata)` in a
#'   component body. It looks up a variable named `modeldata` in `env` and its
#'   enclosing environments (i.e. lexically), which in a component body finds
#'   the `modeldata` argument of the component function. This also works from
#'   within closures defined in the body (e.g. `sapply(x, function(i) ...)`).
#'
#' @details The lookup avoids several pitfalls of implicit arguments:
#'   - Global environment: the search stops at the package namespace, so a
#'     `modeldata` object in the user's global environment is never used.
#'   - Wrong object: the object found must be a compile-time modeldata
#'     environment (class `modeldata_env`). If it is a compiled modeldata list
#'     or an unrelated object of the same name, an error is thrown.
#'   - Other argument names: functions that receive the modeldata under a
#'     different name, such as derivations and checks (which use `md`), must
#'     pass it explicitly.
#'
#' @param env The environment from which to start the lookup, i.e. the
#'   environment that called [md_get()].
#' @return The modeldata environment.
#' @keywords internal
md_caller_modeldata <- function(env) {
  stop_at <- topenv(env)
  while (!identical(env, emptyenv())) {
    if (exists("modeldata", envir = env, inherits = FALSE)) {
      md <- get("modeldata", envir = env, inherits = FALSE)
      if (!inherits(md, "modeldata_env")) {
        cli::cli_abort(paste(
          "The `modeldata` object found in the calling environment is not a",
          "compile-time modeldata environment. Please pass the `modeldata`",
          "argument explicitly."
        ), .internal = TRUE)
      }
      return(md)
    }
    if (identical(env, stop_at)) {
      break
    }
    env <- parent.env(env)
  }
  cli::cli_abort(paste(
    "No `modeldata` found in the calling environment. Please pass the",
    "`modeldata` argument explicitly."
  ), .internal = TRUE)
}

#' Get a modeldata variable and resolve it if necessary
#'
#' @description Inside a component, use `md_get()` to access all modeldata
#'   variables that the component does not compute itself, regardless of
#'   whether they are provided by another model component or are derived
#'   variables (see [modeldata_derivations()]). `md_get()` proceeds as follows:
#'   - If the variable is already present in the modeldata, it is returned.
#'   - Otherwise, if a derivation is registered for the variable, the
#'     derivation is resolved recursively and its results are stored in the
#'     modeldata, so that each derived variable is computed at most once.
#'     Circular dependencies are reported together with the full chain of
#'     derivations.
#'   - Otherwise, `default` is returned if supplied. If not, an error is
#'     thrown, which typically means that the component providing the variable
#'     is missing from the model.
#'
#'   `md_get_metainfo()` is a shortcut for variables in `.metainfo`, i.e.
#'   `md_get_metainfo("length_I")` is equivalent to
#'   `md_get(".metainfo$length_I")`.
#'
#' @param path A `$`-separated variable path, e.g. `"T"` or
#'   `".metainfo$length_I"`.
#' @param name Name of the metainfo variable, e.g. `"length_I"`.
#' @param ... Not used. This forces `default` and `modeldata` to be passed by
#'   name, so that a modeldata passed by position cannot be mistaken for a
#'   default.
#' @param default Value returned if the variable is neither present nor
#'   derivable. If `default` is missing, this raises an error.
#' @param modeldata Modeldata environment. If omitted, it is looked up in the
#'   calling environment (see [md_caller_modeldata()]).
#' @return The value of the variable.
#' @keywords internal
md_get <- function(path, ..., default,
                   modeldata = md_caller_modeldata(parent.frame())) {
  rlang::check_dots_empty()
  force(modeldata) # resolve the caller's modeldata before going deeper
  if (md_has_path(modeldata, path)) {
    return(md_get_path(modeldata, path))
  }
  if (!missing(default) && !md_can(modeldata, path)) {
    return(default)
  }
  md_resolve(modeldata, path)
}

#' @rdname md_get
md_get_metainfo <- function(name, ..., default,
                            modeldata = md_caller_modeldata(parent.frame())) {
  rlang::check_dots_empty()
  force(modeldata)
  md_check_name(name)
  md_get(paste0(".metainfo$", name), default = default, modeldata = modeldata)
}

#' Get the prior or init of a parameter from modeldata
#'
#' @description These functions are shortcuts for [md_get()] that read priors
#'   and inits by parameter name:
#'   - `md_get_prior("R_intercept")` returns the numeric prior parameters of
#'     `R_intercept` as passed to Stan (e.g. `c(mu, sigma)`). For an unused
#'     prior (see [md_set_prior_none()]), the placeholder is returned. With
#'     `spec = TRUE`, the prior specification stored in `.priors` is returned
#'     instead (see [set_prior()]).
#'   - `md_get_init("R_intercept")` returns the init value of `R_intercept`.
#'
#' @param param Name of the parameter, without the `_prior` suffix or the
#'   `.init$` prefix.
#' @param spec If `TRUE`, `md_get_prior()` returns the prior specification
#'   instead of the numeric prior parameters.
#' @inheritParams md_get
#' @return The prior parameters, the prior specification, or the init value.
#' @keywords internal
md_get_prior <- function(param, ..., spec = FALSE, default,
                         modeldata = md_caller_modeldata(parent.frame())) {
  rlang::check_dots_empty()
  force(modeldata)
  md_check_name(param)
  path <- paste0(".priors$", param)
  if (!missing(default) && !md_has_path(modeldata, path)) {
    return(default)
  }
  prior <- md_get(path, modeldata = modeldata)
  if (spec) {
    prior
  } else {
    prior_stan_data(prior)
  }
}

#' @rdname md_get_prior
md_get_init <- function(param, ..., default,
                        modeldata = md_caller_modeldata(parent.frame())) {
  rlang::check_dots_empty()
  force(modeldata)
  md_check_name(param)
  md_get(paste0(".init$", param), default = default, modeldata = modeldata)
}

#' Set a modeldata variable
#'
#' @description These functions write to the modeldata and are the
#'   counterparts of [md_get()] and friends:
#'   - `md_set("outliers", TRUE)` sets a top-level (Stan data) variable.
#'   - `md_set_metainfo("length_I", 20)` sets `.metainfo$length_I`.
#'   - `md_set_init("epsilon", 0)` sets the init value `.init$epsilon`.
#'   - `md_set_init_none("epsilon")` marks a parameter that is not sampled in
#'     the current model specification, e.g. because it is not used or fixed
#'     by its prior. Stan then receives an init with length zero, or the
#'     `placeholder` if the Stan model declares the parameter with a minimum
#'     size.
#'   - `md_set_prior("epsilon", dist = "gev", mu = 0, sigma = 1, xi = 4)`
#'     sets `.priors$epsilon` to the prior specification built by
#'     [set_prior()]. See there for alternative parameterizations (e.g. via
#'     quantiles) and for vectorized priors. The prior is passed to Stan as
#'     `epsilon_prior`.
#'   - `md_set_prior_none("eta")` marks the prior of a parameter that is not
#'     used in the current model specification. Stan then receives
#'     `eta_prior` with length zero, or the `placeholder` if the Stan model
#'     declares the prior with a fixed length.
#'
#'   Stan data variables ending in `_prior` cannot be set with `md_set()`,
#'   because all priors are kept in the `.priors` section.
#'
#'   For the staging area and for checks, use [md_set_staging()] and
#'   [md_set_check()].
#'
#' @details During compilation, the modeldata is an environment that is
#'   modified in place, so you do not need to reassign the result. The
#'   functions also work on a plain modeldata list passed via `modeldata`, in
#'   which case only the returned copy is modified (as usual in R).
#'
#' @param path A `$`-separated variable path, e.g. `"T"` or
#'   `".metainfo$length_I"`.
#' @param name Name of the metainfo variable, e.g. `"length_I"`.
#' @param param Name of the parameter, without the `_prior` suffix or the
#'   `.init$` prefix.
#' @param value The value to set.
#' @param dist Name of the prior distribution (see [set_prior()]).
#' @param placeholder The value passed to Stan for an unused prior or for the
#'   init of a parameter that is not sampled.
#' @param ... For `md_set_prior()`, the named prior parameters (see
#'   [set_prior()]). For the other functions, `...` is not used and forces
#'   `modeldata` to be passed by name.
#' @param modeldata Modeldata environment. If omitted, it is looked up in the
#'   calling environment (see [md_caller_modeldata()]). If supplied, it must
#'   be passed by name.
#' @return The modeldata, invisibly.
#' @keywords internal
md_set <- function(path, value, ...,
                   modeldata = md_caller_modeldata(parent.frame())) {
  rlang::check_dots_empty()
  force(modeldata)
  if (grepl("_prior$", path)) {
    cli::cli_abort(paste(
      "Priors are kept in the `.priors` section of modeldata.",
      "Please use `md_set_prior()` or `md_set_prior_none()` to set",
      "{.code {path}}."
    ), .internal = TRUE)
  }
  md_set_path(modeldata, path, value)
}

#' @rdname md_set
md_set_metainfo <- function(name, value, ...,
                            modeldata = md_caller_modeldata(parent.frame())) {
  rlang::check_dots_empty()
  force(modeldata)
  md_check_name(name)
  md_set_path(modeldata, paste0(".metainfo$", name), value)
}

#' @rdname md_set
md_set_init <- function(param, value, ...,
                        modeldata = md_caller_modeldata(parent.frame())) {
  rlang::check_dots_empty()
  force(modeldata)
  md_check_name(param)
  md_set_path(modeldata, paste0(".init$", param), value)
}

#' @rdname md_set
md_set_init_none <- function(param, ..., placeholder = numeric(0),
                             modeldata = md_caller_modeldata(parent.frame())) {
  rlang::check_dots_empty()
  force(modeldata)
  md_check_name(param)
  md_set_path(modeldata, paste0(".init$", param), placeholder)
}

#' @rdname md_set
md_set_prior <- function(param, dist = "normal", ...,
                         modeldata = md_caller_modeldata(parent.frame())) {
  force(modeldata)
  md_check_name(param)
  md_set_path(modeldata, paste0(".priors$", param), set_prior(param, dist, ...))
}

#' @rdname md_set
md_set_prior_none <- function(param, ..., placeholder = numeric(0),
                              modeldata = md_caller_modeldata(parent.frame())) {
  rlang::check_dots_empty()
  force(modeldata)
  md_check_name(param)
  md_set_path(
    modeldata, paste0(".priors$", param), set_prior_none(param, placeholder)
  )
}

#' Stage or retrieve intermediate inputs between components
#'
#' @description The staging area (`.staging`) holds intermediate objects that
#'   one component passes on to another. Since these objects are not needed
#'   for model fitting, the staging area is dropped after compilation. For
#'   example, the concentrations component stages the raw measurements, which
#'   are later used by [load_per_case_calibrate()].
#'   - `md_set_staging("measurements", x)` stages `x` under the name
#'     `measurements`.
#'   - `md_get_staging("measurements")` retrieves it. Use `default = NULL` if
#'     the component that stages the object is optional.
#'
#' @param name Name of the staged object.
#' @param value The object to stage.
#' @inheritParams md_get
#' @return `md_set_staging()` returns the modeldata invisibly, and
#'   `md_get_staging()` returns the staged object.
#' @keywords internal
md_set_staging <- function(name, value, ...,
                           modeldata = md_caller_modeldata(parent.frame())) {
  rlang::check_dots_empty()
  force(modeldata)
  md_check_name(name)
  md_set_path(modeldata, paste0(".staging$", name), value)
}

#' @rdname md_set_staging
md_get_staging <- function(name, ..., default,
                           modeldata = md_caller_modeldata(parent.frame())) {
  rlang::check_dots_empty()
  force(modeldata)
  md_check_name(name)
  md_get(paste0(".staging$", name), default = default, modeldata = modeldata)
}

#' Register or retrieve a modeldata check
#'
#' @description Checks are functions that [modeldata_compile()] runs at the
#'   very end, after all components and derivations, as
#'   `check(md, data, assumptions)`. Here, `md` is the compiled modeldata
#'   environment, and `data` and `assumptions` are the central inputs from
#'   [sewer_data()] and [sewer_assumptions()]. A check should throw an error
#'   or inform the user, and its return value is ignored.
#'   - `md_set_check("check_replicate_ids", function(md, ...) {...})`
#'     registers a check and replaces any existing check of the same name.
#'   - `md_get_check("check_replicate_ids")` retrieves it.
#'
#' @details Because checks receive the modeldata under the name `md`,
#'   modeldata accessors such as [md_get()] must be given `modeldata = md`
#'   explicitly inside a check. Note that setters should not be used in
#'   checks, as changes made at this stage are not carried over to the
#'   compiled modeldata.
#'
#' @param name Name of the check.
#' @param check The check function, with signature
#'   `function(md, data, assumptions)` or `function(md, ...)`.
#' @inheritParams md_get
#' @return `md_set_check()` returns the modeldata invisibly, and
#'   `md_get_check()` returns the check function.
#' @keywords internal
md_set_check <- function(name, check, ...,
                         modeldata = md_caller_modeldata(parent.frame())) {
  rlang::check_dots_empty()
  force(modeldata)
  md_check_name(name)
  if (!is.function(check)) {
    cli::cli_abort("`check` must be a function.", .internal = TRUE)
  }
  md_set_path(modeldata, paste0(".checks$", name), check)
}

#' @rdname md_set_check
md_get_check <- function(name, ..., default,
                         modeldata = md_caller_modeldata(parent.frame())) {
  rlang::check_dots_empty()
  force(modeldata)
  md_check_name(name)
  md_get(paste0(".checks$", name), default = default, modeldata = modeldata)
}

#' Check that a name is a single variable name without `$`
#' @keywords internal
md_check_name <- function(name) {
  is_plain_name <- is.character(name) && length(name) == 1 &&
    !grepl("$", name, fixed = TRUE)
  if (!is_plain_name) {
    cli::cli_abort(
      "Expected a single variable name (without `$`).",
      .internal = TRUE
    )
  }
  invisible(name)
}

#' Resolve a modeldata variable via its registered derivation
#'
#' @description This is the internal resolution step of [md_get()]. If the
#'   variable is already present, it is returned directly. Otherwise, its
#'   derivation is resolved recursively, and an error is thrown if no
#'   derivation is registered for the variable.
#' @inheritParams md_get
#' @param md Modeldata environment.
#' @keywords internal
md_resolve <- function(md, path) {
  if (md_has_path(md, path)) {
    return(md_get_path(md, path))
  }
  if (!is.environment(md)) {
    cli::cli_abort(
      paste0("`", path, "` is not available in the compiled modeldata."),
      .internal = TRUE
    )
  }

  index <- md_derivation_index(md)
  unit_id <- index[[path]]
  if (is.null(unit_id)) {
    descriptions <- modeldata_descriptions()
    description <- descriptions[[path]]
    current <- md_get_path(md, ".current")
    cli::cli_abort(paste0(
      "`", path, "`",
      if (!is.null(description)) paste0(" (", description, ")"),
      " is required",
      if (!is.null(current)) paste0(" by ", current, "()"),
      ", but is not present in the model and has no registered derivation. ",
      "A model component that provides it may be missing."
    ))
  }

  deriving <- md_get_path(md, ".deriving")
  if (path %in% deriving) {
    chain <- paste(c(deriving, path), collapse = " <- ")
    cli::cli_abort(
      paste0("Circular dependency between derived variables: ", chain),
      .internal = TRUE
    )
  }
  md_set_path(md, ".deriving", c(deriving, path))

  unit <- md_registry(md)[[unit_id]]
  for (req in unit$requires) {
    md_resolve(md, req)
  }
  result <- unit$fn(md)
  for (p in unit$provides) {
    md_set_path(md, p, result[[p]])
  }

  md_set_path(md, ".deriving", deriving)
  md_get_path(md, path)
}

#' Retrieve user data or assumptions for a component
#'
#' @description Users can supply inputs either directly to a component helper
#'   or centrally via [sewer_data()] (for `md_get_data()`) and
#'   [sewer_assumptions()] (for `md_get_assumptions()`). These functions
#'   return the input passed directly to the helper if available, and the
#'   central input otherwise. If both are supplied with different values, an
#'   error is thrown. For assumptions that have a default in
#'   [sewer_assumptions()], this conflict check is only applied when the user
#'   supplied the assumption explicitly, because the default would otherwise
#'   conflict with every direct input that differs from it.
#'
#' @param slot The component slot requesting the input.
#' @param arg Name of the helper argument holding the direct input.
#' @param ... Not used. This forces `central` and `modeldata` to be passed by
#'   name.
#' @param central Name of the input in the central data or assumptions list.
#'   Defaults to `arg`.
#' @param modeldata Modeldata environment. If omitted, it is looked up in the
#'   calling environment (see [md_caller_modeldata()]).
#' @return The input value, or `NULL` if it was not supplied anywhere.
#' @keywords internal
#' @name md_get_input
NULL

#' @rdname md_get_input
md_get_data <- function(slot, arg, ..., central = arg,
                        modeldata = md_caller_modeldata(parent.frame())) {
  rlang::check_dots_empty()
  force(modeldata)
  take_input(slot, arg, central = central, type = "data", modeldata = modeldata)
}

#' @rdname md_get_input
md_get_assumptions <- function(slot, arg, ..., central = arg,
                               modeldata = md_caller_modeldata(parent.frame())) {
  rlang::check_dots_empty()
  force(modeldata)
  take_input(
    slot, arg,
    central = central, type = "assumptions", modeldata = modeldata
  )
}

#' Shared implementation of [md_get_data()] and [md_get_assumptions()]
#'
#' @inheritParams md_get_input
#' @param type One of `"data"` or `"assumptions"`.
#' @param modeldata Modeldata environment.
#' @return The input value, or `NULL` if it was not supplied anywhere.
#' @keywords internal
take_input <- function(slot, arg, central = arg,
                       type = c("data", "assumptions"), modeldata) {
  type <- rlang::arg_match(type)
  md <- modeldata
  direct <- md_spec(md, slot, arg, default = NULL)
  pool <- md_get_path(md, ".spec")[[type]]
  central_value <- pool[[central]]

  if (!is.null(direct) && !is.null(central_value)) {
    # assumptions with defaults in sewer_assumptions() are only checked for
    # conflicts if the user supplied them explicitly
    check <- TRUE
    if (type == "assumptions") {
      explicit <- attr(pool, "explicit")
      if (is.null(explicit)) {
        # for a plain list, we do not know which assumptions were supplied
        # explicitly, so we check all except those with defaults
        defaults <- sewer_assumptions()
        explicit <- setdiff(
          names(pool), names(defaults)[!sapply(defaults, is.null)]
        )
      }
      check <- central %in% explicit
    }
    if (check && !isTRUE(all.equal(direct, central_value))) {
      helper <- md_spec(md, slot, ".helper", default = slot)
      if (type == "data") {
        cli::cli_abort(paste0(
          "You provided different data for `", central,
          "` in sewer_data() and ", helper, "()."
        ))
      } else {
        cli::cli_abort(paste0(
          "You provided different assumptions for `", central,
          "` in sewer_assumptions() and ", helper, "()."
        ))
      }
    }
  }

  if (!is.null(direct)) direct else central_value
}

#' Check whether a modeldata variable is present or derivable
#' @keywords internal
md_can <- function(md, path, visiting = character(0)) {
  if (md_has_path(md, path)) {
    return(TRUE)
  }
  if (!is.environment(md)) {
    return(FALSE)
  }
  if (path %in% visiting) {
    return(FALSE) # cycle: not derivable this way
  }
  index <- md_derivation_index(md)
  unit_id <- index[[path]]
  if (is.null(unit_id)) {
    return(FALSE)
  }
  unit <- md_registry(md)[[unit_id]]
  all(vapply(
    unit$requires,
    function(req) md_can(md, req, visiting = c(visiting, path)),
    logical(1)
  ))
}

#' Get the derivation registry for a modeldata environment
#'
#' @description By default, this returns the derivation registry of the
#'   package. A modeldata environment can override it via
#'   `.derivation_registry`, which is used in unit tests.
#' @keywords internal
md_registry <- function(md) {
  registry <- md_get_path(md, ".derivation_registry")
  if (is.null(registry)) {
    registry <- modeldata_derivations()
  }
  registry
}

#' Get the index from provided paths to derivation units
#'
#' @description The index is built on first use and then stored in the
#'   modeldata.
#' @keywords internal
md_derivation_index <- function(md) {
  index <- md_get_path(md, ".derivation_index")
  if (is.null(index)) {
    units <- md_registry(md)
    index <- list()
    for (i in seq_along(units)) {
      for (p in units[[i]]$provides) {
        if (!is.null(index[[p]])) {
          cli::cli_abort(
            paste0("Derivation for `", p, "` registered twice."),
            .internal = TRUE
          )
        }
        index[[p]] <- i
      }
    }
    md_set_path(md, ".derivation_index", index)
  }
  index
}

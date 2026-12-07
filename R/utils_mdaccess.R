# Accessors for the compile-time modeldata environment.
#
# During compilation (see modeldata_compile()), modeldata is an environment,
# which gives md_get() memoization by reference: a derived value is computed
# at most once and lands in the modeldata itself. After compilation the
# modeldata is converted to a plain list.

#' Split a `$`-path into its levels
#' @keywords internal
md_path_levels <- function(path) {
  stringr::str_split(path, "\\$")[[1]]
}

#' Get a (possibly nested) modeldata variable by `$`-path
#'
#' @param md Modeldata (environment during compile, or plain list).
#' @param path A `$`-separated path, e.g. `"T"` or `".metainfo$length_I"`.
#' @return The value, or `NULL` if any level is absent.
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
    # only two levels occur in practice (.metainfo$x, .init$x)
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
#' @description The spec tree (`md$.spec`) holds the captured arguments of
#'   every model component, published before any component body runs. This is
#'   the supported way for one component (or derivation) to read facts rooted
#'   in another component's arguments.
#'
#' @param md Modeldata environment.
#' @param slot The component slot to read from (e.g. `"noise"`).
#' @param name The argument name. If missing, the whole slot spec (including
#'   `$.helper`, the helper function name) is returned.
#' @param default Value returned when the slot or argument is absent (also
#'   when the chosen helper for that slot does not have the argument). If
#'   missing, absence is an error.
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
#' @description Used as the default of the `modeldata` argument of [md_get()]
#'   and friends, so that component bodies can write `md_get("T")` instead of
#'   `md_get("T", modeldata = modeldata)`. Looks up a variable named
#'   `modeldata` in `env` and its enclosing environments, i.e. lexically: in a
#'   component body this finds the `modeldata` argument of the component
#'   function, also from within closures (e.g. `sapply(x, function(i) ...)`)
#'   defined in the body.
#'
#' @details Pitfalls that this function guards against:
#'   - The search stops at the package namespace, so that a `modeldata` object
#'     that happens to exist in the user's global environment is never picked
#'     up.
#'   - The found object must be a compile-time modeldata environment (class
#'     `modeldata_env`). A compiled modeldata list or an unrelated object of
#'     the same name raises an error instead of being silently used.
#'   - Functions whose modeldata argument is not called `modeldata` (e.g.
#'     derivation units and `.checks` functions, which take `md`) must pass it
#'     explicitly.
#'
#' @param env The environment to start the lookup from (the caller of
#'   [md_get()]).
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

#' Get a modeldata variable, resolving it if necessary
#'
#' @description `md_get()` is the single access mechanism for modeldata
#'   variables that are not computed by the calling component itself, no
#'   matter whether they are provided by another model component or are
#'   derived variables (see [modeldata_derivations()]):
#'   - If the variable is already present in the modeldata, it is returned.
#'   - Otherwise, if it has a registered derivation, the derivation is
#'     resolved recursively, the results are memoized into the modeldata, and
#'     the value is returned. Cycles are detected and reported with the full
#'     derivation chain.
#'   - Otherwise, `default` is returned if supplied, else an error is thrown
#'     (typically meaning that the component providing the variable is
#'     missing from the model).
#'
#'   `md_get_metainfo()` is a shortcut for variables in `.metainfo`:
#'   `md_get_metainfo("length_I")` is equivalent to
#'   `md_get(".metainfo$length_I")`.
#'
#' @param path A `$`-separated variable path, e.g. `"T"` or
#'   `".metainfo$length_I"`.
#' @param name Name of the metainfo variable, e.g. `"length_I"`.
#' @param ... Not used. Forces `default` and `modeldata` to be named, so that
#'   a positionally passed modeldata is never mistaken for a default.
#' @param default Value returned if the variable is neither present nor
#'   derivable. If missing, this situation is an error.
#' @param modeldata Modeldata environment. If omitted, it is looked up in the
#'   calling environment, see [md_caller_modeldata()].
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
#' @description Shortcuts for [md_get()]:
#'   - `md_get_prior("R_intercept")` returns the numeric prior parameters of
#'     `R_intercept` as passed to Stan (e.g. `c(mu, sigma)`), i.e. the
#'     `R_intercept_prior` element of the prior specification stored by
#'     [md_set_prior()]. Priors stored as plain values (e.g. `numeric(0)`
#'     dummies) are returned as they are.
#'   - `md_get_init("R_intercept")` returns the init value of `R_intercept`.
#'
#' @param param Name of the parameter, without `_prior` suffix or `.init$`
#'   prefix.
#' @inheritParams md_get
#' @return The prior parameters or init value.
#' @keywords internal
md_get_prior <- function(param, ..., default,
                         modeldata = md_caller_modeldata(parent.frame())) {
  rlang::check_dots_empty()
  force(modeldata)
  md_check_name(param)
  prior_name <- paste0(param, "_prior")
  prior <- md_get(prior_name, default = default, modeldata = modeldata)
  if (is.list(prior) && prior_name %in% names(prior)) {
    prior[[prior_name]]
  } else {
    prior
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
#' @description The counterparts of [md_get()] for writing to modeldata:
#'   - `md_set("outliers", TRUE)` sets a top-level (Stan data) variable.
#'   - `md_set_metainfo("length_I", 20)` sets `.metainfo$length_I`.
#'   - `md_set_init("epsilon", 0)` sets the init value `.init$epsilon`.
#'   - `md_set_prior("epsilon", dist = "gev", mu = 0, sigma = 1, xi = 4)`
#'     sets `epsilon_prior` to the prior specification built by [set_prior()]
#'     (see there for supported alternative parameterizations, e.g. via
#'     quantiles).
#'
#'   For the staging area and checks, see [md_set_staging()] and
#'   [md_set_check()].
#'
#' @details During compilation, modeldata is an environment and is modified in
#'   place, so the result does not need to be reassigned. The functions also
#'   work on a plain modeldata list passed explicitly via `modeldata`, but then
#'   (as usual in R) only the returned copy is modified.
#'
#' @param path A `$`-separated variable path, e.g. `"T"` or
#'   `".metainfo$length_I"`.
#' @param name Name of the metainfo variable, e.g. `"length_I"`.
#' @param param Name of the parameter (without `_prior` suffix or `.init$`
#'   prefix).
#' @param value The value to set.
#' @param dist Name of the prior distribution, see [set_prior()].
#' @param ... For `md_set_prior()`: named prior parameters, see
#'   [set_prior()]. Otherwise not used: forces `modeldata` to be named.
#' @param modeldata Modeldata environment. If omitted, it is looked up in the
#'   calling environment, see [md_caller_modeldata()]. Must always be passed
#'   by name.
#' @return The modeldata, invisibly.
#' @keywords internal
md_set <- function(path, value, ...,
                   modeldata = md_caller_modeldata(parent.frame())) {
  rlang::check_dots_empty()
  force(modeldata)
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
md_set_prior <- function(param, dist = "normal", ...,
                         modeldata = md_caller_modeldata(parent.frame())) {
  force(modeldata)
  md_check_name(param)
  md_set_path(modeldata, paste0(param, "_prior"), set_prior(param, dist, ...))
}

#' Stage or retrieve intermediate inputs between components
#'
#' @description The staging area (`.staging`) holds intermediate objects that
#'   one component passes on to another, but that are not part of the final
#'   modeldata (it is dropped after compilation). For example, the
#'   concentrations component stages the raw measurements, which
#'   [load_per_case_calibrate()] later uses.
#'
#'   - `md_set_staging("measurements", x)` stages `x` as `measurements`.
#'   - `md_get_staging("measurements")` retrieves it. Use `default = NULL` if
#'     the staging component is optional.
#'
#' @param name Name of the staged object.
#' @param value The object to stage.
#' @inheritParams md_get
#' @return `md_set_staging()`: the modeldata, invisibly. `md_get_staging()`:
#'   the staged object.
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
#' @description Checks are functions that are run at the end of
#'   [modeldata_compile()], after all components and derivations, as
#'   `check(md, data, assumptions)`: `md` is the compiled modeldata
#'   environment, `data` and `assumptions` are the central inputs from
#'   [sewer_data()] and [sewer_assumptions()]. Checks should throw an error
#'   or inform the user, their return value is ignored.
#'
#'   - `md_set_check("check_replicate_ids", function(md, ...) {...})`
#'     registers a check (replacing any check of the same name).
#'   - `md_get_check("check_replicate_ids")` retrieves it.
#'
#' @details Checks receive the modeldata as `md`, not as `modeldata`, so
#'   inside a check function, modeldata accessors such as [md_get()] must be
#'   given `modeldata = md` explicitly. Do not use setters in checks: after
#'   compilation, changes are not carried over to the modeldata.
#'
#' @param name Name of the check.
#' @param check The check function, with signature
#'   `function(md, data, assumptions)` (or `function(md, ...)`).
#' @inheritParams md_get
#' @return `md_set_check()`: the modeldata, invisibly. `md_get_check()`: the
#'   check function.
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

#' Check that a name is a single variable name (not a `$`-path)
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
#' @description Internal workhorse of [md_get()]: assumes the variable is not
#'   yet present (or returns it if it is), and errors if it is not derivable.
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

#' Retrieve user data / assumptions for a component
#'
#' @description Implement the input precedence rule: an input passed directly
#'   to the component helper beats the same input supplied centrally via
#'   [sewer_data()] (for `md_get_data()`) or [sewer_assumptions()] (for
#'   `md_get_assumptions()`). If both are supplied with different values, an
#'   error is thrown. For assumptions, inputs that have a default in
#'   [sewer_assumptions()] are only conflict-checked when they were explicitly
#'   supplied by the user.
#'
#' @param slot The component slot requesting the input.
#' @param arg Name of the helper argument holding the direct input.
#' @param ... Not used. Forces `central` and `modeldata` to be named.
#' @param central Name of the input in the central data/assumptions list
#'   (defaults to `arg`).
#' @param modeldata Modeldata environment. If omitted, it is looked up in the
#'   calling environment, see [md_caller_modeldata()].
#' @return The input value (may be `NULL` if not supplied anywhere).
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
    slot, arg, central = central, type = "assumptions", modeldata = modeldata
  )
}

#' Shared implementation of [md_get_data()] and [md_get_assumptions()]
#'
#' @inheritParams md_get_input
#' @param type One of `"data"` or `"assumptions"`.
#' @param modeldata Modeldata environment.
#' @return The input value (may be `NULL` if not supplied anywhere).
#' @keywords internal
take_input <- function(slot, arg, central = arg,
                       type = c("data", "assumptions"), modeldata) {
  type <- rlang::arg_match(type)
  md <- modeldata
  direct <- md_spec(md, slot, arg, default = NULL)
  pool <- md_get_path(md, ".spec")[[type]]
  central_value <- pool[[central]]

  if (!is.null(direct) && !is.null(central_value)) {
    # Assumptions with defaults in sewer_assumptions() are only conflict-
    # checked when they were explicitly supplied by the user.
    check <- TRUE
    if (type == "assumptions") {
      explicit <- attr(pool, "explicit")
      if (is.null(explicit)) {
        # plain list without explicitness info: fall back to checking all
        # names except those with non-NULL defaults in sewer_assumptions()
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
#' @description Returns the package registry by default; a modeldata
#'   environment can carry an override in `.derivation_registry` (used by
#'   unit tests).
#' @keywords internal
md_registry <- function(md) {
  registry <- md_get_path(md, ".derivation_registry")
  if (is.null(registry)) {
    registry <- modeldata_derivations()
  }
  registry
}

#' Get (and lazily build) the provides-path -> derivation-unit index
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

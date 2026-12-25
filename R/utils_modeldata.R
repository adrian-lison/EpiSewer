#' Template function
#'
#' @description This function does not actually do anything. It only serves as
#'   a template for the documentation of other functions using inheritance.
#'
#' @return A `model_component` object that describes this part of the model
#'   specification. You can pass it to the corresponding module function (e.g.
#'   [model_measurements()] or [model_infections()]), which is in turn passed
#'   to [EpiSewer()].
#' @keywords internal
template_model_helpers <- function() { }

#' Get modeling functions for a component (internal function)
#'
#' Get all available modeling functions for a given component. Argument defaults
#' are such that helpers are returned as a comma-separated list of roxygen
#' function links.
#'
#' @param component A character vector with the name of the component
#' @param collapse A character used to collapse helpers into one string. Default
#'   is NULL (do not collapse).
#' @param prefix A prefix to add to each function name
#' @param suffix A suffix to add to each function name
#'
#' @return A character vector with all available modeling functions for the
#'   component. If collapse is not NULL, the helper functions are collapsed into
#'   a single string.
#' @keywords internal
component_functions_ <- function(component, collapse = "\n",
                                 prefix = "- [", suffix = "()]") {
  if (!component %in% all_components()) {
    err_message <- c(
      paste(
        "No valid component provided.",
        "Must be one out of:"
      ),
      all_components()
    )
    names(err_message) <- c("!", rep("*", length(err_message) - 1))
    cli::cli_abort(err_message)
  }
  all_fs <- names(rlang::ns_env("EpiSewer"))
  arg_fs <- all_fs[stringr::str_detect(
    # this excludes functions ending with _
    all_fs, paste0("^", component, "_", ".*(?<!_)$")
  )]

  # sort values in arg_fs according to following scheme
  # 1. values ending with "_none" first
  # 2. values ending with "_observe" second
  # 3. values ending with "_assume" third
  # 4. values ending with "_estimate" fourth
  # 5. values ending with "_estimate" plus another suffix fifth
  arg_fs_none <- arg_fs[stringr::str_detect(arg_fs, "_none$")]
  arg_fs_observe <- arg_fs[stringr::str_detect(arg_fs, "_observe$")]
  arg_fs_assume <- arg_fs[stringr::str_detect(arg_fs, "_assume$")]
  arg_fs_estimate <- arg_fs[stringr::str_detect(arg_fs, "_estimate$")]
  arg_fs_estimate_other <- arg_fs[stringr::str_detect(arg_fs, "_estimate_")]
  arg_fs_estimate_other <- arg_fs_estimate_other[
    !arg_fs_estimate_other %in% c(
      arg_fs_none, arg_fs_observe, arg_fs_assume, arg_fs_estimate
    )
  ]
  arg_fs_sorted <- c(
    arg_fs_none, arg_fs_observe, arg_fs_assume, arg_fs_estimate, arg_fs_estimate_other
  )

  if (length(arg_fs_sorted) > 0) {
    helpers <- paste0(prefix, arg_fs_sorted, suffix)
  } else {
    helpers <- c()
  }
  if (!is.null(collapse)) {
    return(paste(helpers, collapse = collapse))
  } else {
    return(helpers)
  }
}

#' Get a list of modeling functions for a component
#'
#' @description This function returns a list of all available modeling functions
#'   for a given component.
#'
#' @inheritParams component_functions_
#'
#' @return A character vector with all available modeling functions for the
#'   component.
#' @export
component_functions <- function(component) {
  component_functions_(
    component,
    collapse = NULL, prefix = "", suffix = "()"
  )
}

#' Define a prior in modeldata
#'
#' @description Constructs the prior specification for the parameter `param`,
#'   which is stored in the `.priors` section of modeldata (see
#'   [md_set_prior()]). The specification is a list with the name of the
#'   parameter (`param`), the name of the distribution (`dist`), and the
#'   parameters of the distribution (`params`). When the job is created, the
#'   specification is translated into the Stan data variable `<param>_prior`
#'   and a human-readable description (see [prior_stan_data()]).
#'
#'   Usually, you specify the parameters of `dist` directly (e.g. `mu` and
#'   `sigma` for a normal prior). For convenience, the following alternative
#'   parameterizations are also supported and converted to `mu` and `sigma`:
#'   - Normal prior via quantiles: use `dist = "normal"` with `two_sigma`, or
#'     with `q5` and `q95` (see [set_prior_normal()]).
#'   - Truncated normal prior via quantiles: use
#'     `dist = "truncated normal"` with `two_sigma`, or with `q5` and `q95`
#'     (see [set_prior_trunc_normal()]).
#'   - Normal prior on the log scale: use `dist = "normal"` with any of
#'     `unit_median`, `unit_q5`, `unit_q95` and `unit_factor` (see
#'     [set_prior_normal_log()]).
#'
#' @param param Name of the parameter for which the prior is defined.
#' @param dist Name of the prior distribution.
#' @param ... Named prior parameters. Stan reads them by position, so they
#'   must be given in the order expected by the Stan model.
#' @param vectorized If `TRUE`, the parameter has several components (e.g.
#'   the components of a mixture), and each prior parameter is a vector with
#'   one element per component. The prior is then passed to Stan as a matrix
#'   with one row per component and one column per prior parameter, even if
#'   there is only one component.
#' @return Prior specification for modeldata.
#' @keywords internal
set_prior <- function(param, dist = "normal", ..., vectorized = FALSE) {
  args <- list(...)
  arg_names <- names(args)
  log_params <- c("unit_median", "unit_q5", "unit_q95", "unit_factor")
  alt_params <- c("two_sigma", "q5", "q95")
  if (any(arg_names %in% log_params)) {
    if (dist != "normal") {
      cli::cli_abort(
        "Unit-scale prior parameters are only supported for normal priors.",
        .internal = TRUE
      )
    }
    return(set_prior_normal_log(param, ...))
  }
  if (any(arg_names %in% alt_params)) {
    if (dist == "normal") {
      return(set_prior_normal(param, ...))
    } else if (dist %in% c("truncated normal", "truncated-normal")) {
      return(set_prior_trunc_normal(param, ...))
    }
    cli::cli_abort(paste0(
      "Quantile-based prior parameters are not supported for `dist = \"",
      dist, "\"`."
    ), .internal = TRUE)
  }
  if (length(args) == 0 || is.null(arg_names) || any(arg_names == "")) {
    cli::cli_abort(
      "All parameters of the prior for `{param}` must be named.",
      .internal = TRUE
    )
  }
  if (vectorized && length(unique(lengths(args))) != 1) {
    cli::cli_abort(paste(
      "All parameters of the vectorized prior for `{param}` must have the",
      "same length."
    ), .internal = TRUE)
  }

  list(param = param, dist = dist, params = args, vectorized = vectorized)
}

#' Define an unused prior in modeldata
#'
#' @description Some parameters of the Stan model are not used in every model
#'   specification. Their prior is still passed to Stan, but with length zero
#'   (`numeric(0)`), or with a fixed placeholder if the Stan model declares
#'   the prior with a fixed length.
#'
#' @param param Name of the parameter.
#' @param placeholder The value passed to Stan as `<param>_prior`.
#' @return Prior specification for modeldata, with `dist = "none"`.
#' @keywords internal
set_prior_none <- function(param, placeholder = numeric(0)) {
  list(param = param, dist = "none", params = list(), placeholder = placeholder)
}

#' Translate prior specifications for Stan
#'
#' @description `prior_stan_data()` returns the numeric prior parameters that
#'   are passed to Stan as `<param>_prior`. The parameters are concatenated in
#'   the order in which they were specified, or combined into a matrix with
#'   one column per parameter if the prior is vectorized. For an unused prior,
#'   the placeholder is returned.
#'
#'   `prior_text()` returns a human-readable description of the prior, or
#'   `NULL` for an unused prior.
#'
#'   `modeldata_prior_data()` and `modeldata_prior_text()` apply these
#'   functions to all priors in the `.priors` section of modeldata and name
#'   the results `<param>_prior` and `<param>_prior_text`, respectively.
#'
#' @param prior A prior specification, as returned by [set_prior()] or
#'   [set_prior_none()].
#' @param priors The `.priors` section of modeldata.
#' @keywords internal
prior_stan_data <- function(prior) {
  if (prior$dist == "none") {
    return(prior$placeholder)
  }
  params <- prior$params
  names(params) <- NULL
  if (isTRUE(prior$vectorized)) {
    return(do.call(cbind, params))
  }
  unlist(params)
}

#' @rdname prior_stan_data
prior_text <- function(prior) {
  if (prior$dist == "none") {
    return(NULL)
  }
  text_parts <- c(list(param = prior$param, dist = prior$dist), prior$params)
  paste(names(text_parts), "=", text_parts, collapse = ", ")
}

#' @rdname prior_stan_data
modeldata_prior_data <- function(priors) {
  if (length(priors) == 0) {
    return(list())
  }
  setNames(lapply(priors, prior_stan_data), paste0(names(priors), "_prior"))
}

#' @rdname prior_stan_data
modeldata_prior_text <- function(priors) {
  if (length(priors) == 0) {
    return(list())
  }
  texts <- lapply(priors, prior_text)
  texts <- texts[!vapply(texts, is.null, logical(1))]
  setNames(texts, paste0(names(texts), "_prior_text"))
}

#' Define a normal prior in modeldata
#'
#' @param param Name of the parameter for which the prior is defined.
#' @param mu Mean.
#' @param sigma Standard deviation.
#' @param two_sigma Two times the standard deviation. Useful for defining priors
#'   via the two-sigma rule-of-thumb (approximately 95% of probability mass).
#' @param q5 Lower quantile (5%).
#' @param q95 Upper quantile (95%).
#'
#' @return Prior specification for modeldata.
#' @keywords internal
set_prior_normal <- function(
    param, mu = NULL, sigma = NULL, two_sigma = NULL,
    q5 = NULL, q95 = NULL) {
  if (!is.null(q5) && !is.null(q95)) {
    if (q5 > q95) {
      cli::cli_abort(
        "The lower quantile (q5) must be smaller than the upper quantile (q95)",
      )
    }
    mu <- (q5 + q95) / 2
    sigma <- (q95 - q5) / (2 * qnorm(0.95))
  } else {
    if (is.null(mu)) {
      cli::cli_abort(
        "mu must be supplied for the normal prior",
        .internal = TRUE
      )
    }
    if (is.null(sigma)) {
      if (is.null(two_sigma)) {
        cli::cli_abort(
          "Either sigma or two_sigma must be supplied for the normal prior",
          .internal = TRUE
        )
      } else {
        sigma <- two_sigma / 2
      }
    }
  }
  return(set_prior(param = param, dist = "normal", mu = mu, sigma = sigma))
}

#' Define a normal prior on the log scale in modeldata using median and factor
#'
#' @description This parameterization is useful to define a best guess for the
#'   value of a parameter (median), and a maximum factor by which we expect to
#'   deviate from that guess.
#'
#' @param param Name of the parameter for which the prior is defined.
#' @param unit_median Median on the unit/natural scale.
#' @param unit_q5 5% quantile of the distribution on the unit scale.
#' @param unit_q95 95% quantile of the distribution on the unit scale.
#' @param unit_factor By which factor do we expect the true parameter value to
#'   differ at most from our prior median? For example, `unit_factor = 2` would
#'   mean that we expect the true parameter to be at most twice our prior
#'   median, and at least half of our prior median. This uses the two-sigma
#'   rule-of-thumb. Must be specified together with `unit_median.`
#' @param paste_dist Additional information that should be pasted to the dist
#'   description.
#'
#' @details A normal prior on the log scale is effectively a log-normal prior on
#'   the unit/natural scale.
#'
#' @return Prior specification for modeldata.
#' @keywords internal
set_prior_normal_log <- function(param,
                                 unit_median = NULL,
                                 unit_q5 = NULL, unit_q95 = NULL,
                                 unit_factor = NULL, paste_dist = "") {
  if (!is.null(unit_median)) {
    mu <- log(unit_median)
    if (!is.null(unit_q5) || !is.null(unit_q95)) {
      sigma <- get_lognormal_sigma_alternative(
        mu = mu, unit_q5 = unit_q5, unit_q95 = unit_q95
      )
    } else if (!is.null(unit_factor)) {
      sigma <- log(unit_factor) / 2
    } else {
      cli::cli_abort(paste(
        "You need to specify one additional argument besides",
        "`unit_median` to define the prior."
      ))
    }
  } else {
    if (!is.null(unit_q5) && !is.null(unit_q95)) {
      mu <- get_lognormal_mu_alternative(unit_q5 = unit_q5, unit_q95 = unit_q95)
      sigma <- get_lognormal_sigma_alternative(mu = mu, unit_q95 = unit_q95)
    } else {
      cli::cli_abort(paste(
        "Please specify either `unit_median`, or both `unit_q5` and",
        "`unit_q95` to define the prior."
      ))
    }
  }
  prior <- set_prior(
    param = param, dist = paste0("normal", paste_dist), mu = mu, sigma = sigma
  )
  return(prior)
}

#' Define a truncated normal prior in modeldata
#'
#' @description This function defines a truncated normal prior (truncation at
#'   zero) for a parameter in modeldata.
#'
#' @param param Name of the parameter for which the prior is defined.
#' @param mu Mean (not accounting for truncation).
#' @param sigma Standard deviation (not accounting for truncation).
#' @param two_sigma Two times the standard deviation (not accounting for
#'   truncation). Useful for defining priors via the two-sigma rule-of-thumb
#'   (approximately 95% of probability mass).
#' @param q5 Lower quantile (5%).
#' @param q95 Upper quantile (95%).
#'
#' @return Prior specification for modeldata.
#' @keywords internal
set_prior_trunc_normal <- function(
    param, mu = NULL, sigma = NULL, two_sigma = NULL,
    q5 = NULL, q95 = NULL) {
  if (!is.null(q5) && !is.null(q95)) {
    if (q5 > q95) {
      cli::cli_abort(
        "The lower quantile (q5) must be smaller than the upper quantile (q95)",
      )
    }
    params <- find_mu_sigma_truncnorm(q5_target = q5, q95_target = q95)
    mu <- params$mu
    sigma <- params$sigma
  } else {
    if (is.null(mu)) {
      cli::cli_abort(
        "mu must be supplied for the normal prior",
        .internal = TRUE
      )
    }
    if (is.null(sigma)) {
      if (is.null(two_sigma)) {
        cli::cli_abort(
          "Either sigma or two_sigma must be supplied for the normal prior",
          .internal = TRUE
        )
      } else {
        sigma <- two_sigma / 2
      }
    }
  }
  return(set_prior(param = param, dist = "truncated-normal", mu = mu, sigma = sigma))
}

#' Find mu and sigma of a truncated normal distribution for given quantiles
#'
#' @description This function estimates the parameters `mu` and `sigma` of a
#'   normal distribution truncated at zero, such that the 5% and 95% quantiles
#'   of the distribution match the specified target quantiles.
#'
#' @param q5_target The target quantile at 5% (lower bound).
#' @param q95_target The target quantile at 95% (upper bound).
#'
#' @return A list containing the estimated `mu` and `sigma` for the truncated
#'   normal distribution that matches the specified quantiles.
#' @keywords internal
find_mu_sigma_truncnorm <- function(q5_target, q95_target) {
  # Check if the target quantiles are valid
  if (q5_target > q95_target) {
    cli::cli_abort(paste0(
      "Provided 5% and 95% quantiles are invalid: ",
      q5_target, " - ", q95_target, "."
    ))
  }

  if (q5_target == q95_target) {
    return(list(mu = q5_target, sigma = 0)) # fixed value
  }

  # Initial guesses
  mu_start <- (q5_target + q95_target) / 2
  sigma_start <- (q95_target - q5_target) / (qnorm(0.95) - qnorm(0.05))

  # Objective function: squared error between target and actual quantiles
  objective_fn <- function(params, q5_target, q95_target) {
    mu <- params[1]
    sigma <- params[2]
    if (sigma <= 0) {
      return(1e10)
    } # penalize invalid sigma

    # Compute the 5% and 95% quantiles of the truncated normal
    q5_model <- extraDistr::qtnorm(0.05, a = 0, b = Inf, mean = mu, sd = sigma)
    q95_model <- extraDistr::qtnorm(0.95, a = 0, b = Inf, mean = mu, sd = sigma)

    # Return sum of squared errors
    sum((q5_model - q5_target)^2 + (q95_model - q95_target)^2)
  }

  # Optimize to minimize the quantile error
  result <- optim(
    par = c(mu_start, sigma_start),
    fn = objective_fn,
    q5_target = q5_target,
    q95_target = q95_target,
    method = "L-BFGS-B",
    lower = c(-Inf, 1e-6), # sigma must be positive
    control = list(fnscale = 1)
  )

  mu <- result$par[1]
  sigma <- result$par[2]

  # check if target quantiles match realized quantiles (tolerance of 1e-2)
  q5_error <- abs(extraDistr::qtnorm(0.05, mu, sigma, a = 0) - q5_target)
  q95_error <- abs(extraDistr::qtnorm(0.95, mu, sigma, a = 0) - q95_target)
  if (q5_error > 1e-3 || q95_error > 1e-3) {
    cli::cli_warn(paste0(
      "90% interval of truncated normal prior could not be exactly calibrated ",
      "(specified interval: ", q5_target, " - ", q95_target, ", ",
      "realized interval: ",
      round(extraDistr::qtnorm(0.05, mu, sigma, a = 0), 3),
      " - ",
      round(extraDistr::qtnorm(0.95, mu, sigma, a = 0), 3),
      "). ",
      "This typically happens when the specified quantiles are rather extreme."
    ))
  }

  list(mu = mu, sigma = sigma)
}

#' Provide initialization value for a parameter based on the supplied prior with location and scale
#'
#' @description Initialization using the prior is often better than initializing
#'   with zero (and if the parameter is strictly positive, zero is not possible
#'   at all). This function provides as init value the location of the prior
#'   plus 1/4 of the scale. This ensure a positive init even if the
#'   mean is zero (useful for truncated normal priors for example.)
#'
#' @param prior Prior for the parameter, either as a specification returned by
#'   [set_prior()] or as the numeric prior parameters returned by
#'   [md_get_prior()]. Should be a location and scale prior (first element
#'   location, second element scale).
#'
#' @details If the provided prior has zero variance, it is assumed that the
#'   parameter will not be sampled and an empty init is returned.
#'
#' @return Location of the prior plus 1/4 of the scale.
#' @keywords internal
init_from_location_scale_prior <- function(prior, enforce_positive = FALSE) {
  if (is.list(prior)) {
    prior_data <- prior_stan_data(prior)
  } else {
    prior_data <- prior
  }
  if (prior_data[2] > 0) {
    init <- prior_data[1] + prior_data[2] / 4
    if (enforce_positive && init < 0) {
      init <- prior_data[2] / 4
    }
    return(init)
  } else {
    return(numeric(0))
  }
}

add_dummy_data <- function(modeldata, dummies) {
  for (dat in dummies) {
    md_set(dat, numeric(0))
  }
  modeldata
}

add_dummy_priors <- function(modeldata, params) {
  for (param in params) {
    md_set_prior_none(param)
  }
  modeldata
}

add_dummy_inits <- function(modeldata, dummies) {
  for (param in dummies) {
    md_set_init_none(param)
  }
  modeldata
}

#' Print a `modeldata` object
#'
#' @param type If "structure", the model structure is printed. If "data", the
#'   modeldata content (data, inits, metainfo) is printed.
#' @export
#' @keywords internal
print.modeldata <- function(x, type = "structure", ...) {
  if (type == "structure") {
    print(x$.str)
  } else if (type == "data") {
    print.default(x[!names(x) %in% c(
      ".str", ".checks", ".spec"
    )])
  } else {
    print.default(x)
  }
}

#' Print a `modelstructure` object
#'
#' @export
#' @keywords internal
print.modelstructure <- function(x, ...) {
  output <- sapply(names(x), function(module) {
    if (length(x[[module]]) > 0) {
      comp_output <- sapply(names(x[[module]]), function(component) {
        if (length(x[[module]][[component]][[1]]) > 0) {
          a <- x[[module]][[component]][[1]]
          details <- paste0(
            " (", paste(paste0(names(a), " = ", a), collapse = ", "), ")"
          )
          paste0(" |- ", names(x[[module]][[component]])[1], details)
        } else {
          paste0(" |- ", names(x[[module]][[component]])[1])
        }
      })
      paste0(module, "\n", paste(comp_output, collapse = "\n"))
    } else {
      NULL
    }
  })
  cat(paste(output[!sapply(output, is.null)], collapse = "\n\n"))
}

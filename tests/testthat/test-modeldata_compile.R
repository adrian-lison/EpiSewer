# Unit tests for model components, the compilation of modeldata, and the
# modeldata accessors (md_get(), md_set() and friends).

make_test_component <- function(name = "widget_observe",
                                slot = "concentrations",
                                value = 1,
                                requires_data = character(0),
                                requires_assumptions = character(0)) {
  # emulates a component helper, whose local variables are captured
  helper <- function(value_arg = value, extra = "abc") {
    model_component(name,
      slot,
      {
        modeldata$test_value <- value_arg
        modeldata$.metainfo$test_extra <- extra
        return(modeldata)
      },
      requires_data = requires_data,
      requires_assumptions = requires_assumptions
    )
  }
  helper()
}

test_that("model_component captures arguments and executes against modeldata", {
  comp <- make_test_component(value = 42)
  expect_s3_class(comp, "model_component")
  expect_equal(comp$args$value_arg, 42)
  expect_equal(comp$args$extra, "abc")

  md <- md_new()
  result <- comp$component(modeldata = md)
  expect_true(inherits(result, "modeldata"))
  expect_equal(md$test_value, 42)
  expect_equal(md$.metainfo$test_extra, "abc")
})

test_that("model_component validates name and slot", {
  expect_error(
    model_component(42, "noise", {
      modeldata
    }),
    "single character"
  )
  expect_error(
    model_component("x", "not_a_slot", {
      modeldata
    }),
    "must be one of"
  )
})

test_that("modeldata_compile publishes args to the spec tree before bodies run", {
  # the concentrations body reads an argument of the noise component
  comp_a <- local({
    x <- 5
    model_component("comp_a", "concentrations", {
      modeldata$seen_noise_arg <- md_spec(modeldata, "noise", "my_arg")
      return(modeldata)
    })
  })
  comp_b <- local({
    my_arg <- "from_noise"
    model_component("comp_b", "noise", {
      return(modeldata)
    })
  })
  md <- modeldata_compile(list(comp_a, comp_b))
  expect_equal(md$seen_noise_arg, "from_noise")
})

test_that("md_spec errors without default and falls back with default", {
  md <- md_new()
  md$.spec <- list(noise = list(.helper = "noise_estimate", replicates = TRUE))
  expect_true(md_spec(md, "noise", "replicates"))
  expect_equal(md_spec(md, "noise", "absent", default = 99), 99)
  expect_equal(md_spec(md, "unspecified_slot", "x", default = 7), 7)
  expect_error(md_spec(md, "noise", "absent"), "does not provide")
})

test_that("md_get_data prefers direct args and detects conflicts", {
  md <- md_new()
  md$.spec <- list(
    data = list(measurements = data.frame(a = 1)),
    assumptions = list(),
    concentrations = list(
      .helper = "concentrations_observe",
      measurements = data.frame(a = 2)
    )
  )
  expect_error(
    md_get_data("concentrations", "measurements", modeldata = md),
    "different data for `measurements` in sewer_data\\(\\) and concentrations_observe\\(\\)"
  )
  # equal values do not conflict, and the direct input is used
  md$.spec$data$measurements <- data.frame(a = 2)
  expect_equal(
    md_get_data("concentrations", "measurements", modeldata = md),
    data.frame(a = 2)
  )
  # input supplied only centrally
  md$.spec$concentrations$measurements <- NULL
  expect_equal(
    md_get_data("concentrations", "measurements", modeldata = md),
    data.frame(a = 2)
  )
})

test_that("md_get_assumptions exempts defaulted assumptions from conflict checks", {
  md <- md_new()
  # for plain lists without explicitness info (e.g. the packaged assumption
  # sets), min_cases is exempt because it has a default in sewer_assumptions()
  md$.spec <- list(
    data = list(),
    assumptions = list(min_cases = 10, generation_dist = c(0.5, 0.5)),
    load_per_case = list(.helper = "load_per_case_calibrate", min_cases = 20),
    generation_dist = list(
      .helper = "generation_dist_assume", generation_dist = c(0.4, 0.6)
    )
  )
  expect_equal(
    md_get_assumptions("load_per_case", "min_cases", modeldata = md),
    20
  )
  expect_error(
    md_get_assumptions("generation_dist", "generation_dist", modeldata = md),
    "different assumptions for `generation_dist`"
  )
  # with explicitness info, an explicitly supplied min_cases is checked
  attr(md$.spec$assumptions, "explicit") <- c("min_cases", "generation_dist")
  expect_error(
    md_get_assumptions("load_per_case", "min_cases", modeldata = md),
    "different assumptions for `min_cases`"
  )
})

test_that("preflight aggregates missing inputs over all components", {
  comp_a <- make_test_component(
    name = "widget_observe", slot = "concentrations",
    requires_data = "measurements"
  )
  comp_b <- local({
    limit_of_detection <- NULL
    model_component("lod_thing",
      "LOD",
      {
        modeldata
      },
      requires_assumptions = "limit_of_detection"
    )
  })
  err <- expect_error(
    modeldata_compile(list(comp_a, comp_b)),
    "Please provide the following information to widget_observe"
  )
  expect_match(conditionMessage(err), "lod_thing")
  expect_match(conditionMessage(err), "limit_of_detection")
  expect_match(conditionMessage(err), "measurements")

  # no error if the inputs are provided centrally
  md <- modeldata_compile(
    list(comp_a, comp_b),
    data = list(measurements = data.frame(a = 1)),
    assumptions = list(limit_of_detection = 2)
  )
  expect_true(inherits(md, "modeldata"))
})

test_that("preflight supports alternatives and function-form requirements", {
  comp <- make_test_component(
    name = "calib", slot = "load_per_case",
    requires_data = "min_cases|cases"
  )
  expect_error(
    modeldata_compile(list(comp)),
    "min_cases or cases"
  )
  expect_no_error(
    modeldata_compile(list(comp), data = list(cases = data.frame(a = 1)))
  )

  comp_fn <- local({
    model_component("conditional",
      "incubation_dist",
      {
        modeldata
      },
      requires_assumptions = function(spec) {
        if (identical(spec$assumptions$mode, "on")) {
          "special_input"
        } else {
          character(0)
        }
      }
    )
  })
  expect_no_error(modeldata_compile(list(comp_fn)))
  expect_error(
    modeldata_compile(
      list(comp_fn),
      assumptions = list(mode = "on")
    ),
    "special_input"
  )
})

test_that("md_get resolves chained derivations with memoization", {
  registry <- list(
    a = md_derive("a", requires = "base", fn = function(md) {
      counter <- md_get_path(md, "counter_a")
      md$counter_a <- (if (is.null(counter)) 0 else counter) + 1
      list(a = md$base + 1)
    }),
    b = md_derive("b", requires = "a", fn = function(md) {
      list(b = md$a * 10)
    }),
    multi = md_derive(
      c("c1", ".metainfo$c2"),
      requires = "b",
      fn = function(md) {
        list(c1 = md$b + 1, ".metainfo$c2" = md$b + 2)
      }
    )
  )
  md <- md_new()
  md$.derivation_registry <- registry
  md$base <- 1

  expect_equal(md_get("c1", modeldata = md), 21)
  expect_equal(md$a, 2)
  expect_equal(md$b, 20)
  expect_equal(md$.metainfo$c2, 22)
  # results are memoized, so repeated calls do not recompute them
  expect_equal(md_get("a", modeldata = md), 2)
  expect_equal(md$counter_a, 1)
})

test_that("md_get reports cycles with the derivation chain", {
  registry <- list(
    x = md_derive("x", requires = "y", fn = function(md) list(x = md$y)),
    y = md_derive("y", requires = "x", fn = function(md) list(y = md$x))
  )
  md <- md_new()
  md$.derivation_registry <- registry
  err <- expect_error(md_get("x", modeldata = md), "Circular dependency")
  expect_match(conditionMessage(err), "x <- y <- x")
})

test_that("md_get gives an informative error for underivable variables", {
  md <- md_new()
  md$.derivation_registry <- list()
  md$.current <- "some_component"
  err <- expect_error(md_get("nonexistent", modeldata = md), "no registered derivation")
  expect_match(conditionMessage(err), "some_component")
})

test_that("md_get returns default only for absent, underivable variables", {
  registry <- list(
    a = md_derive("a", requires = "base", fn = function(md) list(a = md$base))
  )
  md <- md_new()
  md$.derivation_registry <- registry
  md$present <- 5
  expect_equal(md_get("present", default = 0, modeldata = md), 5)
  expect_null(md_get("nonexistent", default = NULL, modeldata = md))
  # the default is returned if the derivation is not satisfiable
  expect_equal(md_get("a", default = -1, modeldata = md), -1)
  expect_false(md_has_path(md, "a"))
  # a satisfiable derivation is resolved and memoized, ignoring the default
  md$base <- 3
  expect_equal(md_get("a", default = -1, modeldata = md), 3)
  expect_equal(md$a, 3)
})

test_that("md_get forces default and modeldata to be named", {
  md <- md_new()
  md$x <- 1
  expect_error(md_get("x", md), "must be empty")
  expect_error(md_get_data("concentrations", "measurements", md), "must be empty")
})

test_that("md_get_metainfo reads metainfo variables by name", {
  md <- md_new()
  md$.metainfo$length_x <- 7
  expect_equal(md_get_metainfo("length_x", modeldata = md), 7)
  expect_equal(md_get_metainfo("absent", default = 0, modeldata = md), 0)
  expect_error(md_get_metainfo(".metainfo$length_x", modeldata = md), "without")
})

test_that("md_get finds the calling component's modeldata implicitly", {
  md <- md_new()
  md$x <- 42
  md$.metainfo$y <- 43
  body_like <- function(modeldata) {
    direct <- md_get("x")
    # the lookup also works from closures defined in the body
    nested <- vapply(1:2, function(i) md_get("x") + i, numeric(1))
    list(direct, nested, md_get_metainfo("y"))
  }
  expect_equal(body_like(md), list(42, c(43, 44), 43))

  # a compiled modeldata (plain list) is rejected
  expect_error((function(modeldata) md_get("x"))(list(x = 1)), "not a")
  # error if no modeldata is in scope
  expect_error((function(md) md_get("x"))(md), "No `modeldata` found")
})

test_that("implicit modeldata lookup never reaches the global environment", {
  md_global <- md_new()
  md_global$x <- 1
  assign("modeldata", md_global, envir = globalenv())
  on.exit(rm("modeldata", envir = globalenv()))
  f <- function(md) md_get("x")
  environment(f) <- asNamespace("EpiSewer")
  expect_error(f(md_global), "No `modeldata` found")
})

test_that("md_set and friends write to the calling component's modeldata", {
  md <- md_new()
  body_like <- function(modeldata) {
    md_set("outliers", TRUE)
    md_set_metainfo("length_I", 20)
    md_set_init("epsilon", rep(1e-4, 3))
    md_set_prior("epsilon", dist = "gev", mu = 0, sigma = 2e-8, xi = 4)
    md_set_staging("flows", "staged")
    invisible(modeldata)
  }
  body_like(md)
  expect_true(md$outliers)
  expect_equal(md$.metainfo$length_I, 20)
  expect_equal(md$.init$epsilon, rep(1e-4, 3))
  expect_equal(md$.priors$epsilon, set_prior(
    "epsilon",
    dist = "gev", mu = 0, sigma = 2e-8, xi = 4
  ))
  expect_equal(md$.staging$flows, "staged")

  # getters
  expect_equal(md_get_prior("epsilon", modeldata = md), c(0, 2e-8, 4))
  expect_equal(
    md_get_prior("epsilon", spec = TRUE, modeldata = md), md$.priors$epsilon
  )
  expect_null(md_get_prior("absent", default = NULL, modeldata = md))
  expect_equal(md_get_init("epsilon", modeldata = md), rep(1e-4, 3))
  expect_null(md_get_init("absent", default = NULL, modeldata = md))
})

test_that("inits of parameters that are not sampled are placeholders", {
  md <- md_new()
  md_set_init_none("epsilon", modeldata = md)
  md_set_init_none(
    "scp_break_delays",
    placeholder = matrix(1), modeldata = md
  )
  expect_equal(md_get_init("epsilon", modeldata = md), numeric(0))
  expect_equal(md_get_init("scp_break_delays", modeldata = md), matrix(1))
  expect_error(md_set_init_none("a$b", modeldata = md), "without")
})

test_that("unused priors are passed to Stan as placeholders", {
  md <- md_new()
  md_set_prior_none("eta", modeldata = md)
  md_set_prior_none("R_sd_change", placeholder = c(-1, -1), modeldata = md)
  expect_equal(md_get_prior("eta", modeldata = md), numeric(0))
  expect_equal(md_get_prior("R_sd_change", modeldata = md), c(-1, -1))
  # unused priors have no description
  expect_null(prior_text(md$.priors$eta))
})

test_that("priors can only be set via md_set_prior()", {
  md <- md_new()
  expect_error(md_set("eta_prior", numeric(0), modeldata = md), "md_set_prior")
  expect_error(md_set_prior("x", "normal", 0, 1, modeldata = md), "named")
})

test_that("priors are translated into Stan data and descriptions", {
  priors <- list(
    epsilon = set_prior("epsilon", "gev", mu = 0, sigma = 2e-8, xi = 4),
    eta = set_prior_none("eta"),
    shedding_dist_mean = set_prior(
      "shedding_dist_mean", "truncated normal",
      mu = c(0.1, 0.12), sigma = c(0.002, 0.001), vectorized = TRUE
    )
  )
  expect_equal(modeldata_prior_data(priors), list(
    epsilon_prior = c(0, 2e-8, 4),
    eta_prior = numeric(0),
    shedding_dist_mean_prior = cbind(c(0.1, 0.12), c(0.002, 0.001))
  ))
  expect_equal(modeldata_prior_text(priors), list(
    epsilon_prior_text = "param = epsilon, dist = gev, mu = 0, sigma = 2e-08, xi = 4",
    shedding_dist_mean_prior_text = paste(
      "param = shedding_dist_mean, dist = truncated normal,",
      "mu = c(0.1, 0.12), sigma = c(0.002, 0.001)"
    )
  ))

  # a vectorized prior with a single component is still a matrix
  single <- set_prior(
    "shedding_dist_mean", "truncated normal",
    mu = 0.1, sigma = 0.002, vectorized = TRUE
  )
  expect_equal(prior_stan_data(single), matrix(c(0.1, 0.002), nrow = 1))
  expect_error(
    set_prior("x", "normal", mu = c(0, 1), sigma = 1, vectorized = TRUE),
    "same length"
  )
})

test_that("the job contains the translated priors", {
  job <- build_example_job(sampling = model_sampling(
    outliers = outliers_estimate(
      gev_prior_mu = 0, gev_prior_sigma = 1e-8, gev_prior_xi = 3
    )
  ))
  expect_equal(job$data$epsilon_prior, c(0, 1e-8, 3))
  expect_false(any(grepl("_prior_text$", names(job$data))))
  expect_match(job$priors_text$epsilon_prior_text, "dist = gev", fixed = TRUE)
  # unused priors are passed to Stan, but have no description
  expect_length(job$data$eta_prior, 0)
  expect_null(job$priors_text$eta_prior_text)
})

test_that("staging and checks have dedicated accessors", {
  md <- md_new()
  body_like <- function(modeldata) {
    md_set_staging("flows", data.frame(a = 1))
    md_set_check("my_check", function(md, data, assumptions) "checked")
    invisible(modeldata)
  }
  body_like(md)
  expect_equal(md$.staging$flows, data.frame(a = 1))
  expect_equal(md_get_staging("flows", modeldata = md), data.frame(a = 1))
  expect_null(md_get_staging("absent", default = NULL, modeldata = md))
  check <- md_get_check("my_check", modeldata = md)
  expect_equal(check(md, list(), list()), "checked")
  expect_null(md_get_check("absent", default = NULL, modeldata = md))
  expect_error(md_set_check("bad", "not a function", modeldata = md), "function")
  expect_error(md_set_staging("a$b", 1, modeldata = md), "without")
})

test_that("registered checks run at the end of compilation", {
  comp <- local({
    model_component("checker", "concentrations", {
      md_set("x", 1)
      md_set_check("x_is_one", function(md, data, assumptions) {
        if (!identical(md$x, 2)) cli::cli_abort("check fired")
      })
      return(modeldata)
    })
  })
  expect_error(modeldata_compile(list(comp)), "check fired")
})

test_that("md_set needs modeldata by name and plain names in shortcuts", {
  md <- md_new()
  expect_error(md_set("x", 1, md), "must be empty")
  expect_error(md_set_metainfo(".metainfo$x", 1, modeldata = md), "without")
  expect_error(md_set_init("a$b", 1, modeldata = md), "without")
})

test_that("set_prior supports alternative parameterizations", {
  expect_equal(
    set_prior("x", "normal", q5 = -1, q95 = 1),
    set_prior_normal("x", q5 = -1, q95 = 1)
  )
  expect_equal(
    set_prior("x", "normal", two_sigma = 2, mu = 0),
    set_prior("x", "normal", mu = 0, sigma = 1)
  )
  expect_equal(
    set_prior("x", "truncated normal", q5 = 0.5, q95 = 2),
    set_prior_trunc_normal("x", q5 = 0.5, q95 = 2)
  )
  expect_equal(
    set_prior("x", unit_q5 = 1, unit_q95 = 10),
    set_prior_normal_log("x", unit_q5 = 1, unit_q95 = 10)
  )
  expect_error(set_prior("x", "beta", q5 = 0.1, q95 = 0.9), "not supported")
  # for direct parameterizations, the prior text lists all arguments
  expect_equal(
    prior_text(set_prior("x", "beta", mu = 0.5, sigma = 0.1)),
    "param = x, dist = beta, mu = 0.5, sigma = 0.1"
  )
})

test_that("md_can checks recursive derivability", {
  registry <- list(
    a = md_derive("a", requires = "base", fn = function(md) list(a = 1)),
    b = md_derive("b", requires = "a", fn = function(md) list(b = 2))
  )
  md <- md_new()
  md$.derivation_registry <- registry
  expect_false(md_can(md, "b"))
  md$base <- 0
  expect_true(md_can(md, "b"))
  expect_false(md_can(md, "unknown"))
})

test_that("settle pass resolves satisfiable derivations", {
  registry <- list(
    a = md_derive("a", requires = "base", fn = function(md) list(a = md$base + 1)),
    unsat = md_derive("u", requires = "missing_thing", fn = function(md) list(u = 1))
  )
  comp <- local({
    model_component("basecomp", "concentrations", {
      modeldata$base <- 10
      return(modeldata)
    })
  })
  # use a custom derivation registry for this test
  md <- md_new()
  md$.derivation_registry <- registry
  md$.spec <- list(
    data = list(), assumptions = list(),
    concentrations = c(list(.helper = "basecomp"), comp$args)
  )
  apply_component(comp, md)
  settle_derivations(md)
  expect_equal(md$a, 11)
  expect_false(md_has_path(md, "u"))
})

test_that("apply_component names the failing component and requires a return value", {
  bad <- local({
    model_component("boomer", "noise", {
      cli::cli_abort("something exploded")
    })
  })
  md <- md_new()
  err <- expect_error(apply_component(bad, md), "Error in 'boomer'")
  expect_match(conditionMessage(err), "something exploded")

  noreturn <- local({
    model_component("forgetful", "noise", {
      modeldata$x <- 1
      "not the modeldata"
    })
  })
  md <- md_new()
  expect_error(apply_component(noreturn, md), "did not return the modeldata")
})

test_that("as_modeldata_list sorts, drops NULLs and internal slots", {
  md <- md_new()
  md$zeta <- 1
  md$alpha <- 2
  md$dropme <- NULL
  md$.staging <- list(big = 1:100)
  md$.deriving <- character(0)
  out <- as_modeldata_list(md)
  expect_s3_class(out, "modeldata")
  expect_false(any(c(".staging", ".deriving", "dropme") %in% names(out)))
  expect_true(which(names(out) == "alpha") < which(names(out) == "zeta"))
})

test_that("spec_to_structure builds a modelstructure from the spec tree", {
  spec <- list(
    data = list(), assumptions = list(),
    noise = list(.helper = "noise_estimate", replicates = TRUE),
    horizon = list(.helper = "horizon_assume", horizon = 7)
  )
  str <- spec_to_structure(spec)
  expect_s3_class(str, "modelstructure")
  expect_equal(names(str$measurements$noise), "noise_estimate")
  expect_equal(str$measurements$noise$noise_estimate[["replicates"]], TRUE)
  expect_equal(names(str$forecast$horizon), "horizon_assume")
  expect_output(print(str), "noise_estimate")
})

test_that("duplicate slots are rejected and modules are flattened", {
  comp1 <- make_test_component(name = "c1", slot = "noise")
  comp2 <- make_test_component(name = "c2", slot = "noise")
  expect_error(
    modeldata_compile(list(comp1, comp2)),
    "specified twice"
  )
  module <- new_module("measurements", list(noise = comp1))
  md <- modeldata_compile(list(module))
  expect_equal(md$test_value, 1)
})

test_that("verify_is_component gives helpful errors", {
  expect_error(
    verify_is_component(list(), "noise"),
    "expects an EpiSewer model component"
  )
  comp <- make_test_component(slot = "LOD", name = "LOD_none")
  expect_error(
    verify_is_component(comp, "noise"),
    "specifies the `LOD` component"
  )
  expect_no_error(verify_is_component(comp, "LOD"))
})

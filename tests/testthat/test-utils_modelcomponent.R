# a minimal helper that creates a component, analogous to the public helpers
make_test_component <- function(x = 2, label = "a", slot = "noise") {
  model_component(
    name = "test_helper",
    slot = slot,
    .e = {
      modeldata$result <- x
      modeldata
    }
  )
}

# model_component() ----

test_that("model_component() returns an object with all expected fields", {
  cmp <- make_test_component()
  expect_s3_class(cmp, "model_component")
  expect_named(
    unclass(cmp),
    c(
      "name", "slot", "args", "requires_data", "requires_assumptions",
      "component"
    )
  )
  expect_equal(cmp$name, "test_helper")
  expect_equal(cmp$slot, "noise")
  expect_equal(cmp$requires_data, character(0))
  expect_equal(cmp$requires_assumptions, character(0))
})

test_that("model_component() captures the arguments of the calling helper", {
  cmp <- make_test_component(x = 5, label = "b")
  expect_equal(cmp$args, list(x = 5, label = "b", slot = "noise"))
})

test_that("model_component() never captures a modeldata object", {
  cmp <- model_component(
    name = "test_helper", slot = "noise",
    .e = modeldata,
    args = list(x = 1, modeldata = list(a = 1))
  )
  expect_equal(names(cmp$args), "x")
})

test_that("model_component() stores data and assumption requirements", {
  cmp <- model_component(
    name = "test_helper", slot = "noise", .e = modeldata, args = list(),
    requires_data = c("measurements", "flows|cases"),
    requires_assumptions = "generation_dist"
  )
  expect_equal(cmp$requires_data, c("measurements", "flows|cases"))
  expect_equal(cmp$requires_assumptions, "generation_dist")
})

test_that("the component function applies the captured arguments to modeldata", {
  cmp <- make_test_component(x = 5)
  res <- cmp$component(modeldata = list())
  expect_equal(res$result, 5)
  # the captured arguments are fixed, so they cannot be supplied again
  expect_error(cmp$component(x = 7, modeldata = list()), "matched by multiple")
})

test_that("model_component() validates its input", {
  expect_error(
    model_component(name = 1, slot = "noise", .e = modeldata, args = list()),
    "single character string"
  )
  expect_error(
    model_component(name = c("a", "b"), slot = "noise", .e = modeldata, args = list()),
    "single character string"
  )
  expect_error(
    model_component(name = "a", slot = "not_a_slot", .e = modeldata, args = list()),
    "must be one of"
  )
  expect_error(
    model_component(name = "a", slot = c("noise", "LOD"), .e = modeldata, args = list()),
    "must be one of"
  )
  expect_error(
    model_component(name = "a", slot = "noise", .e = modeldata, args = "x"),
    "must be a list"
  )
})

# Printing ----

test_that("print.model_component() summarizes helper, slot, and arguments", {
  cmp <- make_test_component(x = 5, label = "b")
  out <- capture.output(res <- print(cmp))
  expect_identical(res, cmp)
  expect_match(out[1], "<EpiSewer model component>")
  expect_true(any(grepl("Helper: test_helper", out)))
  expect_true(any(grepl("Slot: noise", out)))
  expect_true(any(grepl("x = 5", out)))
  expect_true(any(grepl("label = b", out)))
})

test_that("print.model_component() omits the argument section without arguments", {
  cmp <- model_component(name = "test_helper", slot = "noise", .e = modeldata, args = list())
  out <- capture.output(print(cmp))
  expect_false(any(grepl("Arguments", out)))
})

test_that("format_arg_value() gives compact displays for different types", {
  expect_equal(format_arg_value(data.frame(a = 1:3, b = 4:6)), "<data.frame [3 x 2]>")
  expect_equal(format_arg_value(matrix(1:6, nrow = 2)), "<matrix [2 x 3]>")
  expect_equal(format_arg_value(function(x) x), "<function>")
  expect_equal(format_arg_value(NULL), "NULL")
  expect_equal(format_arg_value(c(1.23456789, 2)), "1.235, 2.000")
  expect_equal(format_arg_value("a"), "a")
  # long vectors and lists are only summarized by their class and length
  expect_equal(format_arg_value(1:20), "<integer [20]>")
  expect_equal(format_arg_value(list(1, 2)), "<list [2]>")
})

# Verification ----

test_that("verify_is_component() accepts a component for the right slot", {
  cmp <- make_test_component()
  expect_identical(verify_is_component(cmp, "noise"), cmp)
})

test_that("verify_is_component() rejects inputs that are not components", {
  expect_error(
    verify_is_component(list(), "noise"),
    "expects an EpiSewer model component"
  )
  expect_error(verify_is_component("noise_estimate", "noise"), "`noise_`")
})

test_that("verify_is_component() lists the available helpers with intact links", {
  withr::local_options(cli.hyperlink = FALSE, cli.hyperlink_help = FALSE)
  err <- tryCatch(verify_is_component(1, "noise"), error = identity)
  msg <- paste(conditionMessage(err), collapse = "\n")
  expect_match(msg, "Available functions")
  expect_match(msg, "noise_estimate\\(\\)")
  # helpers ending with an underscore are internal and not suggested
  expect_false(grepl("noise_estimate_\\(", msg))
  # the help links must name the bare help topic, so that cli renders it with
  # exactly one pair of parentheses
  expect_match(msg, "EpiSewer::noise_estimate\\(\\)`")
  expect_false(grepl("\\(\\)\\(", msg))
})

test_that("verify_is_component() rejects components for another slot", {
  cmp <- make_test_component()
  expect_error(
    verify_is_component(cmp, "sewage"),
    "received the component `test_helper\\(\\)`, which specifies the `noise` component"
  )
})

# Modules ----

test_that("new_module() bundles components and print() lists their slots", {
  cmp <- make_test_component()
  mod <- new_module("measurements", list(noise = cmp))
  expect_s3_class(mod, "EpiSewer_module")
  expect_equal(attr(mod, "module"), "measurements")
  expect_identical(mod$noise, cmp)

  out <- capture.output(res <- print(mod))
  expect_identical(res, mod)
  expect_equal(out[1], "measurements ")
  expect_equal(out[2], " |- noise = test_helper() ")
})

test_that("print.EpiSewer_module() lists all components of a real module", {
  mod <- model_measurements()
  out <- capture.output(print(mod))
  expect_equal(trimws(out[1]), "measurements")
  expect_equal(length(out), length(mod) + 1)
  expect_true(any(grepl("noise = ", out)))
})

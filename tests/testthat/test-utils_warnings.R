test_that("suppress_warnings() mutes only matching warnings", {
  expect_no_warning(
    suppress_warnings(warning("harmless noise"), "harmless")
  )
  expect_warning(
    suppress_warnings(warning("important"), "harmless"),
    "important"
  )
  # matchers can be functions, and multiple patterns are combined
  expect_no_warning(
    suppress_warnings(warning("abc"), list(function(m) m == "abc", "zzz"))
  )
  expect_no_warning(
    suppress_warnings(warning("foo"), c("bar", "foo"))
  )
})

test_that("suppress_warnings() returns the value of the expression", {
  res <- suppress_warnings({
    warning("muted")
    42
  }, "muted")
  expect_equal(res, 42)
})

test_that("suppress_messages() mutes only matching messages", {
  expect_no_message(suppress_messages(message("chatty"), "chatty"))
  expect_message(suppress_messages(message("other"), "chatty"), "other")
  expect_no_message(
    suppress_messages(message("abc"), list(~ .x == "abc\n"))
  )
  expect_equal(suppress_messages({
    message("chatty")
    "value"
  }, "chatty"), "value")
})

test_that("suppress_messages_warnings() mutes both kinds of conditions", {
  f <- function() {
    message("chatty")
    warning("noisy")
    "done"
  }
  expect_equal(suppress_messages_warnings(f(), c("chatty", "noisy")), "done")
  expect_no_message(
    suppress_messages_warnings(
      {
        message("chatty")
        warning("noisy")
      },
      c("chatty", "noisy")
    )
  )
  expect_warning(
    suppress_messages_warnings(warning("keep me"), "chatty"),
    "keep me"
  )
  expect_message(
    suppress_messages_warnings(message("keep me"), "noisy"),
    "keep me"
  )
})

test_that("abort_f() aborts with the given message when called", {
  handler <- abort_f("Something failed")
  expect_type(handler, "closure")
  expect_error(
    tryCatch(stop("inner"), error = abort_f("Something failed")),
    "Something failed"
  )
})

test_that("withWarnings() collects warnings and returns the value", {
  res <- withWarnings({
    warning("first")
    warning("second")
    10
  })
  expect_equal(res$value, 10)
  expect_length(res$warnings, 2)
  expect_equal(conditionMessage(res$warnings[[1]]), "first")
  expect_equal(conditionMessage(res$warnings[[2]]), "second")
})

test_that("withWarnings() returns NULL warnings if there are none", {
  res <- withWarnings(1 + 1)
  expect_equal(res$value, 2)
  expect_null(res$warnings)
})

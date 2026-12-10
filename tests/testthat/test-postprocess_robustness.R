test_that("assert_valid_summary rejects failed or missing summaries", {
  expect_error(assert_valid_summary(list()), "no valid summary")
  failed <- list(summary = structure("boom", class = "try-error"))
  expect_error(assert_valid_summary(failed), "boom")
  expect_true(assert_valid_summary(list(summary = list(R = 1))))
  expect_error(combine_summaries(list(failed), "R"), "no valid summary")
})

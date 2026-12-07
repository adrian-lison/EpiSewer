# Characterization tests for the construction of modeldata.
#
# Each configuration of the battery (helper-modeldata_configs.R) is rebuilt
# and compared against fixtures recorded on a known-good commit with
# data-raw/record_modeldata_fixtures.R. Since names are sorted before the
# comparison, the order of elements in job$data and job$init may change,
# whereas their values must stay the same. If no fixtures have been recorded,
# the comparison tests are skipped.

battery <- modeldata_config_battery()

for (config_name in names(battery)) {
  test_that(paste0("modeldata unchanged for config '", config_name, "'"), {
    fixture_file <- modeldata_fixture_path(config_name)
    skip_if_not(file.exists(fixture_file), "fixture not recorded")
    fixture <- readRDS(fixture_file)

    rebuilt <- suppressWarnings(suppressMessages(
      modeldata_fixture_job(battery[[config_name]]())
    ))

    expect_equal(names(rebuilt$data), names(fixture$data))
    expect_equal(rebuilt$data, fixture$data)
    expect_equal(names(rebuilt$init), names(fixture$init))
    expect_equal(rebuilt$init, fixture$init)
    expect_equal(rebuilt$metainfo, fixture$metainfo)
  })
}

# Snapshot tests of the user-facing messages for the configurations that
# produce the most messages. The order of messages may change when the
# resolution of derived variables is refactored. If only the order of
# messages changed, you can safely update the snapshot.

test_that("messages for config 'calibrate_cases_direct' are stable", {
  expect_snapshot({
    invisible(modeldata_fixture_job(battery$calibrate_cases_direct()))
  })
})

test_that("messages for config 'default_sars' are stable", {
  expect_snapshot({
    invisible(modeldata_fixture_job(battery$default_sars()))
  })
})

test_that("messages for config 'partitions_likelihood' are stable", {
  expect_snapshot({
    invisible(modeldata_fixture_job(battery$partitions_likelihood()))
  })
})

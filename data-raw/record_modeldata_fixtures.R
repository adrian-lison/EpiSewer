# Script to record the fixtures for the modeldata characterization tests.
#
# Run this script manually from the package root on a known-good commit:
#   Rscript data-raw/record_modeldata_fixtures.R
#
# For each configuration of the battery
# (tests/testthat/helper-modeldata_configs.R), the script builds the EpiSewer
# job without fitting and stores the Stan data, the inits, and the metainfo
# fields used by downstream code. The comparison tests in
# test-modeldata_characterization.R then rebuild the jobs and check that they
# are identical.
#
# The recorded fixtures are stored in tests/testthat/fixtures/modeldata/,
# which is gitignored. They therefore serve as a local safeguard during
# refactoring, and the comparison tests are skipped if no fixtures are present
# (e.g. on CI).

suppressMessages(devtools::load_all(quiet = TRUE))
source("tests/testthat/helper-modeldata_configs.R")

out_dir <- file.path("tests", "testthat", "fixtures", "modeldata")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

battery <- modeldata_config_battery()

for (name in names(battery)) {
  cat("Recording", name, "... ")
  fixture <- suppressWarnings(suppressMessages(
    modeldata_fixture_job(battery[[name]]())
  ))
  saveRDS(
    fixture,
    file.path(out_dir, paste0(name, ".rds")),
    version = 2, compress = "xz"
  )
  cat("ok (", length(fixture$data), "data vars )\n")
}

cat("Done. Recorded", length(battery), "fixtures in", out_dir, "\n")

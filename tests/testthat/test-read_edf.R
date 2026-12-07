# tests/testthat/test-read_edf.R
#
# read_edf(): the channel table and the duration, on a tiny synthetic EDF+ file.

.k <- "\x14"
.edf_file <- function() {
  .write_edfplus(tempfile(fileext = ".edf"),
                 list(paste0("+0", .k, .k, "~"), paste0("+30", .k, .k, "~")))
}

test_that("the channel table has the physical range, transducer and prefilter columns", {
  rec <- read_edf(.edf_file())
  expect_named(rec$channels, c("label", "sample_rate", "phys_min", "phys_max", "transducer", "prefilter"))
  expect_equal(rec$channels$label[1], "EEG C3")
  expect_equal(rec$channels$phys_min[1], -100)
  expect_equal(rec$channels$phys_max[1], 100)
  expect_equal(rec$channels$prefilter[1], "")
})

test_that("duration_s is the recorded time: records times record length", {
  rec <- read_edf(.edf_file())
  expect_equal(rec$duration_s, 60)
  expect_length(rec$duration_s, 1L)
  expect_message(print(rec), "0.02 hours")
})

test_that("asking for one channel keeps the table and the duration", {
  rec <- read_edf(.edf_file(), channels = "EEG C3")
  expect_equal(nrow(rec$channels), 1L)
  expect_equal(rec$channels$phys_max, 100)
  expect_equal(rec$duration_s, 60)
})

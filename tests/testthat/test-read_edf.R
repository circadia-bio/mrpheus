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

test_that("an empty file is refused with a clear message", {
  f <- tempfile(fileext = ".edf"); file.create(f)
  expect_error(read_edf(f), "is empty")
  expect_error(read_edf(f, only_header = TRUE), "is empty")
})

test_that("a file that is not EDF, or has a truncated header, is reported", {
  txt <- tempfile(fileext = ".edf"); writeLines("this is not an EDF file, only some text", txt)
  expect_error(read_edf(txt), "Could not read .* as an EDF file")
  cut <- tempfile(fileext = ".edf"); writeBin(c(charToRaw("0       "), as.raw(rep(32, 100))), cut)
  expect_error(read_edf(cut), "Could not read .* as an EDF file")
})

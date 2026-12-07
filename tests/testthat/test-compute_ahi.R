# tests/testthat/test-compute_ahi.R
#
# compute_ahi(): apneas and hypopneas per hour of sleep, and nothing else.

ev <- function(type) list(events = tibble::tibble(epoch = seq_along(type), type = type))

test_that("only apneas and hypopneas are counted", {
  e <- ev(c("apnea", "apnea", "apnea", "hypopnea", "hypopnea", "arousal", "arousal", "rera", "desaturation"))
  expect_equal(compute_ahi(e, tst_hours = 5), 1)               # 5 events in 5 hours
})

test_that("every row counts when the events table has no type column", {
  e <- list(events = tibble::tibble(epoch = 1:6))
  expect_equal(compute_ahi(e, tst_hours = 3), 2)
})

test_that("no events gives an AHI of 0", {
  expect_equal(compute_ahi(ev(character(0)), tst_hours = 7), 0)
  expect_equal(compute_ahi(ev("arousal"), tst_hours = 7), 0)
})

test_that("the stub's own output works with compute_ahi()", {
  psg <- structure(list(channel_map = tibble::tibble(label = "f", type = "AIRFLOW", sample_rate = 10, bad = FALSE),
                        epochs = list(), n_epochs = 0L, epoch_s = 30), class = "mrpheus_psg")
  r <- suppressMessages(detect_apneas(psg))
  expect_equal(compute_ahi(r, tst_hours = 6), 0)
})

test_that("compute_ahi() requires an events list", {
  expect_error(compute_ahi(tibble::tibble(epoch = 1), 5))
})

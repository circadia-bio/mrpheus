# tests/testthat/test-compute_odi.R
#
# compute_odi(): desaturations per hour of sleep from the SpO2 signal. 1 Hz SpO2 at
# 96% with square dips, 20 epochs (600 s).

.odi <- function(dips, ..., sr = 1, n = 20, tst = 1) {
  psg <- .psg_from(list(spo2 = .spo2(n, dips, sr = sr)), "SPO2", n)
  suppressMessages(compute_odi(psg, "spo2", tst_hours = tst, ...))
}
.ev <- function(x) attr(x, "events")

test_that("a 4-point dip of 20 s is one desaturation, with its timing, nadir and drop", {
  r <- .odi(list(c(200, 20, 4)))
  expect_equal(as.numeric(r), 1)
  e <- .ev(r)
  expect_named(e, c("start_s", "end_s", "duration_s", "nadir", "drop"))
  expect_equal(nrow(e), 1L)
  expect_equal(e$start_s, 200); expect_equal(e$end_s, 220); expect_equal(e$duration_s, 20)
  expect_equal(e$nadir, 92)
  expect_equal(e$drop, 4)
})

test_that("the nadir and the drop are the lowest value and the largest drop inside the event", {
  # a V: 96 falling to 90 and back over 20 s
  x <- as.numeric(.spo2(20)); i <- 200:219
  x[i] <- 96 - 6 * (1 - abs(seq(-1, 1, length.out = 20)))
  psg <- .psg_from(list(spo2 = .sr(x, 1)), "SPO2", 20)
  e <- .ev(suppressMessages(compute_odi(psg, "spo2", 1)))
  expect_equal(nrow(e), 1L)
  expect_lt(abs(e$nadir - 90), 0.4)
  expect_lt(abs(e$drop - 6), 0.4)
  expect_gt(e$nadir, 89.9)
})

test_that("no dips give an ODI of 0 and an empty events table with the columns", {
  r <- .odi(list())
  expect_equal(as.numeric(r), 0)
  expect_equal(nrow(.ev(r)), 0L)
  expect_named(.ev(r), c("start_s", "end_s", "duration_s", "nadir", "drop"))
})

test_that("the ODI is the count over tst_hours", {
  dips <- list(c(100, 20, 4), c(300, 20, 4), c(450, 20, 4))
  expect_equal(as.numeric(.odi(dips, tst = 1)), 3)
  expect_equal(as.numeric(.odi(dips, tst = 0.5)), 6)
})

test_that("the threshold is in percentage points and is inclusive", {
  expect_equal(as.numeric(.odi(list(c(200, 20, 3)))), 1)                 # exactly 3 points
  expect_equal(as.numeric(.odi(list(c(200, 20, 2.9)))), 0)
  expect_equal(as.numeric(.odi(list(c(200, 20, 4)), threshold = 5)), 0)
  expect_equal(as.numeric(.odi(list(c(200, 20, 4)), threshold = 4)), 1)
})

test_that("a desaturation shorter than 10 s, or longer than 180 s, is not counted", {
  expect_equal(as.numeric(.odi(list(c(200, 8, 5)))), 0)
  expect_equal(as.numeric(.odi(list(c(200, 8, 5)), min_duration_s = 5)), 1)
  long <- list(c(200, 100, 5))
  expect_equal(as.numeric(.odi(long)), 1)
  expect_equal(as.numeric(.odi(long, max_duration_s = 60)), 0)
})

test_that("dips closer than merge_gap_s are one desaturation", {
  expect_equal(as.numeric(.odi(list(c(200, 15, 5), c(217, 15, 5)))), 1)                  # 2 s apart
  expect_equal(.ev(.odi(list(c(200, 15, 5), c(217, 15, 5))))$duration_s > 25, TRUE)
  expect_equal(as.numeric(.odi(list(c(200, 15, 5), c(220, 15, 5)))), 2)                  # 5 s apart
  expect_equal(as.numeric(.odi(list(c(200, 15, 5), c(220, 15, 5)), merge_gap_s = 10)), 1)
})

test_that("readings outside range, and missing readings, are dropouts and not desaturations", {
  x <- as.numeric(.spo2(20)); x[200:214] <- 0                            # 15 s of zeros
  psg <- .psg_from(list(spo2 = .sr(x, 1)), "SPO2", 20)
  expect_equal(as.numeric(suppressMessages(compute_odi(psg, "spo2", 1))), 0)
  expect_equal(as.numeric(suppressMessages(compute_odi(psg, "spo2", 1, range = c(0, 100)))), 1)
  y <- as.numeric(.spo2(20)); y[200:214] <- NA
  psg2 <- .psg_from(list(spo2 = .sr(y, 1)), "SPO2", 20)
  expect_equal(as.numeric(suppressMessages(compute_odi(psg2, "spo2", 1))), 0)
})

test_that("a slow drift is a change of baseline, not a desaturation", {
  x <- 96 - (seq_len(600) - 1) / 100                                      # 6 points over 10 minutes
  psg <- .psg_from(list(spo2 = .sr(x, 1)), "SPO2", 20)
  expect_equal(as.numeric(suppressMessages(compute_odi(psg, "spo2", 1))), 0)
})

test_that("the result does not depend on the sampling rate", {
  expect_equal(as.numeric(.odi(list(c(200, 20, 4)), sr = 10)), 1)
  expect_lt(abs(.ev(.odi(list(c(200, 20, 4)), sr = 10))$start_s - 200), 1.5)
})

test_that("with staging, desaturations that start in wake are not counted", {
  psg <- .psg_from(list(spo2 = .spo2(20, list(c(200, 20, 4), c(400, 20, 4)))), "SPO2", 20)
  asleep <- .stage_tbl("N2", 20)
  wake7  <- .stage_tbl("N2", 20); wake7$stage[7] <- "W"                    # epoch 7 is 180 to 210 s
  f <- function(st) as.numeric(suppressMessages(compute_odi(psg, "spo2", 1, staging = st)))
  expect_equal(f(asleep), 2)
  expect_equal(f(wake7), 1)
  expect_equal(as.numeric(suppressMessages(compute_odi(psg, "spo2", 1))), 2)
  expect_error(suppressMessages(compute_odi(psg, "spo2", 1, staging = .stage_tbl("N2", 5))), "20 epoch")
})

test_that("baseline_s sets how long the SpO2 baseline is remembered", {
  # a 90 s drop that stays low is an event with a 120 s memory, and absorbed into the baseline with 30 s
  psg <- .psg_from(list(spo2 = .spo2(20, list(c(200, 90, 5)))), "SPO2", 20)
  f <- function(b) as.numeric(suppressMessages(compute_odi(psg, "spo2", 1, baseline_s = b)))
  expect_equal(f(120), 1)
  # the baseline is a high percentile of the last 2 minutes, so a 90 s drop stays a drop for all 90 s
  e120 <- .ev(suppressMessages(compute_odi(psg, "spo2", 1)))
  expect_gt(e120$duration_s, 85); expect_lt(e120$duration_s, 95)
  expect_equal(.ev(suppressMessages(compute_odi(psg, "spo2", 1, baseline_s = 30)))$duration_s < 60, TRUE)
})

test_that("a channel that is not in the channel map, or an object that is not a psg, is refused", {
  psg <- .psg_from(list(spo2 = .spo2(20)), "SPO2", 20)
  expect_error(compute_odi(psg, "nope", 1), "not in the channel map")
  expect_error(compute_odi(list(), "spo2", 1))
})

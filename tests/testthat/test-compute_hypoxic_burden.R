# tests/testthat/test-compute_hypoxic_burden.R
#
# compute_hypoxic_burden() on SpO2 at 96% with square dips of 5 points for 20 s that start at the
# end of each respiratory event: the area of a dip is 5 * 20 / 60 = 1.667 %.min.

.hb_ends <- seq(100, 760, by = 60)                                         # 12 events
.ev <- function(ends = .hb_ends, type = "apnea") tibble::tibble(type = type, start_s = ends - 12, end_s = ends)
.hb_psg <- function(ends = .hb_ends, depth = 5, dur = 20, n = 30, sr = 1, edit = NULL) {
  x <- as.numeric(.spo2(n, lapply(ends, function(e) c(e, dur, depth)), sr = sr))
  if (!is.null(edit)) x <- edit(x)
  .psg_from(list(spo2 = .sr(x, sr)), "SPO2", n)
}
.hb <- function(psg, ev = .ev(), tst = 0.25, ...) suppressMessages(compute_hypoxic_burden(psg, ev, tst, ...))
area <- 5 * 20 / 60

test_that("the area of a dip, summed over the events and divided by sleep time", {
  r <- .hb(.hb_psg(), search_window = c(-10, 40))
  expect_equal(r$events$area_pct_min, rep(area, 12))
  expect_equal(r$hypoxic_burden, 12 * area / 0.25)
  expect_named(r$events, c("start_s", "end_s", "baseline", "nadir", "valid_share", "area_pct_min"))
  expect_equal(unique(r$events$baseline), 96); expect_equal(unique(r$events$nadir), 91); expect_equal(unique(r$events$valid_share), 1)
  expect_equal(r$events$end_s, .hb_ends)
})

test_that("the search window comes from the ensemble average: the two maxima around its minimum", {
  r <- .hb(.hb_psg())
  expect_equal(r$search_window_s, c(-20, 20))
  expect_equal(r$hypoxic_burden, 12 * area / 0.25)
  expect_equal(nrow(r$ensemble), 121L)
  expect_equal(r$ensemble$t_s[c(1, 121)], c(-20, 100))
  expect_equal(r$ensemble$spo2[r$ensemble$t_s %in% c(-5, 5, 30)], c(96, 91, 96))
  # a window given outright is used as it is, and no ensemble is built
  g <- .hb(.hb_psg(), search_window = c(-5, 25))
  expect_equal(g$search_window_s, c(-5, 25)); expect_equal(nrow(g$ensemble), 0L)
})

test_that("a longer dip gives a later right-hand maximum", {
  ends <- seq(100, 820, by = 60)                                              # 13 events, each with a dip of 40 s
  r <- .hb(.hb_psg(dur = 40, ends = ends), .ev(ends))
  expect_equal(r$search_window_s, c(-20, 40))
})

test_that("with fewer than min_events usable events the default window is used, with a note", {
  ev3 <- .ev(.hb_ends[1:3])
  expect_message(r <- compute_hypoxic_burden(.hb_psg(), ev3, 0.25), "default search window")
  expect_equal(r$search_window_s, c(-10, 60))
  r2 <- .hb(.hb_psg(), ev3, default_window_s = c(-5, 30))
  expect_equal(r2$search_window_s, c(-5, 30))
  expect_equal(.hb(.hb_psg(), ev3, min_events = 3L)$search_window_s, c(-20, 20))
})

test_that("the baseline is the highest valid SpO2 in the baseline_s before the end of the event", {
  blip <- function(x) { x[51] <- 98; x }                                      # 98 at 50 s: 50 s before the first event ends
  psg <- .hb_psg(edit = blip)
  r <- .hb(psg, search_window = c(-10, 40))
  expect_equal(r$events$baseline[1], 98); expect_equal(unique(r$events$baseline[-1]), 96)
  expect_equal(r$events$area_pct_min[1], (20 * 7 + 31 * 2) / 60)               # 7 under the dip, 2 on the other 31 s of the 51 s window
  expect_equal(.hb(psg, search_window = c(-10, 40), baseline_s = 30)$events$baseline[1], 96)    # forgotten after 30 s
  far <- .hb_psg(edit = function(x) { x[191] <- 98; x })                      # 98 at 190 s: 150 s before the fifth event (340), 90 s before the fourth (280)
  fb <- .hb(far, search_window = c(-10, 40))$events$baseline
  expect_equal(fb[4], 98); expect_equal(fb[5], 96)                             # within 100 s counts, older is ignored
})

test_that("only the part of the curve below the baseline counts: a rebound above it does not subtract", {
  rebound <- function(x) { x[(760 + 21):(760 + 30)] <- 98; x }                    # above the 96 baseline for 10 s after the last dip
  r <- .hb(.hb_psg(edit = rebound), search_window = c(-10, 40))
  expect_equal(r$events$area_pct_min[12], area)                                   # not reduced by the 10 s above baseline
})

test_that("readings outside range are dropouts, so a spike above 100 does not set the baseline", {
  spike <- .hb_psg(edit = function(x) { x[51] <- 120; x })
  expect_equal(.hb(spike, search_window = c(-10, 40))$events$baseline[1], 96)
  expect_equal(.hb(spike, search_window = c(-10, 40), range = c(50, 130))$events$baseline[1], 120)
})

test_that("an event with too little valid SpO2 in its window is left out", {
  gap <- .hb_psg(edit = function(x) { x[(100 - 10 + 1):(100 + 30)] <- 0; x })     # zeros (dropouts) over 40 of the 50 s of the first event
  r <- .hb(gap, search_window = c(-10, 40))
  expect_true(is.na(r$events$area_pct_min[1]))
  expect_lt(r$events$valid_share[1], 0.5)
  expect_equal(r$hypoxic_burden, 11 * area / 0.25)
  expect_false(is.na(.hb(gap, search_window = c(-10, 40), min_valid = 0.1)$events$area_pct_min[1]))
})

test_that("sleep time divides, and the sampling rate does not matter", {
  expect_equal(.hb(.hb_psg(), search_window = c(-10, 40), tst = 0.5)$hypoxic_burden, 12 * area / 0.5)
  r10 <- .hb(.hb_psg(sr = 10), search_window = c(-10, 40))
  expect_equal(r10$hypoxic_burden, 12 * area / 0.25)
})

test_that("only apneas and hypopneas count; the list or the table is accepted", {
  ev <- rbind(.ev(), tibble::tibble(type = "arousal", start_s = 300, end_s = 303))
  expect_equal(nrow(.hb(.hb_psg(), ev, search_window = c(-10, 40))$events), 12L)
  expect_equal(.hb(.hb_psg(), list(events = .ev()), search_window = c(-10, 40))$hypoxic_burden, 12 * area / 0.25)
  hyp <- .ev(type = "hypopnea")
  expect_equal(.hb(.hb_psg(), hyp, search_window = c(-10, 40))$hypoxic_burden, 12 * area / 0.25)
  expect_error(.hb(.hb_psg(), 5), "detect_apneas")
  expect_error(.hb(.hb_psg(), tibble::tibble(type = "apnea", start_s = 1)), "detect_apneas")
})

test_that("no events gives a burden of 0", {
  r <- .hb(.hb_psg(), .ev(numeric(0)), search_window = c(-10, 40))
  expect_equal(r$hypoxic_burden, 0)
  expect_equal(nrow(r$events), 0L)
})

test_that("spo2_channel picks the channel, and the input is checked", {
  psg <- .psg_from(list(a = .spo2(30), b = .spo2(30, lapply(.hb_ends, function(e) c(e, 20, 5)))), c("SPO2", "SPO2"), 30)
  expect_equal(.hb(psg, search_window = c(-10, 40))$hypoxic_burden, 0)                                   # the first, flat
  expect_equal(.hb(psg, search_window = c(-10, 40), spo2_channel = "b")$hypoxic_burden, 12 * area / 0.25)
  none <- psg; none$channel_map$type <- c("OTHER", "OTHER")
  expect_error(.hb(none), "No SPO2 channel")
  expect_error(compute_hypoxic_burden(list(), .ev(), 0.25))
})

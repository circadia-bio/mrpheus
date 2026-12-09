# tests/testthat/test-compute_so_spindle_coupling.R
#
# compute_so_spindle_coupling() on a pure 0.8 Hz slow oscillation, cos(2 pi f t): positive
# peaks at k / 0.8 = 1.25 k seconds, negative peaks half a cycle later, and the analytic
# phase equal to 2 pi f t. Spindles and slow oscillations are hand-made tables.

f_so <- 0.8; cyc <- 1 / f_so                                             # 1.25 s per cycle
.so_psg <- function(n = 10, sr = 100, amp = 50, seed = 4, sign = 1) {
  set.seed(seed)
  t <- (seq_len(n * 30 * sr) - 1) / sr
  .psg_from(list(`EEG C3` = .sr(sign * amp * cos(2 * pi * f_so * t) + stats::rnorm(length(t), sd = 1), sr)), "EEG", n)
}
.sp_at <- function(times) tibble::tibble(peak_s = times, channel = "EEG C3")
.pos <- function(k) k * cyc                                              # positive peaks
.neg <- function(k) (k + 0.5) * cyc                                      # negative peaks
.so_tbl <- function(starts, ends) {                                       # absolute seconds -> compute_slow_oscillations() layout
  ep <- floor(((starts + ends) / 2) / 30) + 1
  tibble::tibble(epoch = as.integer(ep), start_s = starts - (ep - 1) * 30, end_s = ends - (ep - 1) * 30, channel = "EEG C3")
}
.cp <- function(psg, sp, so = .so_tbl(40, 41.25), ...) suppressMessages(compute_so_spindle_coupling(psg, sp, so, ...))
.in_all <- function(sp) .so_tbl(sp$peak_s - 0.5, sp$peak_s + 0.5)         # an SO around every spindle

test_that("spindles on the positive peak of the slow oscillation are at phase 0", {
  sp <- .sp_at(.pos(20:60))
  r <- .cp(.so_psg(), sp, .in_all(sp))
  expect_lt(abs(r$summary$mean_phase_deg), 10)
  expect_gt(r$summary$mvl, 0.95)
  expect_true(all(abs(r$spindles$phase_deg) < 15))
  expect_named(r$spindles, c("peak_s", "epoch", "stage", "phase_deg", "in_so"))
})

test_that("spindles on the negative peak are at 180 degrees", {
  sp <- .sp_at(.neg(20:60))
  r <- .cp(.so_psg(), sp, .in_all(sp))
  expect_gt(abs(r$summary$mean_phase_deg), 170)
  expect_gt(r$summary$mvl, 0.95)
})

test_that("freq_so is the band the phase is read in: outside the slow oscillation there is no phase to read", {
  sp <- .sp_at(.pos(20:60))
  expect_gt(.cp(.so_psg(), sp, .in_all(sp))$summary$mvl, 0.95)
  expect_lt(.cp(.so_psg(), sp, .in_all(sp), freq_so = c(2, 3))$summary$mvl, 0.5)
})

test_that("a quarter cycle after the positive peak is +90 and before it is -90", {
  later <- .sp_at(.pos(20:60) + 0.25 * cyc); earlier <- .sp_at(.pos(20:60) - 0.25 * cyc)
  expect_lt(abs(.cp(.so_psg(), later, .in_all(later))$summary$mean_phase_deg - 90), 12)
  expect_lt(abs(.cp(.so_psg(), earlier, .in_all(earlier))$summary$mean_phase_deg + 90), 12)
  expect_gt(.cp(.so_psg(), later, .in_all(later))$summary$mvl, 0.9)               # a phase of 90 is a tight one, not an absent one
})

test_that("the preferred phase is a circular mean, so phases either side of 180 do not average to 0", {
  sp <- .sp_at(c(.neg(20:40) - 0.05, .neg(20:40) + 0.05))                  # about 166 and -166 degrees
  r <- .cp(.so_psg(), sp, .in_all(sp))
  expect_gt(abs(r$summary$mean_phase_deg), 170)
  expect_gt(r$summary$mvl, 0.95)
})

test_that("phases spread evenly round the cycle have no preferred phase", {
  spread <- as.vector(outer(20:24, (0:7) / 8 * cyc, `+`) * 1) 
  sp <- .sp_at(spread * 1)
  r <- .cp(.so_psg(), sp, .in_all(sp))
  expect_lt(r$summary$mvl, 0.1)
  expect_gt(r$summary$rayleigh_p, 0.5)
})

test_that("the Rayleigh test: tiny p for clustered phases, NA below two spindles", {
  sp <- .sp_at(.pos(20:39))
  r <- .cp(.so_psg(), sp, .in_all(sp))
  expect_lt(r$summary$rayleigh_p, 1e-6)
  one <- .sp_at(.pos(30))
  r1 <- .cp(.so_psg(), one, .in_all(one))
  expect_true(is.na(r1$summary$rayleigh_p))
  expect_equal(r1$summary$n_phase, 1L)
  expect_gt(r1$summary$mvl, 0.99)
})

test_that("a spindle is in a slow oscillation when its peak is between its start and end, inclusive", {
  so <- .so_tbl(40, 41.25)
  sp <- .sp_at(c(40.5, 41.25, 40, 50, 39.9))
  r <- .cp(.so_psg(), sp, so)
  expect_equal(r$spindles$in_so, c(TRUE, TRUE, TRUE, FALSE, FALSE))
  expect_equal(r$summary$n_in_so, 3L)
  expect_equal(r$summary$pct_in_so, 100 * 3 / 5)
})

test_that("phase statistics use the spindles inside a slow oscillation unless in_so_only is FALSE", {
  inside <- .pos(30:34); outside <- .neg(50:54)                           # outside any SO window
  sp <- .sp_at(c(inside, outside))
  so <- .so_tbl(inside - 0.5, inside + 0.5)
  r <- .cp(.so_psg(), sp, so)
  expect_equal(r$summary$n_phase, 5L)
  expect_lt(abs(r$summary$mean_phase_deg), 10)
  rall <- .cp(.so_psg(), sp, so, in_so_only = FALSE)
  expect_equal(rall$summary$n_phase, 10L)
  expect_lt(rall$summary$mvl, 0.2)                                         # half at 0, half at 180
})

test_that("pct_so_with_spindle is the share of slow oscillations that hold a spindle peak", {
  so <- .so_tbl(c(40, 50, 60, 70), c(41.25, 51.25, 61.25, 71.25))
  r <- .cp(.so_psg(), .sp_at(40.6), so)
  expect_equal(r$summary$n_so, 4L)
  expect_equal(r$summary$pct_so_with_spindle, 25)
  expect_equal(.cp(.so_psg(), .sp_at(c(40.6, 50.5, 60.5, 70.5)), so)$summary$pct_so_with_spindle, 100)
  expect_equal(.cp(.so_psg(), .sp_at(c(40.6, 50)), so)$summary$pct_so_with_spindle, 50)      # a peak exactly at the start counts
})

test_that("with staging the rows are per stage; without it there is one row, ALL", {
  st <- .stage_tbl(c(rep("N2", 5), rep("N3", 5)), 10)
  sp <- .sp_at(c(.pos(20), .pos(21), .pos(180)))                           # 25 s, 26.25 s, 225 s: epochs 1, 1 and 8
  r <- .cp(.so_psg(), sp, .in_all(sp), staging = st)
  expect_equal(r$summary$stage, c("N2", "N3"))
  expect_equal(r$summary$n_spindles, c(2L, 1L))
  expect_equal(r$spindles$stage, c("N2", "N2", "N3"))
  expect_equal(r$spindles$epoch, c(1L, 1L, 8L))
  r0 <- .cp(.so_psg(), sp, .in_all(sp))
  expect_equal(r0$summary$stage, "ALL")
  expect_equal(r0$summary$n_spindles, 3L)
})

test_that("the share of spindles in a slow oscillation is per stage", {
  st <- .stage_tbl(c(rep("N2", 5), rep("N3", 5)), 10)
  sp <- .sp_at(c(.pos(20), .pos(160)))                                     # 25 s (N2) and 200 s (N3)
  r <- .cp(.so_psg(), sp, .so_tbl(24.5, 25.5), staging = st)               # a slow oscillation only around the first
  expect_equal(r$summary$pct_in_so, c(100, 0))
})

test_that("a stage that has slow oscillations but no spindles still gets a row", {
  st <- .stage_tbl(c(rep("N2", 5), rep("N3", 5)), 10)
  r <- .cp(.so_psg(), .sp_at(.pos(20)), .so_tbl(c(40, 200), c(41.25, 201.25)), staging = st)
  expect_equal(r$summary$stage, c("N2", "N3"))
  expect_equal(r$summary$n_spindles, c(1L, 0L))
  expect_equal(r$summary$n_so, c(1L, 1L))
  expect_true(is.na(r$summary$mean_phase_deg[2])); expect_true(is.na(r$summary$mvl[2]))
})

test_that("no spindles at all gives an empty table and an NA summary", {
  r <- .cp(.so_psg(), tibble::tibble(peak_s = numeric(), channel = character()), .so_tbl(40, 41.25))
  expect_equal(nrow(r$spindles), 0L)
  expect_equal(r$summary$n_spindles, 0L)
  expect_true(is.na(r$summary$pct_in_so))
})

test_that("the channel comes from the spindles table, and can be given", {
  set.seed(4); n <- 10; sr <- 100; t <- (seq_len(n * 30 * sr) - 1) / sr
  a <- 50 * cos(2 * pi * f_so * t) + stats::rnorm(length(t), sd = 1)
  psg <- .psg_from(list(A = .sr(a, sr), B = .sr(-a, sr)), c("EEG", "EEG"), n)       # B is A upside down
  sp <- tibble::tibble(peak_s = .pos(20:40), channel = "A")
  so <- .in_all(sp)
  expect_lt(abs(.cp(psg, sp, so)$summary$mean_phase_deg), 10)                       # A, from the table
  expect_gt(abs(.cp(psg, sp, so, channel = "B")$summary$mean_phase_deg), 170)         # B, given
  spB <- tibble::tibble(peak_s = .pos(20:40), channel = "B")
  expect_gt(abs(.cp(psg, spB, .in_all(spB))$summary$mean_phase_deg), 170)                  # B, from the table
  nochan <- sp[, "peak_s"]
  expect_lt(abs(.cp(psg, nochan, so)$summary$mean_phase_deg), 10)                   # first EEG channel
})

test_that("the input is checked", {
  psg <- .so_psg()
  expect_error(.cp(psg, tibble::tibble(x = 1)), "compute_spindles")
  expect_error(.cp(psg, .sp_at(30), tibble::tibble(epoch = 1)), "compute_slow_oscillations")
  expect_error(.cp(psg, .sp_at(30), staging = .stage_tbl("N2", 4)), "10 epoch")
  none <- psg; none$channel_map$type <- "OTHER"
  expect_error(.cp(none, .sp_at(30)[, "peak_s"]), "No EEG channel")
  expect_error(compute_so_spindle_coupling(list(), .sp_at(30), .so_tbl(40, 41.25)))
})

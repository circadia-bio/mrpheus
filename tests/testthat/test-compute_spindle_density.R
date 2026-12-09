# tests/testthat/test-compute_spindle_density.R
#
# compute_spindle_density() on a hand-made table of spindles.

.st10 <- tibble::tibble(epoch = 1:10, stage = c("W", "N1", "N2", "N2", "N3", "REM", "REM", "N2", "W", "N3"))
# peaks in epochs 1 (W), 2 (N1), 3, 4, 4 (N2), 5 (N3), 7 (REM), 10 (N3)
.sp <- tibble::tibble(
  epoch        = c(1, 2, 3, 4, 4, 5, 7, 10),
  peak_s       = c(10, 40, 75, 100, 110, 130, 200, 280),
  peak_freq_hz = c(13.6, 13.5, 12.5, 14.0, 13.0, 14.2, 12.2, 13.4),
  duration_s   = c(1, 1, 0.8, 1, 1.2, 1, 0.9, 1),
  amplitude_uv = c(40, 40, 30, 50, 40, 60, 20, 30)
)
.sd <- function(...) suppressMessages(compute_spindle_density(...))
.row <- function(r, s) r[r$stage == s, ]

test_that("minutes and counts per stage come from the staging and the spindle peaks", {
  r <- .sd(.sp, .st10)
  expect_equal(r$stage, c("W", "N1", "N2", "N3", "REM", "NREM"))
  expect_equal(r$minutes, c(1, 0.5, 1.5, 1, 1, 3))
  expect_equal(r$n_spindles, c(1L, 1L, 3L, 2L, 1L, 6L))
  expect_equal(.row(r, "N2")$density_per_min, 3 / 1.5)
})

test_that("a spindle is slow below split_hz and fast at or above it", {
  r <- .sd(.sp, .st10)                                       # default 13.5: 13.5 itself is fast
  n2 <- .row(r, "N2")
  expect_equal(c(n2$n_slow, n2$n_fast), c(2L, 1L))
  expect_equal(c(n2$density_slow, n2$density_fast), c(2, 1) / 1.5)
  expect_equal(c(.row(r, "N1")$n_slow, .row(r, "N1")$n_fast), c(0L, 1L))            # 13.5 Hz
  expect_equal(c(.row(r, "N3")$n_slow, .row(r, "N3")$n_fast), c(1L, 1L))            # 13.4 and 14.2
  r12 <- .sd(.sp, .st10, split_hz = 12.6)
  expect_equal(c(.row(r12, "N2")$n_slow, .row(r12, "N2")$n_fast), c(1L, 2L))        # only 12.5 is slow
})

test_that("NREM is N1, N2 and N3 together", {
  nrem <- .row(.sd(.sp, .st10), "NREM")
  expect_equal(nrem$n_spindles, 6L)
  expect_equal(c(nrem$n_slow, nrem$n_fast), c(3L, 3L))
  expect_equal(nrem$density_per_min, 6 / 3)
  expect_equal(nrem$mean_freq_hz, mean(.sp$peak_freq_hz[.sp$epoch %in% c(2, 3, 4, 5, 10)]))
})

test_that("a group with no minutes has no density", {
  st <- tibble::tibble(epoch = 1:3, stage = c("W", "REM", "W"))
  nrem <- .row(.sd(tibble::tibble(epoch = 1, peak_s = 10, peak_freq_hz = 13, duration_s = 1), st), "NREM")
  expect_equal(nrem$minutes, 0); expect_equal(nrem$n_spindles, 0L)
  expect_true(is.na(nrem$density_per_min)); expect_true(is.na(nrem$density_slow)); expect_true(is.na(nrem$density_fast))
})

test_that("means over a stage's spindles, and NA for a stage with none", {
  r <- .sd(.sp, .st10)
  n2 <- .row(r, "N2")
  expect_equal(n2$mean_freq_hz, mean(c(12.5, 14.0, 13.0)))
  expect_equal(n2$mean_duration_s, mean(c(0.8, 1, 1.2)))
  expect_equal(n2$mean_amplitude_uv, mean(c(30, 50, 40)))
  none <- .sd(.sp[.sp$epoch != 7, ], .st10)
  rem <- .row(none, "REM")
  expect_equal(rem$n_spindles, 0L); expect_equal(rem$density_per_min, 0)
  expect_true(is.na(rem$mean_freq_hz)); expect_true(is.na(rem$mean_amplitude_uv))
})

test_that("the stage is that of the epoch of the peak, or of `epoch` when there is no peak time", {
  moved <- .sp; moved$peak_s[3] <- 100; moved$epoch[3] <- 3        # peak_s says epoch 4 (N2), epoch says 3 (N2): same
  moved$peak_s[1] <- 280                                            # peak_s says epoch 10 (N3), epoch says 1 (W)
  expect_equal(.row(.sd(moved, .st10), "N3")$n_spindles, 3L)
  no_peak <- .sp[, setdiff(names(.sp), "peak_s")]
  expect_equal(.row(.sd(no_peak, .st10), "W")$n_spindles, 1L)       # epoch 1 is wake
})

test_that("spindles outside the recording are ignored, and epoch_s sets the minutes", {
  out <- rbind(tibble::tibble(epoch = 0, peak_s = -5, peak_freq_hz = 13, duration_s = 1, amplitude_uv = 30),   # first, so a stray one would shift the rest
               .sp,
               tibble::tibble(epoch = 99, peak_s = 5000, peak_freq_hz = 13, duration_s = 1, amplitude_uv = 30))
  expect_equal(.sd(out, .st10), .sd(.sp, .st10))
  expect_equal(.row(.sd(.sp, .st10, epoch_s = 60), "N2")$minutes, 3)
})

test_that("a table without amplitudes still works, and staging may be in any order", {
  expect_true(is.na(.row(.sd(.sp[, setdiff(names(.sp), "amplitude_uv")], .st10), "N2")$mean_amplitude_uv))
  shuffled <- .st10[c(3, 1, 2, 10, 4, 5, 6, 9, 7, 8), ]
  expect_equal(.sd(.sp, shuffled), .sd(.sp, .st10))
})

test_that("the inputs are checked", {
  expect_error(.sd(tibble::tibble(x = 1), .st10), "compute_spindles")
  expect_error(.sd(5, .st10), "compute_spindles")
  expect_error(.sd(.sp, tibble::tibble(epoch = 1:10)), "stage_epochs")
})

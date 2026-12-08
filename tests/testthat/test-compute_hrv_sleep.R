# tests/testthat/test-compute_hrv_sleep.R
#
# compute_hrv_sleep() on a synthetic ECG: 250 Hz noise (sd 0.02) with a Gaussian QRS
# (sd 10 ms) at beat times whose RR follows a known pattern.

# n_epochs of ECG; `rr` gives the RR interval (s) at time t; `shift` moves beat number
# `shift[1]` by `shift[2]` seconds (an ectopic beat).
.ecg <- function(n_epochs, rr = function(t) 1, fs = 250, seed = 3, shift = NULL) {
  set.seed(seed)
  dur <- n_epochs * 30
  beats <- numeric(0); t <- 0.5
  while (t < dur - 0.3) { beats <- c(beats, t); t <- t + rr(t) }
  if (!is.null(shift)) beats[shift[1]] <- beats[shift[1]] + shift[2]
  n <- dur * fs
  x <- stats::rnorm(n, sd = 0.02)
  k <- -12:12
  qrs <- exp(-(k / fs)^2 / (2 * 0.01^2))
  for (b in beats) {
    i <- round(b * fs) + k
    ok <- i >= 1 & i <= n
    x[i[ok]] <- x[i[ok]] + qrs[ok]
  }
  .sr(x, fs)
}
.ecg_psg <- function(n, ...) .psg_from(list(ECG = .ecg(n, ...)), "ECG", n)
.hd <- function(...) suppressMessages(compute_hrv_sleep(...))
hf_rr <- function(t) 1 + 0.05 * sin(2 * pi * 0.25 * t)      # 50 ms at 0.25 Hz (HF)
lf_rr <- function(t) 1 + 0.05 * sin(2 * pi * 0.10 * t)      # 50 ms at 0.10 Hz (LF)

# ── time domain ───────────────────────────────────────────────────────────

test_that("a steady 60 bpm rhythm has mean RR 1000 ms and almost no variability", {
  r <- .hd(.ecg_psg(10))
  expect_equal(nrow(r), 1L)
  expect_named(r, c("stage", "n_epochs", "n_beats", "mean_rr_ms", "mean_hr_bpm", "sdnn_ms",
                    "rmssd_ms", "pnn50_pct", "lf_power", "hf_power", "lf_hf_ratio"))
  expect_equal(r$stage, "ALL")
  expect_equal(r$n_epochs, 10L)
  expect_gt(r$n_beats, 290)
  expect_lt(abs(r$mean_rr_ms - 1000), 1)
  expect_lt(abs(r$mean_hr_bpm - 60), 0.1)
  expect_lt(r$sdnn_ms, 6)
  expect_lt(r$rmssd_ms, 10)
  expect_lt(r$pnn50_pct, 5)
})

test_that("SDNN, RMSSD and pNN50 follow a known RR modulation", {
  r <- .hd(.ecg_psg(20, rr = hf_rr))
  expect_lt(abs(r$sdnn_ms - 35.4), 3)          # amplitude 50 ms: SD 50 / sqrt(2)
  expect_lt(abs(r$rmssd_ms - 50), 4)           # successive differences of a 0.25 Hz sine
  expect_lt(abs(r$pnn50_pct - 50), 8)          # half of the successive differences exceed 50 ms
  expect_lt(abs(r$mean_rr_ms - 1000), 3)
})

# ── frequency domain ──────────────────────────────────────────────────────

test_that("a 0.25 Hz modulation is HF power, not LF", {
  r <- .hd(.ecg_psg(20, rr = hf_rr))
  expect_lt(abs(r$hf_power - 1250), 250)       # variance of a 50 ms sine, in ms^2
  expect_lt(r$lf_power, 100)
  expect_lt(r$lf_hf_ratio, 0.1)
})

test_that("a 0.10 Hz modulation is LF power, not HF", {
  r <- .hd(.ecg_psg(20, rr = lf_rr))
  expect_lt(abs(r$lf_power - 1250), 300)
  expect_lt(r$hf_power, 100)
  expect_gt(r$lf_hf_ratio, 10)
})

# ── stages ────────────────────────────────────────────────────────────────

test_that("beats are assigned to the stage of their epoch, in the order W, N1, N2, N3, REM", {
  rr <- function(t) if (t < 150) 1 else 0.8                 # 60 bpm for 150 s, then 75 bpm
  st <- tibble::tibble(epoch = 1:10, stage = c(rep("N2", 5), rep("REM", 5)))
  r <- .hd(.ecg_psg(10, rr = rr), staging = st)
  expect_equal(r$stage, c("N2", "REM"))
  expect_equal(r$n_epochs, c(5L, 5L))
  expect_lt(abs(r$mean_rr_ms[1] - 1000), 10)
  expect_lt(abs(r$mean_rr_ms[2] - 800), 10)
  expect_lt(abs(r$mean_hr_bpm[1] - 60), 1)
  expect_lt(abs(r$mean_hr_bpm[2] - 75), 1)
  expect_lt(abs(r$n_beats[1] - 150), 4)
  expect_lt(abs(r$n_beats[2] - 187), 6)
  st2 <- tibble::tibble(epoch = 1:10, stage = c("REM", "W", "N3", "N1", "N2", "N2", "N2", "N2", "N2", "N2"))
  expect_equal(.hd(.ecg_psg(10), staging = st2)$stage, c("W", "N1", "N2", "N3", "REM"))
})

test_that("a stretch of one stage shorter than min_segment_s gets no frequency-domain values", {
  st <- tibble::tibble(epoch = 1:20, stage = c(rep("N2", 3), rep("REM", 17)))
  r <- .hd(.ecg_psg(20, rr = hf_rr), staging = st)
  expect_true(is.na(r$lf_power[r$stage == "N2"]) && is.na(r$hf_power[r$stage == "N2"]))
  expect_true(is.na(r$lf_hf_ratio[r$stage == "N2"]))
  expect_false(is.na(r$sdnn_ms[r$stage == "N2"]))                     # the time domain is still there
  expect_false(is.na(r$hf_power[r$stage == "REM"]))
  # a shorter minimum lets the 90 s stretch count
  r2 <- .hd(.ecg_psg(20, rr = hf_rr), staging = st, min_segment_s = 60)
  expect_false(is.na(r2$hf_power[r2$stage == "N2"]))
  expect_lt(abs(r2$hf_power[r2$stage == "N2"] - 1250), 450)
})

test_that("a stretch of exactly min_segment_s counts", {
  st <- tibble::tibble(epoch = 1:20, stage = c(rep("N2", 4), rep("REM", 16)))      # N2 is 120 s
  r <- .hd(.ecg_psg(20, rr = hf_rr), staging = st)
  expect_false(is.na(r$hf_power[r$stage == "N2"]))
})

test_that("the frequency-domain value of a stage is the mean over its stretches, weighted by their beats", {
  # REM for 120 s with a 50 ms modulation (1250 ms^2), N2, then REM for 240 s with 25 ms (312 ms^2)
  rr <- function(t) {
    a <- if (t >= 180) 0.025 else 0.05
    1 + a * sin(2 * pi * 0.25 * t)
  }
  st <- tibble::tibble(epoch = 1:14, stage = c(rep("REM", 4), rep("N2", 2), rep("REM", 8)))
  r <- .hd(.ecg_psg(14, rr = rr), staging = st)
  hf <- r$hf_power[r$stage == "REM"]
  expect_gt(hf, 540); expect_lt(hf, 710)       # weighted by beats: (1250 * 120 + 312 * 240) / 360 = 625; unweighted 781
})

# ── beat rejection ────────────────────────────────────────────────────────

test_that("an ectopic-looking beat and its compensating interval are rejected", {
  clean <- .hd(.ecg_psg(10))
  ect   <- .hd(.ecg_psg(10, shift = c(100, -0.3)))                    # one beat 0.3 s early
  expect_equal(ect$n_beats, clean$n_beats - 2)
  expect_lt(ect$rmssd_ms, 12)                  # successive differences skip the rejected intervals
  # a looser change limit keeps them
  expect_equal(.hd(.ecg_psg(10, shift = c(100, -0.3)), max_rr_change = 0.5)$n_beats, clean$n_beats)
})

test_that("intervals outside min_rr_ms to max_rr_ms are rejected", {
  r <- .hd(.ecg_psg(10), max_rr_ms = 900)
  expect_equal(r$n_beats, 0L)
  expect_true(is.na(r$mean_rr_ms)); expect_true(is.na(r$sdnn_ms)); expect_true(is.na(r$rmssd_ms))
  expect_equal(.hd(.ecg_psg(10), min_rr_ms = 1100)$n_beats, 0L)
})

test_that("missing ECG samples do not stop the calculation", {
  psg <- .ecg_psg(10)
  psg$epochs[[4]]$ECG[100:140] <- NA
  r <- .hd(psg)
  expect_gt(r$n_beats, 280)
})

# ── input ─────────────────────────────────────────────────────────────────

test_that("a recording without an ECG channel is refused, and ecg_channel picks one by label", {
  psg <- .ecg_psg(10)
  none <- psg; none$channel_map$type <- "OTHER"
  expect_error(.hd(none), "No ECG channel")
  expect_gt(.hd(none, ecg_channel = "ECG")$n_beats, 290)
  expect_error(.hd(list()))
})

test_that("staging must match the recording", {
  psg <- .ecg_psg(10)
  expect_error(.hd(psg, staging = tibble::tibble(epoch = 1:5, stage = "N2")), "10 epoch")
  expect_error(.hd(psg, staging = tibble::tibble(epoch = 1:10)), "staging")
})

test_that("a signal with fewer than three beats is refused", {
  x <- rnorm(30 * 250, sd = 0.02); x[round(0.5 * 250) + -12:12] <- x[round(0.5 * 250) + -12:12] +
    exp(-((-12:12) / 250)^2 / (2 * 0.01^2))
  psg <- .psg_from(list(ECG = .sr(x, 250)), "ECG", 1)
  expect_error(.hd(psg))
})

# ── internal helpers ──────────────────────────────────────────────────────

test_that(".rr_band_power() puts a 0.25 Hz modulation in HF and a 0.10 Hz one in LF", {
  t <- seq(0.5, 299.5, by = 1)
  hf <- mrpheus:::.rr_band_power(t, 1000 + 50 * sin(2 * pi * 0.25 * t))
  lf <- mrpheus:::.rr_band_power(t, 1000 + 50 * sin(2 * pi * 0.10 * t))
  expect_length(hf, 2L)
  expect_lt(abs(hf[2] - 1250), 250); expect_lt(hf[1], 100)
  expect_lt(abs(lf[1] - 1250), 300); expect_lt(lf[2], 100)
})

test_that(".rr_band_power() puts tones on the right side of the 0.15 Hz boundary, and ignores 0.03 and 0.45 Hz", {
  t <- seq(0.5, 299.5, by = 1)
  tone <- function(fr) mrpheus:::.rr_band_power(t, 1000 + 50 * sin(2 * pi * fr * t))
  expect_lt(abs(tone(0.13)[1] - 1250), 250); expect_lt(tone(0.13)[2], 50)
  expect_lt(abs(tone(0.17)[2] - 1250), 250); expect_lt(tone(0.17)[1], 50)
  expect_lt(sum(tone(0.03)), 50)                       # very low frequency: in neither band
  expect_lt(sum(tone(0.45)), 50)                       # above HF
})

test_that(".rr_band_power() is NA for a series shorter than 16 s, and ignores the mean and a trend", {
  expect_true(all(is.na(mrpheus:::.rr_band_power(seq(0.5, 12.5, by = 1), rep(1000, 13)))))
  t <- seq(0.5, 299.5, by = 1)
  flat <- mrpheus:::.rr_band_power(t, 1000 + 50 * sin(2 * pi * 0.25 * t))
  trend <- mrpheus:::.rr_band_power(t, 800 + t + 50 * sin(2 * pi * 0.25 * t))
  expect_lt(abs(trend[2] - flat[2]), 100)
  expect_lt(abs(trend[1] - flat[1]), 50)       # a linear trend adds no LF power
})

test_that(".hrv_stage_bands() is NA with no stretch, too few beats, or too many rejected", {
  none <- tibble::tibble(stage = character(), t0 = numeric(), t1 = numeric())
  expect_true(all(is.na(mrpheus:::.hrv_stage_bands(none, numeric(0), numeric(0), logical(0), 300))))
  seg <- tibble::tibble(stage = "N2", t0 = 0, t1 = 300)
  rr_t <- seq(1, 300, by = 1); rr <- rep(1000, 300)
  few <- rep(FALSE, 300); few[1:10] <- TRUE                              # 10 accepted intervals
  expect_true(all(is.na(mrpheus:::.hrv_stage_bands(seg, rr_t, rr, few, 300))))
  half <- rep(c(TRUE, FALSE), 150)                                        # half rejected: under 70%
  expect_true(all(is.na(mrpheus:::.hrv_stage_bands(seg, rr_t, rr, half, 300))))
})

# tests/testthat/test-detect_plms.R
#
# detect_plms() on synthetic leg EMG: 100 Hz noise (sd 3 uV) with bursts of larger
# amplitude (sd 30 uV unless stated) for the movements. Two legs.

.leg_emg <- function(n_epochs, bursts = list(), sr = 100, sd = 3, seed = 1) {
  set.seed(seed)
  n <- n_epochs * 30 * sr
  t <- (seq_len(n) - 1) / sr
  x <- stats::rnorm(n, sd = sd)
  for (b in bursts) {                       # c(start_s, duration_s, sd)
    i <- t >= b[1] & t < b[1] + b[2]
    x[i] <- stats::rnorm(sum(i), sd = b[3])
  }
  .sr(x, sr)
}
b30 <- function(starts, dur = 1, sd = 30) lapply(starts, function(s) c(s, dur, sd))

# left and right leg channels, both typed LEG_EMG
.plm_psg <- function(left = list(), right = list(), n = 20) {
  .psg_from(list(`Leg L` = .leg_emg(n, left, seed = 1), `Leg R` = .leg_emg(n, right, seed = 2)),
            c("LEG_EMG", "LEG_EMG"), n)
}
.dp <- function(...) suppressMessages(detect_plms(...))
.n <- function(r) nrow(r$events)

# ── one movement ──────────────────────────────────────────────────────────

test_that("a 1 s burst is one leg movement with about the right timing", {
  r <- .dp(.plm_psg(left = b30(65)))
  expect_equal(.n(r), 1L)
  expect_named(r$events, c("epoch", "start_s", "end_s", "duration_s", "leg", "plm", "series", "arousal", "stage"))
  expect_lt(abs(r$events$start_s - 65), 0.3)
  expect_lt(abs(r$events$duration_s - 1), 0.5)
  expect_equal(r$events$leg, "Leg L")
  expect_equal(r$events$epoch, 3L)
  expect_false(r$events$plm)
  expect_true(is.na(r$events$series))
  expect_true(is.na(r$events$stage))
  expect_equal(r$summary$n_lm, 1L); expect_equal(r$summary$n_plm, 0L); expect_equal(r$summary$n_series, 0L)
})

test_that("a recording with no movements has none", {
  r <- .dp(.plm_psg())
  expect_equal(.n(r), 0L)
  expect_equal(r$summary$n_lm, 0L)
})

test_that("a movement must rise at least lm_onset_uv above rest", {
  # a burst with sd 8 is about 5 uV above the rest level of about 3: not enough
  psg <- .plm_psg(left = b30(60, sd = 8))
  expect_equal(.n(.dp(psg)), 0L)
  expect_equal(.n(.dp(psg, lm_onset_uv = 4)), 1L)
  expect_equal(.n(.dp(.plm_psg(left = b30(60, sd = 15)))), 1L)       # about 12 uV above rest
})

test_that("a movement ends after lm_end_min_s below lm_end_uv: short breaks stay inside it", {
  one <- .plm_psg(left = list(c(60, 1, 30), c(61.3, 1, 30)))          # 0.3 s break
  two <- .plm_psg(left = list(c(60, 1, 30), c(61.8, 1, 30)))          # 0.8 s break
  expect_equal(.n(.dp(one)), 1L)
  expect_gt(.dp(one)$events$duration_s, 2)
  expect_equal(.n(.dp(two)), 2L)
  expect_equal(.n(.dp(two, lm_end_min_s = 1)), 1L)
})

test_that("lm_end_uv decides where a movement ends: a weaker tail stays inside it", {
  psg <- .plm_psg(left = list(c(60, 1, 30), c(61, 1.5, 6)))      # a strong second, then 1.5 s about 3 uV above rest
  r <- .dp(psg)
  expect_equal(.n(r), 1L)
  expect_gt(r$events$duration_s, 2.3)                             # the tail is above the 2 uV end level
  expect_lt(.dp(psg, lm_end_uv = 5)$events$duration_s, 1.6)       # and below a 5 uV one
})

test_that("movements shorter than min_lm_s or longer than max_lm_s are dropped", {
  expect_equal(.n(.dp(.plm_psg(left = b30(60, dur = 0.1)))), 0L)
  expect_equal(.n(.dp(.plm_psg(left = b30(60, dur = 0.1)), min_lm_s = 0.2)), 1L)
  long <- .plm_psg(left = b30(60, dur = 12))
  expect_equal(.n(.dp(long)), 0L)
  expect_equal(.n(.dp(long, max_lm_s = 15)), 1L)
})

# ── two legs ──────────────────────────────────────────────────────────────

test_that("movements in two legs less than bilateral_gap_s apart are one movement", {
  r <- .dp(.plm_psg(left = b30(60), right = b30(62)))
  expect_equal(.n(r), 1L)
  expect_equal(r$events$leg, "both")
  expect_lt(abs(r$events$start_s - 60), 0.3)
  expect_gt(r$events$end_s, 62.5)                           # runs to the end of the later one
  r2 <- .dp(.plm_psg(left = b30(60), right = b30(66)))
  expect_equal(.n(r2), 2L)
  expect_equal(r2$events$leg, c("Leg L", "Leg R"))
  expect_equal(.n(.dp(.plm_psg(left = b30(60), right = b30(66)), bilateral_gap_s = 8)), 1L)
})

test_that("movements in the same leg are never merged across legs", {
  r <- .dp(.plm_psg(left = b30(c(60, 62))))
  expect_equal(.n(r), 2L)
  expect_equal(r$events$leg, c("Leg L", "Leg L"))
})

test_that("leg_channels selects the legs, and the default is every non-bad LEG_EMG channel", {
  psg <- .plm_psg(left = b30(60), right = b30(100))
  expect_equal(.n(.dp(psg)), 2L)
  expect_equal(.dp(psg, leg_channels = "Leg R")$events$leg, "Leg R")
  psg$channel_map$bad[psg$channel_map$label == "Leg R"] <- TRUE
  expect_equal(.dp(psg)$events$leg, "Leg L")
})

# ── periodic series ───────────────────────────────────────────────────────

test_that("four movements 20 s apart are a periodic series; three are not", {
  r4 <- .dp(.plm_psg(left = b30(c(60, 80, 100, 120))))
  expect_equal(r4$summary$n_lm, 4L); expect_equal(r4$summary$n_plm, 4L); expect_equal(r4$summary$n_series, 1L)
  expect_true(all(r4$events$plm)); expect_equal(r4$events$series, rep(1L, 4))
  r3 <- .dp(.plm_psg(left = b30(c(60, 80, 100))))
  expect_equal(r3$summary$n_lm, 3L); expect_equal(r3$summary$n_plm, 0L)
  expect_equal(.dp(.plm_psg(left = b30(c(60, 80, 100))), min_series = 3L)$summary$n_plm, 3L)
})

test_that("the interval between onsets must be 5 to 90 s", {
  expect_equal(.dp(.plm_psg(left = b30(c(60, 66, 72, 78))))$summary$n_plm, 4L)            # 6 s
  expect_equal(.dp(.plm_psg(left = b30(c(60, 64, 68, 72))))$summary$n_plm, 0L)            # 4 s
  expect_equal(.dp(.plm_psg(left = b30(c(20, 108, 196, 284))))$summary$n_plm, 4L)         # 88 s
  expect_equal(.dp(.plm_psg(left = b30(c(20, 115, 210, 305))))$summary$n_plm, 0L)         # 95 s
  expect_equal(.dp(.plm_psg(left = b30(c(20, 115, 210, 305))), max_interval_s = 100)$summary$n_plm, 4L)
  expect_equal(.dp(.plm_psg(left = b30(c(60, 64, 68, 72))), min_interval_s = 3)$summary$n_plm, 4L)
})

test_that("a movement outside the interval starts a new run, and runs are numbered", {
  r <- .dp(.plm_psg(left = b30(c(30, 50, 70, 90, 300, 320, 340, 360)), n = 15))
  expect_equal(r$summary$n_series, 2L)
  expect_equal(r$events$series, c(1L, 1L, 1L, 1L, 2L, 2L, 2L, 2L))
  r5 <- .dp(.plm_psg(left = b30(c(30, 50, 70, 90, 300)), n = 15))
  expect_equal(r5$events$plm, c(TRUE, TRUE, TRUE, TRUE, FALSE))
  expect_equal(r5$summary$n_lm, 5L); expect_equal(r5$summary$n_plm, 4L)
})

test_that("short runs of movements are not a series even when there are enough movements overall", {
  r <- .dp(.plm_psg(left = b30(c(30, 50, 250, 270)), n = 12))       # two pairs, far apart
  expect_equal(r$summary$n_lm, 4L)
  expect_equal(r$summary$n_plm, 0L)
})

test_that("movements in the two legs build one series when they alternate", {
  r <- .dp(.plm_psg(left = b30(c(60, 100)), right = b30(c(80, 120))))
  expect_equal(r$summary$n_plm, 4L)
  expect_equal(r$events$leg, c("Leg L", "Leg R", "Leg L", "Leg R"))
})

# ── respiratory events ────────────────────────────────────────────────────

test_that("movements within resp_exclusion_s of a respiratory event are dropped", {
  psg <- .plm_psg(left = b30(c(60, 80, 100, 120)))                 # movements about 59.9 to 61.1, ...
  resp <- tibble::tibble(start_s = 50, end_s = 59.6)               # ends 0.3 s before the first starts
  expect_equal(.n(.dp(psg, respiratory_events = resp)), 3L)
  expect_equal(.n(.dp(psg, respiratory_events = resp, resp_exclusion_s = 0)), 4L)
  # an event just after: starts 0.4 s after the movement ends
  after <- tibble::tibble(start_s = 61.5, end_s = 70)
  expect_equal(.n(.dp(psg, respiratory_events = after)), 3L)
  far <- tibble::tibble(start_s = 62.5, end_s = 70)
  expect_equal(.n(.dp(psg, respiratory_events = far)), 4L)
})

test_that("respiratory events may be the list from detect_apneas() or its table, and nothing else", {
  psg <- .plm_psg(left = b30(60))
  ev <- tibble::tibble(start_s = 50, end_s = 59.6)
  expect_equal(.n(.dp(psg, respiratory_events = list(events = ev))), 0L)
  expect_equal(.n(.dp(psg, respiratory_events = ev)), 0L)
  expect_error(.dp(psg, respiratory_events = 5), "detect_apneas")
})

# ── sleep, staging and indices ────────────────────────────────────────────

test_that("movements that start in wake or unscored epochs are dropped, and the rest get their stage", {
  psg <- .plm_psg(left = b30(c(20, 70, 100)))                       # epochs 1, 3, 4
  st <- .stage_tbl(c("W", "N2", "N2", "REM", "N2"), 20); st$stage[3] <- NA
  r <- .dp(psg, staging = st)
  expect_equal(r$events$stage, "REM")                                # epoch 1 wake, epoch 3 unscored, epoch 4 REM
  expect_equal(r$events$epoch, 4L)
})

test_that("staging must match the recording", {
  expect_error(.dp(.plm_psg(), staging = .stage_tbl("N2", 5)), "20 epoch")
  expect_error(.dp(.plm_psg(), staging = tibble::tibble(epoch = 1:20)), "staging")
})

test_that("indices are per hour of sleep and need the staging", {
  psg <- .plm_psg(left = b30(c(60, 80, 100, 120)))
  r <- .dp(psg, staging = .stage_tbl("N2", 20))                      # 600 s of sleep
  h <- 600 / 3600
  expect_equal(r$summary$sleep_hours, h)
  expect_equal(r$summary$lm_index, 4 / h)
  expect_equal(r$summary$plm_index, 4 / h)
  # wake time is not sleep time
  st <- .stage_tbl("N2", 20); st$stage[11:20] <- "W"
  expect_equal(.dp(psg, staging = st)$summary$sleep_hours, 300 / 3600)
  # no staging: indices are NA and a note says so
  expect_message(r0 <- detect_plms(psg), "No staging")
  expect_true(is.na(r0$summary$sleep_hours)); expect_true(is.na(r0$summary$plm_index))
  expect_equal(r0$summary$n_plm, 4L)
  # no sleep at all
  expect_true(is.na(.dp(psg, staging = .stage_tbl("W", 20))$summary$plm_index))
})

# ── arousals ──────────────────────────────────────────────────────────────

test_that("a movement is linked to an arousal that overlaps it or is within arousal_gap_s", {
  psg <- .plm_psg(left = b30(c(60, 80, 100, 120)))       # movements near 60-61, 80-81, 100-101, 120-121
  ar <- tibble::tibble(start_s = c(60.5, 81.3, 105), end_s = c(63, 84, 108))
  r <- .dp(psg, arousals = ar, staging = .stage_tbl("N2", 20))
  expect_equal(r$events$arousal, c(TRUE, TRUE, FALSE, FALSE))        # overlap; 0.2 s after the end; 4 s after; none
  expect_equal(r$summary$plm_arousal_index, 2 / (600 / 3600))
  # a gap of 0.1 s is not enough for the 0.2 s case, a larger gap is
  expect_equal(.dp(psg, arousals = ar, arousal_gap_s = 0.1)$events$arousal[2], FALSE)
  expect_equal(.dp(psg, arousals = ar, arousal_gap_s = 5)$events$arousal[3], TRUE)
})

test_that("an arousal that ended just before the movement is linked, one that ended earlier is not", {
  psg <- .plm_psg(left = b30(60))                           # the movement starts about 59.9
  expect_true(.dp(psg, arousals = tibble::tibble(start_s = 56, end_s = 59.6))$events$arousal)     # 0.3 s before
  expect_false(.dp(psg, arousals = tibble::tibble(start_s = 55, end_s = 58))$events$arousal)      # 1.9 s before
  expect_true(.dp(psg, arousals = tibble::tibble(start_s = 55, end_s = 58), arousal_gap_s = 3)$events$arousal)
})

test_that("the PLM-arousal index counts periodic movements only", {
  psg <- .plm_psg(left = b30(c(60, 80, 100, 120, 400)), n = 15)       # four periodic movements and a lone one
  ar <- tibble::tibble(start_s = c(60.5, 400.5), end_s = c(63, 403))
  r <- .dp(psg, arousals = ar, staging = .stage_tbl("N2", 15))
  expect_equal(r$events$arousal, c(TRUE, FALSE, FALSE, FALSE, TRUE))
  expect_equal(r$summary$plm_arousal_index, 1 / (450 / 3600))
})

test_that("arousals may be the list from detect_arousals() or its table, and nothing else", {
  psg <- .plm_psg(left = b30(60))
  ar <- tibble::tibble(start_s = 60.5, end_s = 63)
  expect_true(.dp(psg, arousals = list(events = ar))$events$arousal)
  expect_true(.dp(psg, arousals = ar)$events$arousal)
  expect_false(.dp(psg)$events$arousal)
  expect_error(.dp(psg, arousals = "x"), "detect_arousals")
})

# ── input ─────────────────────────────────────────────────────────────────

test_that("a recording without a LEG_EMG channel, or an unknown leg channel, is refused", {
  psg <- .plm_psg(left = b30(60))
  none <- psg; none$channel_map$type <- c("OTHER", "OTHER")
  expect_error(.dp(none), "No LEG_EMG")
  expect_error(.dp(psg, leg_channels = c("Leg L", "nope")), "not in the channel map")
  expect_error(detect_plms(list()))
})

# ── internal helpers ──────────────────────────────────────────────────────

test_that(".leg_movements() returns start and end times, and nothing for a too-short signal", {
  x <- as.numeric(.leg_emg(4, list(c(60, 1, 30))))
  lm <- mrpheus:::.leg_movements(x, 100, 0.2, 60, 8, 2, 0.5, 0.5, 10)
  expect_equal(nrow(lm), 1L)
  expect_named(lm, c("start_s", "end_s"))
  expect_lt(lm$start_s, lm$end_s)
  expect_equal(nrow(mrpheus:::.leg_movements(rnorm(10), 100, 0.2, 60, 8, 2, 0.5, 0.5, 10)), 0L)
})

test_that(".running_median() is a centred median, fills missing values, and passes short input through", {
  expect_equal(mrpheus:::.running_median(c(1, 9, 2, 8, 3, 7, 4), 3)[2:6], c(2, 8, 3, 7, 4))
  expect_null(attributes(mrpheus:::.running_median(c(1, 9, 2, 8, 3, 7, 4), 3)))
  expect_equal(mrpheus:::.running_median(c(1, NA, 3, 100, 3), 3)[2], 3)      # NA takes the median first
  expect_equal(mrpheus:::.running_median(c(1, 2, 3), 1), c(1, 2, 3))         # k < 3: unchanged
  expect_equal(mrpheus:::.running_median(rep(NA_real_, 4), 3), rep(NA_real_, 4))
})

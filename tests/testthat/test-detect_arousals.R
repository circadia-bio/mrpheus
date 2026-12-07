# tests/testthat/test-detect_arousals.R
#
# detect_arousals() on synthetic recordings with known bursts: 100 Hz, a 1.5 Hz delta
# background plus noise, alpha (10 Hz) bursts that are arousals, and 13 Hz bursts that
# are spindles and must not be. No real data.

.arousal_psg <- function(bursts = list(), emg_bursts = list(), n_epochs = 6, sr = 100,
                         with_emg = TRUE, seed = 42) {
  set.seed(seed)
  n  <- n_epochs * 30 * sr
  tt <- (seq_len(n) - 1) / sr
  eeg <- 40 * sin(2 * pi * 1.5 * tt) + stats::rnorm(n, sd = 2)
  for (b in bursts) {                      # c(start, duration, frequency, amplitude)
    i <- tt >= b[1] & tt < b[1] + b[2]
    eeg[i] <- eeg[i] + b[4] * sin(2 * pi * b[3] * tt[i])
  }
  emg <- stats::rnorm(n, sd = 1)
  for (b in emg_bursts) {                  # c(start, duration, sd)
    i <- tt >= b[1] & tt < b[1] + b[2]
    emg[i] <- stats::rnorm(sum(i), sd = b[3])
  }
  sig <- list(`EEG C3` = eeg)
  if (with_emg) sig[["EMG chin"]] <- emg
  per <- 30 * sr
  epochs <- lapply(seq_len(n_epochs), function(e) lapply(sig, function(x) x[((e - 1) * per + 1):(e * per)]))
  cm <- tibble::tibble(label = names(sig), type = c("EEG", "EMG")[seq_along(sig)], sample_rate = sr, bad = FALSE)
  structure(list(epochs = epochs, n_epochs = n_epochs, epoch_s = 30, channel_map = cm), class = "mrpheus_psg")
}
.stages <- function(x, n = 6) tibble::tibble(epoch = seq_len(n), stage = rep_len(x, n))
.alpha <- function(start, dur, amp = 20) c(start, dur, 10, amp)
.run <- function(...) suppressMessages(detect_arousals(...))

test_that("an alpha burst of 5 s in N2 is one arousal with about the right timing", {
  r <- .run(.arousal_psg(list(.alpha(75, 5))), .stages("N2"))
  expect_equal(nrow(r$events), 1L)
  expect_named(r$events, c("epoch", "start_s", "end_s", "duration_s", "stage"))
  expect_lt(abs(r$events$start_s - 75), 0.15)                           # within 0.15 s
  expect_lt(abs(r$events$duration_s - 5), 0.3)                          # within 0.3 s
  expect_equal(r$events$epoch, 3L)
  expect_equal(r$events$stage, "N2")
})

test_that("a clean recording has no arousals", {
  expect_equal(nrow(.run(.arousal_psg(), .stages("N2"))$events), 0L)
})

test_that("a burst shorter than 3 s is not an arousal, and min_duration_s changes that", {
  psg <- .arousal_psg(list(.alpha(75, 2)))
  expect_equal(nrow(.run(psg, .stages("N2"))$events), 0L)
  expect_equal(nrow(.run(psg, .stages("N2"), min_duration_s = 1.5)$events), 1L)
  expect_equal(nrow(.run(.arousal_psg(list(.alpha(75, 3.5))), .stages("N2"))$events), 1L)
})

test_that("a spindle (13 Hz) is not an arousal, because the spindle range is left out", {
  expect_equal(nrow(.run(.arousal_psg(list(c(75, 5, 13, 20))), .stages("N2"))$events), 0L)
  # putting 11-16 Hz into the bands makes it one
  r <- .run(.arousal_psg(list(c(75, 5, 13, 20))), .stages("N2"), fast_bands = list(c(11, 16)))
  expect_equal(nrow(r$events), 1L)
})

test_that("a burst above 16 Hz counts, as the rule says", {
  expect_equal(nrow(.run(.arousal_psg(list(c(75, 5, 20, 20))), .stages("N2"))$events), 1L)
})

test_that("an event longer than max_duration_s is dropped", {
  psg <- .arousal_psg(list(.alpha(70, 20)))
  expect_equal(nrow(.run(psg, .stages("N2"))$events), 0L)
  expect_equal(nrow(.run(psg, .stages("N2"), max_duration_s = 30)$events), 1L)
})

test_that("two bursts less than 10 s apart are one event; 10 s or more apart are two", {
  close <- .arousal_psg(list(.alpha(60, 4), .alpha(69, 4)))             # about 5 s between
  r <- .run(close, .stages("N2"))
  expect_equal(nrow(r$events), 1L)
  expect_lt(abs(r$events$duration_s - 13), 0.8)
  far <- .arousal_psg(list(.alpha(50, 4), .alpha(75, 4)))               # about 21 s between
  expect_equal(nrow(.run(far, .stages("N2"))$events), 2L)
  # merged event longer than the maximum is dropped
  expect_equal(nrow(.run(close, .stages("N2"), max_duration_s = 10)$events), 0L)
})

test_that("two bursts that are each too short are not scored together", {
  psg <- .arousal_psg(list(.alpha(60, 2), .alpha(65, 2)))
  expect_equal(nrow(.run(psg, .stages("N2"))$events), 0L)
})

test_that("an arousal needs 10 s of sleep before it, and is not scored in wake", {
  st <- .stages(c("W", "W", "N2", "N2", "N2", "N2"))                    # sleep starts at 60 s
  expect_equal(nrow(.run(.arousal_psg(list(.alpha(63, 5))), st)$events), 0L)   # 3 s after sleep onset
  expect_equal(nrow(.run(.arousal_psg(list(.alpha(75, 5))), st)$events), 1L)   # 15 s after
  expect_equal(nrow(.run(.arousal_psg(list(.alpha(20, 5))), st)$events), 0L)   # in wake
  expect_equal(nrow(.run(.arousal_psg(list(.alpha(3, 5))), .stages("N2"))$events), 0L)   # first seconds of the recording
  # an event that starts exactly where a wake epoch starts is not scored, whatever came before
  edge <- .stages(c("N2", "N2", "W", "W", "N2", "N2"))
  expect_equal(nrow(.run(.arousal_psg(list(.alpha(60, 5))), edge)$events), 0L)
  # unscored (NA) epochs are not sleep
  na <- .stages(c("N2", "N2", NA, "N2", "N2", "N2"))
  expect_equal(nrow(.run(.arousal_psg(list(.alpha(65, 5))), na)$events), 0L)
})

test_that("in REM an arousal needs an EMG increase of at least 1 s", {
  psg_flat <- .arousal_psg(list(.alpha(75, 5)))
  rem <- .stages("REM")
  expect_equal(nrow(.run(psg_flat, rem)$events), 0L)                    # flat EMG
  psg_up <- .arousal_psg(list(.alpha(75, 5)), emg_bursts = list(c(76, 3, 6)))
  r <- .run(psg_up, rem)
  expect_equal(nrow(r$events), 1L)
  expect_equal(r$events$stage, "REM")
  short <- .arousal_psg(list(.alpha(75, 5)), emg_bursts = list(c(76, 0.5, 6)))
  expect_equal(nrow(.run(short, rem)$events), 0L)                       # EMG up for under 1 s
  # NREM does not need it
  expect_equal(nrow(.run(psg_flat, .stages("N2"))$events), 1L)
  # switching the requirement off
  expect_equal(nrow(.run(psg_flat, rem, rem_requires_emg = FALSE)$events), 1L)
})

test_that("without an EMG channel, REM arousals are not scored, with a warning", {
  psg <- .arousal_psg(list(.alpha(75, 5)), with_emg = FALSE)
  expect_message(r <- detect_arousals(psg, .stages("REM")), "No EMG channel")
  expect_equal(nrow(r$events), 0L)
  expect_equal(nrow(.run(psg, .stages("N2"))$events), 1L)
})

test_that("the arousal index is events per hour of sleep, in total and by stage", {
  psg <- .arousal_psg(list(.alpha(40, 5), .alpha(100, 5)))
  st  <- .stages(c("N2", "N2", "N2", "N3", "N3", "N3"))
  r   <- .run(psg, st)
  expect_equal(r$summary$n_arousals, 2L)
  expect_equal(r$summary$sleep_hours, 180 / 3600)
  expect_equal(r$summary$arousal_index, 2 / (180 / 3600))
  expect_equal(r$by_stage$stage, c("N1", "N2", "N3", "REM"))
  expect_equal(r$by_stage$n_arousals, c(0L, 1L, 1L, 0L))
  expect_equal(r$by_stage$arousal_index, c(NA, 1 / (90 / 3600), 1 / (90 / 3600), NA))
  # wake time is not sleep time
  st2 <- .stages(c("W", "N2", "N2", "N2", "N2", "N2"))
  expect_equal(.run(psg, st2)$summary$sleep_hours, 150 / 3600)
})

test_that("a recording with no sleep gives no index", {
  r <- .run(.arousal_psg(), .stages("W"))
  expect_equal(r$summary$n_arousals, 0L)
  expect_true(is.na(r$summary$arousal_index))
})

test_that("input is checked", {
  psg <- .arousal_psg()
  expect_error(detect_arousals(psg, tibble::tibble(epoch = 1:6)), "staging")
  expect_error(detect_arousals(psg, .stages("N2", 5)), "5 row")
  expect_error(detect_arousals(list(), .stages("N2")))
  low <- .arousal_psg(sr = 50)
  expect_error(detect_arousals(low, .stages("N2")), "too low")
  noeeg <- psg; noeeg$channel_map$type[1] <- "OTHER"
  expect_error(detect_arousals(noeeg, .stages("N2")), "No EEG channel")
})

test_that("a missing sample blanks the windows that hold it, and short gaps in a run are joined", {
  psg <- .arousal_psg(list(.alpha(75, 5)))
  psg$epochs[[3]]$`EEG C3`[1750] <- NA                      # t = 77.5 s, in the middle of the burst
  r <- .run(psg, .stages("N2"))
  expect_equal(nrow(r$events), 1L)                           # the 1 s gap is joined (merge_gap_s = 1)
  expect_lt(abs(r$events$duration_s - 5), 0.3)
  expect_equal(nrow(.run(psg, .stages("N2"), merge_gap_s = 0)$events), 0L)   # split into two short runs
})

# tests/testthat/test-compute_rswa.R
#
# compute_rswa() on synthetic chin EMG: 100 Hz noise (sd 2 uV, so a background of about 1.7 uV)
# with sustained (tonic) epochs and short bursts (phasic) added. Epochs 1-10 are N2 and 11-20
# are REM (300 to 600 s); mini-epoch j of epoch e starts at (e - 1) * 30 + 3 * j seconds.

.emg_psg <- function(bursts = list(), tonic = list(), n = 20, sr = 100, sd = 2, seed = 3) {
  set.seed(seed)
  t <- (seq_len(n * 30 * sr) - 1) / sr
  x <- stats::rnorm(length(t), sd = sd)
  for (e in tonic) { i <- t >= (e[1] - 1) * 30 & t < e[1] * 30; x[i] <- stats::rnorm(sum(i), sd = e[2]) }   # c(epoch, sd)
  for (b in bursts) { i <- t >= b[1] & t < b[1] + b[2]; x[i] <- stats::rnorm(sum(i), sd = b[3]) }            # c(start_s, dur_s, sd)
  .psg_from(list(EMG = .sr(x, sr)), "EMG", n)
}
.stg <- .stage_tbl(c(rep("N2", 10), rep("REM", 10)), 20)
.rs <- function(...) suppressMessages(compute_rswa(...))
.ep <- function(r, e) r$epochs[r$epochs$epoch == e, ]
mini_bursts <- function(epoch, minis, sd = 12, dur = 0.5) {                # a burst inside each listed mini-epoch
  lapply(minis, function(j) c((epoch - 1) * 30 + 3 * j + 1, dur, sd))
}

test_that("a quiet recording has no RSWA, a background near the noise level, and the REM bookkeeping", {
  r <- .rs(.emg_psg(), .stg)
  expect_gt(r$summary$background_uv, 1.4); expect_lt(r$summary$background_uv, 2.0)
  expect_equal(r$summary$rem_epochs, 10L); expect_equal(r$summary$rem_minutes, 5); expect_equal(r$summary$n_mini, 100L)
  expect_equal(c(r$summary$pct_phasic_mini, r$summary$pct_tonic_mini, r$summary$pct_any_mini), c(0, 0, 0))
  expect_equal(c(r$summary$pct_tonic_epochs, r$summary$pct_phasic_epochs, r$summary$pct_rswa_epochs), c(0, 0, 0))
  expect_equal(nrow(r$epochs), 10L)
  expect_equal(r$epochs$epoch, 11:20)
  expect_equal(unique(r$epochs$n_mini), 10L)
  expect_named(r$epochs, c("epoch", "n_mini", "n_phasic", "n_tonic", "tonic_epoch", "phasic_epoch", "rswa_epoch"))
})

test_that("the background is a low percentile of the NREM level, and can be given", {
  r <- .rs(.emg_psg(tonic = lapply(1:5, function(e) c(e, 6))), .stg)         # epochs 1-5 (N2 here) noisy, 6-10 quiet
  expect_lt(r$summary$background_uv, 2.0)                                     # the 5th percentile finds the quiet ones
  expect_equal(.rs(.emg_psg(), .stg, background_uv = 3)$summary$background_uv, 3)
  noisy_n1 <- .stage_tbl(c(rep("N1", 5), rep("N2", 5), rep("REM", 10)), 20)
  psg <- .emg_psg(tonic = lapply(1:5, function(e) c(e, 6)))
  expect_lt(.rs(psg, noisy_n1)$summary$background_uv, 2.0)                    # N1, N2 and N3 together
  expect_gt(.rs(psg, noisy_n1, nrem_stages = "N1")$summary$background_uv, 4)  # only the noisy N1
  expect_gt(.rs(.emg_psg(), .stg, background_quantile = 0.9)$summary$background_uv,
            .rs(.emg_psg(), .stg, background_quantile = 0.05)$summary$background_uv)
})

test_that("sustained activity at 2 times the background makes a tonic epoch", {
  r <- .rs(.emg_psg(tonic = list(c(15, 5))), .stg)                            # about 3 times the background
  e <- .ep(r, 15)
  expect_true(e$tonic_epoch); expect_equal(e$n_tonic, 10L)
  expect_true(e$rswa_epoch)
  expect_equal(r$summary$pct_tonic_epochs, 10)                                # 1 of 10
  expect_equal(r$summary$pct_tonic_mini, 10)
  expect_false(.ep(r, 14)$tonic_epoch)
  # weaker activity (below 2 times) is not tonic
  expect_false(.ep(.rs(.emg_psg(tonic = list(c(15, 3))), .stg), 15)$tonic_epoch)
})

test_that("an epoch with exactly half its mini-epochs tonic is tonic", {
  r <- .rs(.emg_psg(bursts = list(c(420, 15, 8))), .stg)                      # the first 5 of 10 mini-epochs of epoch 15
  expect_equal(.ep(r, 15)$n_tonic, 5L)
  expect_true(.ep(r, 15)$tonic_epoch)
})

test_that("tonic_ratio sets the level: 4 asks for more, 1 (the literal AASM wording) counts nearly everything", {
  psg <- .emg_psg(tonic = list(c(15, 5)))
  expect_false(.ep(.rs(psg, .stg, tonic_ratio = 4), 15)$tonic_epoch)
  expect_equal(.rs(.emg_psg(), .stg, tonic_ratio = 1)$summary$pct_tonic_epochs, 100)
})

test_that("an epoch is tonic when tonic_fraction of its mini-epochs are", {
  psg <- .emg_psg(bursts = list(c(420, 12, 8)))                               # the first 4 of 10 mini-epochs of epoch 15
  r <- .rs(psg, .stg)
  expect_equal(.ep(r, 15)$n_tonic, 4L)
  expect_false(.ep(r, 15)$tonic_epoch)
  expect_true(.ep(.rs(psg, .stg, tonic_fraction = 0.3), 15)$tonic_epoch)
})

test_that("a burst in a mini-epoch makes it phasic and not tonic", {
  r <- .rs(.emg_psg(bursts = mini_bursts(16, 0:3)), .stg)
  e <- .ep(r, 16)
  expect_equal(c(e$n_phasic, e$n_tonic), c(4L, 0L))
  expect_equal(r$summary$pct_phasic_mini, 4)
  expect_equal(r$summary$pct_tonic_mini, 0)
})

test_that("a phasic epoch needs phasic_epoch_fraction of its mini-epochs (5 of 10 by the AASM rule)", {
  four <- .rs(.emg_psg(bursts = mini_bursts(16, 0:3)), .stg)
  five <- .rs(.emg_psg(bursts = mini_bursts(16, 0:4)), .stg)
  expect_false(.ep(four, 16)$phasic_epoch); expect_true(.ep(five, 16)$phasic_epoch)
  expect_true(.ep(.rs(.emg_psg(bursts = mini_bursts(16, 0:3)), .stg, phasic_epoch_fraction = 0.3), 16)$phasic_epoch)
  expect_equal(five$summary$pct_phasic_epochs, 10)
  expect_equal(five$summary$pct_rswa_epochs, 10)
})

test_that("a burst must last burst_s: too short or too long is not phasic", {
  short <- .emg_psg(bursts = list(c(451, 0.05, 40)))
  expect_equal(.ep(.rs(short, .stg), 16)$n_phasic, 1L)
  expect_equal(.ep(.rs(short, .stg, burst_s = c(0.3, 5)), 16)$n_phasic, 0L)
  long <- .emg_psg(bursts = list(c(451, 6, 30)))                              # 6 s of high activity, steady enough not to break up
  e <- .ep(.rs(long, .stg), 16)
  expect_equal(e$n_phasic, 0L); expect_gt(e$n_tonic, 0L)                      # too long for a burst, so tonic instead
  expect_gt(.ep(.rs(long, .stg, burst_s = c(0.1, 8)), 16)$n_phasic, 0L)
})

test_that("phasic_ratio is the burst level relative to the background", {
  psg <- .emg_psg(bursts = mini_bursts(16, 0:3, sd = 8))                      # about 4.7 times the background
  expect_equal(.ep(.rs(psg, .stg), 16)$n_phasic, 4L)
  expect_equal(.ep(.rs(psg, .stg, phasic_ratio = 10), 16)$n_phasic, 0L)
})

test_that("any activity counts a mini-epoch once, whether it is tonic, phasic or both", {
  psg <- .emg_psg(tonic = list(c(15, 6)), bursts = mini_bursts(18, 0:9))
  r <- .rs(psg, .stg)
  expect_equal(.ep(r, 15)$n_tonic, 10L); expect_gt(.ep(r, 15)$n_phasic, 0L)    # epoch 15 is tonic and, by its fluctuations, phasic too
  expect_equal(.ep(r, 18)$n_phasic, 10L)
  expect_equal(r$summary$pct_any_mini, 20)                                    # 10 + 10 mini-epochs, the overlap counted once
  expect_lt(r$summary$pct_any_mini, r$summary$pct_phasic_mini + r$summary$pct_tonic_mini)
})

test_that("mini-epochs that overlap exclude_events are left out of the counts and the shares", {
  psg <- .emg_psg(bursts = mini_bursts(16, 0:3))                              # bursts at 451, 454, 457, 460 s
  ex <- tibble::tibble(start_s = 452, end_s = 455)                            # overlaps mini-epochs 450-453 and 453-456
  r <- .rs(psg, .stg, exclude_events = ex)
  e <- .ep(r, 16)
  expect_equal(c(e$n_mini, e$n_phasic), c(8L, 2L))
  expect_equal(r$summary$n_mini, 98L)
  expect_equal(r$summary$pct_phasic_mini, 100 * 2 / 98)
  expect_equal(.rs(psg, .stg, exclude_events = list(events = ex))$summary$n_mini, 98L)
  expect_error(.rs(psg, .stg, exclude_events = 5), "detect_arousals")
  expect_equal(.rs(psg, .stg, exclude_events = tibble::tibble(start_s = numeric(), end_s = numeric()))$summary$n_mini, 100L)
})

test_that("only REM epochs are scored", {
  r <- .rs(.emg_psg(bursts = c(mini_bursts(3, 0:9), mini_bursts(16, 0:1))), .stg)    # epoch 3 is N2
  expect_equal(r$summary$n_mini, 100L)
  expect_equal(r$summary$pct_phasic_mini, 2)
})

test_that("with no NREM mini-epochs the background must be given, and with no REM there is nothing to score", {
  allrem <- .stage_tbl("REM", 20)
  expect_error(.rs(.emg_psg(), allrem), "background_uv")
  expect_equal(.rs(.emg_psg(), allrem, background_uv = 2)$summary$n_mini, 200L)
  none <- .rs(.emg_psg(), .stage_tbl("N2", 20))
  expect_equal(nrow(none$epochs), 0L)
  expect_true(is.na(none$summary$pct_rswa_epochs)); expect_true(is.na(none$summary$pct_phasic_mini))
})

test_that("sustained activity near 3.5 times the background also registers as phasic (a known limitation)", {
  e <- .ep(.rs(.emg_psg(tonic = list(c(15, 6))), .stg), 15)
  expect_true(e$tonic_epoch)
  expect_gt(e$n_phasic, 0L)                                                   # its fluctuations pass 4 times the background
})

test_that("emg_channel picks the channel, and the input is checked", {
  base <- .emg_psg(tonic = list(c(15, 5)))
  quiet <- .emg_psg()
  psg <- .psg_from(list(CHIN = .sr(unlist(lapply(quiet$epochs, `[[`, "EMG")), 100),
                        LEG = .sr(unlist(lapply(base$epochs, `[[`, "EMG")), 100)), c("EMG", "EMG"), 20)
  expect_false(.ep(.rs(psg, .stg), 15)$tonic_epoch)                           # the first EMG channel, CHIN
  expect_true(.ep(.rs(psg, .stg, emg_channel = "LEG"), 15)$tonic_epoch)
  none <- base; none$channel_map$type <- "OTHER"
  expect_error(.rs(none, .stg), "No EMG channel")
  expect_error(.rs(base, .stage_tbl("REM", 5)), "20 epoch")
  expect_error(compute_rswa(list(), .stg))
})

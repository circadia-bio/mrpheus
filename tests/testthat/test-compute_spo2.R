# tests/testthat/test-compute_spo2.R
#
# compute_spo2() and summarise_spo2(): per-epoch SpO2 statistics with dropouts
# left out, and the summary over the staged sleep of a window. Synthetic signals
# with numbers worked out by hand (no participant-derived data).

# An mrpheus_psg holding one channel, `spe` samples an epoch, cut from `sig`
# the way prepare_psg() cuts it (NA beyond the end of the signal)
.spo2_psg <- function(sig, spe = 30, label = "SpO2", epoch_s = 30, n_epochs = ceiling(length(sig) / spe)) {
  sig <- c(sig, rep(NA_real_, spe * n_epochs - length(sig)))
  structure(
    list(
      epochs      = lapply(seq_len(n_epochs), function(i) {
        stats::setNames(list(sig[((i - 1L) * spe + 1L):(i * spe)]), label)
      }),
      n_epochs    = n_epochs,
      epoch_s     = epoch_s,
      channel_map = tibble::tibble(label = label, type = "RESP",
                                   sample_rate = spe / epoch_s, bad = FALSE)
    ),
    class = "mrpheus_psg"
  )
}

# One value per epoch
.by_epoch <- function(v, spe = 30) unlist(lapply(v, function(x) rep(x, spe)))

# ── compute_spo2() ────────────────────────────────────────────────────────

test_that("a clean epoch is valid and its statistics are exact", {
  sig <- c(rep(96, 30), rep(c(88, 90, 92), 10), rep(97, 30))
  e <- compute_spo2(.spo2_psg(sig), "SpO2")
  expect_s3_class(e, "tbl_df")
  expect_equal(e$epoch, 1:3)
  expect_equal(e$n_samples, c(30, 30, 30))
  expect_equal(e$valid, c(TRUE, TRUE, TRUE))
  expect_equal(e$n_valid, c(30L, 30L, 30L))
  expect_equal(e$mean, c(96, 90, 97))
  expect_equal(e$min, c(96, 88, 97))
  expect_equal(e$max, c(96, 92, 97))
  expect_equal(e$n_below, c(0L, 10L, 0L))            # only the 88s: 90 itself is not below 90
})

test_that("90 is not below 90, and 89.9 is", {
  expect_equal(compute_spo2(.spo2_psg(rep(90, 30)), "SpO2")$n_below, 0L)
  expect_equal(compute_spo2(.spo2_psg(rep(89.9, 30)), "SpO2")$n_below, 30L)
})

test_that("zeros, values outside the range and NA are dropouts and are left out", {
  sig <- c(rep(95, 18), rep(0, 6), rep(NA, 3), rep(101, 3))           # 18 of 30 are real
  e <- compute_spo2(.spo2_psg(sig), "SpO2")
  expect_true(e$valid)
  expect_equal(e$n_valid, 18L)
  expect_equal(c(e$mean, e$min, e$max), c(95, 95, 95))
  expect_equal(e$n_below, 0L)                        # the zeros are not time below 90
})

test_that("an epoch needs more than half of its samples: exactly half is not enough", {
  v <- function(n_real) compute_spo2(.spo2_psg(c(rep(95, n_real), rep(0, 30 - n_real))), "SpO2")$valid
  expect_true(v(16))
  expect_false(v(15))
  expect_false(v(12))
})

test_that("`valid_share` changes that rule", {
  sig <- c(rep(95, 12), rep(0, 18))
  expect_false(compute_spo2(.spo2_psg(sig), "SpO2")$valid)
  expect_true(compute_spo2(.spo2_psg(sig), "SpO2", valid_share = 0.3)$valid)
})

test_that("an epoch with no valid sample has NA statistics, not zeros", {
  e <- compute_spo2(.spo2_psg(rep(0, 30)), "SpO2")
  expect_false(e$valid)
  expect_true(all(is.na(c(e$mean, e$min, e$max))))
  expect_equal(c(e$n_valid, e$n_below), c(0L, 0L))
})

test_that("samples missing at the end of the signal (NA padding) are dropouts", {
  sig <- c(rep(95, 30), rep(95, 15))                  # epoch 2 has 15 of 30 samples
  expect_equal(compute_spo2(.spo2_psg(sig), "SpO2")$valid, c(TRUE, FALSE))
  expect_equal(compute_spo2(.spo2_psg(c(sig, 95)), "SpO2")$valid, c(TRUE, TRUE))   # 16 of 30
})

test_that("a narrower valid range turns more samples into dropouts", {
  sig <- c(rep(70, 10), rep(95, 10), rep(99, 10))
  expect_equal(compute_spo2(.spo2_psg(sig), "SpO2")$n_valid, 30L)
  e <- compute_spo2(.spo2_psg(sig), "SpO2", range = c(80, 97))
  expect_equal(e$n_valid, 10L); expect_false(e$valid)
  expect_equal(compute_spo2(.spo2_psg(sig), "SpO2", range = c(80, 100))$n_valid, 20L)
})

test_that("`below` sets the threshold", {
  sig <- rep(c(92, 94), each = 15)
  expect_equal(compute_spo2(.spo2_psg(sig), "SpO2")$n_below, 0L)
  expect_equal(compute_spo2(.spo2_psg(sig), "SpO2", below = 93)$n_below, 15L)
})

test_that("the same epoch gives the same answer at 1 Hz and at 25 Hz", {
  slow <- compute_spo2(.spo2_psg(c(rep(95, 20), rep(85, 10))), "SpO2")
  fast <- compute_spo2(.spo2_psg(c(rep(95, 500), rep(85, 250)), spe = 750), "SpO2")
  expect_equal(slow$mean, fast$mean)
  expect_equal(slow$n_below / slow$n_samples, fast$n_below / fast$n_samples)
  expect_equal(c(slow$min, slow$max), c(fast$min, fast$max))
})

test_that("the result carries the epoch length, the channel and the range", {
  e <- compute_spo2(.spo2_psg(rep(95, 60), epoch_s = 30), "SpO2", range = c(60, 100))
  expect_equal(attr(e, "epoch_s"), 30)
  expect_equal(attr(e, "spo2_channel"), "SpO2")
  expect_equal(attr(e, "range"), c(60, 100))
})

test_that("other channels in the epochs are left alone", {
  psg <- .spo2_psg(rep(95, 60))
  psg$epochs <- lapply(psg$epochs, function(e) c(list(C4 = stats::rnorm(3000)), e))
  psg$channel_map <- tibble::tibble(label = c("C4", "SpO2"), type = c("EEG", "RESP"),
                                    sample_rate = c(100, 1), bad = FALSE)
  expect_equal(compute_spo2(psg, "SpO2")$mean, c(95, 95))
})

test_that("bad input is refused with a message", {
  expect_error(compute_spo2(list(), "SpO2"))
  expect_error(compute_spo2(.spo2_psg(rep(95, 30)), "SaO2"), "not in the channel map")
  psg <- .spo2_psg(rep(95, 30)); psg$epochs <- NULL
  expect_error(compute_spo2(psg, "SpO2"), "no epochs")
})

# ── summarise_spo2() ──────────────────────────────────────────────────────

# Six epochs: 96 | 88 | no signal | 94 | 85 | 97, staged W N2 N2 REM W N3
.sig6   <- .by_epoch(c(96, 88, 0, 94, 85, 97))
.stage6 <- c("W", "N2", "N2", "REM", "W", "N3")
.sp6    <- function() compute_spo2(.spo2_psg(.sig6), "SpO2")

test_that("only staged sleep with valid SpO2 counts: wake and dropout epochs are left out", {
  s <- summarise_spo2(.sp6(), .stage6)
  expect_s3_class(s, "tbl_df")
  expect_equal(nrow(s), 1L)
  expect_equal(s$spo2_mean, (88 + 94 + 97) / 3)       # not the 96 and the 85 of the wake epochs
  expect_equal(s$spo2_min, 88); expect_equal(s$spo2_max, 97)
  expect_equal(s$t90_min, 0.5)                        # the 88 epoch, 30 samples of 1 s
  expect_equal(s$invalid_min, 0.5)                    # the sleep epoch without signal
})

test_that("a smaller window summarises only its own epochs", {
  s <- summarise_spo2(.sp6(), .stage6[4:6], epochs = 4:6)
  expect_equal(s$spo2_mean, 95.5); expect_equal(s$spo2_min, 94); expect_equal(s$spo2_max, 97)
  expect_equal(s$t90_min, 0)                          # valid data, none below 90: 0, not NA
  expect_equal(s$invalid_min, 0)
})

test_that("the mean is weighted by valid samples", {
  psg <- .spo2_psg(c(rep(90, 16), rep(0, 14), rep(100, 30)))   # epoch 1 is valid with 16 samples at 90
  s <- summarise_spo2(compute_spo2(psg, "SpO2"), c("N2", "N2"))
  expect_equal(s$spo2_mean, (16 * 90 + 30 * 100) / 46)
})

test_that("no valid SpO2 in staged sleep gives NA, and says how much sleep was left out", {
  s <- summarise_spo2(.sp6(), c("W", "W"), epochs = c(1, 5))                # wake only
  expect_true(all(is.na(c(s$spo2_mean, s$spo2_min, s$spo2_max, s$t90_min))))
  expect_equal(s$invalid_min, 0)
  s <- summarise_spo2(.sp6(), c(NA, "N2"), epochs = 2:3)                    # an unstaged epoch is not sleep
  expect_true(all(is.na(c(s$spo2_mean, s$spo2_min, s$spo2_max, s$t90_min))))
  expect_equal(s$invalid_min, 0.5)
})

test_that("time below 90 follows the sampling rate, not the number of samples", {
  sp <- compute_spo2(.spo2_psg(c(rep(95, 500), rep(85, 250)), spe = 750), "SpO2")
  expect_equal(summarise_spo2(sp, "N2")$t90_min, 250 * 30 / 750 / 60)       # 10 s
})

test_that("other stage codes work through `sleep_stages`", {
  codes <- c(0L, 2L, 2L, 4L, 0L, 3L)                  # 0 = wake
  s <- summarise_spo2(.sp6(), codes, sleep_stages = 1:5)
  expect_equal(s$spo2_mean, (88 + 94 + 97) / 3)
  expect_equal(s$invalid_min, 0.5)
})

test_that("a stage factor works as a character vector", {
  expect_equal(summarise_spo2(.sp6(), factor(.stage6)), summarise_spo2(.sp6(), .stage6))
})

test_that("`epoch_s` defaults to the attribute and can be given", {
  sp <- .sp6()
  expect_equal(summarise_spo2(sp, .stage6, epoch_s = 60)$t90_min, 1)
  attr(sp, "epoch_s") <- NULL
  expect_error(summarise_spo2(sp, .stage6), "epoch_s")
  expect_equal(summarise_spo2(sp, .stage6, epoch_s = 30)$t90_min, 0.5)
})

test_that("bad input is refused with a message", {
  expect_error(summarise_spo2(.sp6(), c("N2", "N2")), "one value per epoch")
  expect_error(summarise_spo2(.sp6(), "N2", epochs = 7), "between 1 and 6")
  expect_error(summarise_spo2(.sp6(), "N2", epochs = 0), "between 1 and 6")
  expect_error(summarise_spo2(data.frame(a = 1), "N2"))
})

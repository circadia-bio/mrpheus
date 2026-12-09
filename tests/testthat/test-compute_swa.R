# tests/testthat/test-compute_swa.R
#
# compute_swa() on synthetic EEG: a 1.5 Hz sine (inside the 0.5-4 Hz band) whose
# amplitude is a function of time, plus a constant 20 Hz component (outside it).

.swa_psg <- function(amp, n = 40, sr = 100, f = 1.5, seed = 5) {
  set.seed(seed)
  t <- (seq_len(n * 30 * sr) - 1) / sr
  x <- amp(t) * sin(2 * pi * f * t) + 3 * sin(2 * pi * 20 * t) + stats::rnorm(length(t), sd = 0.5)
  .psg_from(list(`EEG C3` = .sr(x, sr)), "EEG", n)
}
.sw <- function(...) suppressMessages(compute_swa(...))
.mixed <- c(rep("W", 4), rep("N2", 16), rep("N3", 12), rep("REM", 8))      # 40 epochs

test_that("SWA is band power, so it goes with the square of the amplitude", {
  psg <- .swa_psg(function(t) ifelse(t < 600, 40, 20))                   # epochs 1-20 at 40, 21-40 at 20
  r <- .sw(psg, .stage_tbl("N2", 40))
  hi <- stats::median(r$epochs$swa[1:20]); lo <- stats::median(r$epochs$swa[21:40])
  expect_gt(hi / lo, 3.6); expect_lt(hi / lo, 4.4)
  expect_named(r$epochs, c("epoch", "stage", "time_h", "swa"))
  expect_equal(nrow(r$epochs), 40L)
})

test_that("power outside the band is left out, and band changes what counts", {
  psg <- .swa_psg(function(t) 40 + 0 * t)
  full <- .sw(psg, .stage_tbl("N2", 40))$epochs$swa
  narrow <- .sw(psg, .stage_tbl("N2", 40), band = c(2, 4))$epochs$swa         # the 1.5 Hz sine is outside
  expect_lt(stats::median(narrow) / stats::median(full), 0.05)
})

test_that("by_stage has each stage present and NREM, with minutes and means", {
  r <- .sw(.swa_psg(function(t) 40 + 0 * t), .stage_tbl(.mixed, 40))
  expect_equal(r$by_stage$stage, c("W", "N2", "N3", "REM", "NREM"))
  expect_equal(r$by_stage$minutes, c(2, 8, 6, 4, 14))
  ep <- r$epochs
  expect_equal(r$by_stage$mean_swa[r$by_stage$stage == "N2"], mean(ep$swa[ep$stage == "N2"]))
  expect_equal(r$by_stage$median_swa[r$by_stage$stage == "N3"], stats::median(ep$swa[ep$stage == "N3"]))
  expect_equal(r$by_stage$mean_swa[r$by_stage$stage == "NREM"], mean(ep$swa[ep$stage %in% c("N2", "N3")]))
})

test_that("nrem_stages sets what the NREM row and the decay use", {
  psg <- .swa_psg(function(t) ifelse(t < 600, 40, 20))
  st <- .stage_tbl(c(rep("N2", 20), rep("N3", 20)), 40)
  r  <- .sw(psg, st, nrem_stages = "N3")
  expect_equal(r$by_stage$minutes[r$by_stage$stage == "NREM"], 10)
  expect_equal(r$by_stage$mean_swa[r$by_stage$stage == "NREM"], r$by_stage$mean_swa[r$by_stage$stage == "N3"])
  expect_equal(r$decay$n_epochs, 20L)
})

test_that("time is hours since the first non-wake epoch, at the middle of each epoch", {
  r <- .sw(.swa_psg(function(t) 40 + 0 * t), .stage_tbl(.mixed, 40))
  expect_true(all(is.na(r$epochs$time_h[1:4])))
  expect_equal(r$epochs$time_h[5], 15 / 3600)
  expect_equal(r$epochs$time_h[6], 45 / 3600)
  st <- .stage_tbl("N2", 40); st$stage[1:2] <- c("W", NA)                  # unscored does not start sleep
  expect_equal(.sw(.swa_psg(function(t) 40 + 0 * t), st)$epochs$time_h[3], 15 / 3600)
})

test_that("by_hour counts NREM minutes in each hour since sleep onset, relative to the first", {
  psg <- .swa_psg(function(t) ifelse(t < 3600, 40, 20), n = 130)           # 65 minutes; the drop is at 60 min
  r <- .sw(psg, .stage_tbl("N2", 130))
  expect_equal(r$by_hour$hour, c(1L, 2L))
  expect_equal(r$by_hour$nrem_minutes, c(60, 5))
  expect_equal(r$by_hour$relative_to_first[1], 1)
  expect_gt(r$by_hour$relative_to_first[2], 0.2); expect_lt(r$by_hour$relative_to_first[2], 0.3)
})

test_that("the decay recovers the time constant of an exponential fall in amplitude", {
  psg <- .swa_psg(function(t) 60 * exp(-t / (3600 * 1.5)), n = 130)
  d <- .sw(psg, .stage_tbl("N2", 130))$decay
  expect_named(d, c("slope_per_h", "half_life_h", "r2", "n_epochs"))
  expect_lt(abs(d$slope_per_h - (-2 / 1.5)), 0.15)                          # power falls at twice the amplitude rate
  expect_lt(abs(d$half_life_h - log(2) / (2 / 1.5)), 0.07)
  expect_gt(d$r2, 0.98)
  expect_equal(d$n_epochs, 130L)
})

test_that("a rising SWA has a positive slope and no half-life", {
  d <- .sw(.swa_psg(function(t) 20 * exp(t / (3600 * 3)), n = 130), .stage_tbl("N2", 130))$decay
  expect_gt(d$slope_per_h, 0)
  expect_true(is.na(d$half_life_h))
})

test_that("a decay needs min_epochs of NREM", {
  psg <- .swa_psg(function(t) 60 * exp(-t / (3600 * 1.5)), n = 40)
  st <- .stage_tbl(c(rep("W", 32), rep("N2", 8)), 40)
  d <- .sw(psg, st)$decay
  expect_true(is.na(d$slope_per_h)); expect_true(is.na(d$r2)); expect_equal(d$n_epochs, 8L)
  expect_false(is.na(.sw(psg, st, min_epochs = 5L)$decay$slope_per_h))
})

test_that("wake is not NREM: a recording with no sleep has no times, hours or decay", {
  r <- .sw(.swa_psg(function(t) 40 + 0 * t), .stage_tbl("W", 40))
  expect_true(all(is.na(r$epochs$time_h)))
  expect_equal(nrow(r$by_hour), 0L)
  expect_true(is.na(r$decay$slope_per_h))
  expect_equal(r$by_stage$stage, c("W", "NREM"))
  expect_true(is.na(r$by_stage$mean_swa[2]))
})

test_that("channel picks the EEG channel, and the input is checked", {
  psg <- .swa_psg(function(t) 40 + 0 * t)
  expect_error(.sw(psg, .stage_tbl("N2", 5)), "40 epoch")
  none <- psg; none$channel_map$type <- "OTHER"
  expect_error(.sw(none, .stage_tbl("N2", 40)), "No EEG channel")
  expect_equal(.sw(none, .stage_tbl("N2", 40), channel = "EEG C3")$epochs$swa, .sw(psg, .stage_tbl("N2", 40))$epochs$swa)
  expect_error(compute_swa(list(), .stage_tbl("N2", 40)))
})

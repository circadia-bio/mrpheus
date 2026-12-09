# tests/testthat/test-detect_rems.R
#
# detect_rems() on synthetic EOG: 100 Hz noise (sd 5 uV) plus saccades that rise by `amp`
# in 0.2 s and fall back slowly over 2 s, with opposite sign in the two channels
# (conjugate movements). Epochs 1-10 are N2 and 11-20 are REM.

.sac <- function(t, s, amp, rise = 0.2, decay = 2) {
  y <- numeric(length(t))
  a <- t >= s & t < s + rise;               y[a] <- amp * (t[a] - s) / rise
  b <- t >= s + rise & t < s + rise + decay; y[b] <- amp * (1 - (t[b] - s - rise) / decay)
  y
}
.eog_psg <- function(sacs = list(), n = 20, sr = 100, seed = 9, sign_roc = -1, channels = 2, noise = 5) {
  set.seed(seed)
  t <- (seq_len(n * 30 * sr) - 1) / sr
  loc <- stats::rnorm(length(t), sd = noise); roc <- stats::rnorm(length(t), sd = noise)
  for (s in sacs) {                          # c(start_s, amp, rise_s, decay_s)
    y <- .sac(t, s[1], s[2], if (length(s) > 2) s[3] else 0.2, if (length(s) > 3) s[4] else 2)
    loc <- loc + y; roc <- roc + sign_roc * y
  }
  sigs <- list(LOC = .sr(loc, sr), ROC = .sr(roc, sr))
  if (channels == 1) sigs <- sigs["LOC"]
  .psg_from(sigs, rep("EOG", channels), n)
}
.stg <- .stage_tbl(c(rep("N2", 10), rep("REM", 10)), 20)
.dr <- function(...) suppressMessages(detect_rems(...))
five <- lapply(c(310, 320, 330, 340, 350), function(s) c(s, 80))

test_that("conjugate saccades in REM are found, with about the right time, size and rise", {
  r <- .dr(.eog_psg(five), .stg)
  expect_equal(nrow(r$events), 5L)
  expect_named(r$events, c("epoch", "time_s", "amplitude_uv", "rise_s"))
  expect_lt(max(abs(r$events$time_s - (c(310, 320, 330, 340, 350) + 0.1))), 0.35)
  expect_true(all(r$events$amplitude_uv > 100 & r$events$amplitude_uv < 190))      # about 2 x 80 after the filter
  expect_true(all(r$events$rise_s <= 0.5))
  expect_equal(r$events$epoch, c(11L, 11L, 12L, 12L, 12L))                        # 330 s starts epoch 12
})

test_that("only movements in REM epochs are kept", {
  r <- .dr(.eog_psg(c(five, list(c(50, 80), c(60, 80)))), .stg)                     # two more, in N2
  expect_equal(nrow(r$events), 5L)
  expect_equal(.dr(.eog_psg(list(c(50, 80), c(60, 80))), .stg)$summary$n_rems, 0L)
})

test_that("a swing that reaches both channels with the same sign is cancelled by the difference", {
  expect_equal(nrow(.dr(.eog_psg(five, sign_roc = 1), .stg)$events), 0L)
})

test_that("one EOG channel on its own is used as it is", {
  one <- .eog_psg(five, channels = 1)
  r <- .dr(one, .stg)
  expect_equal(nrow(r$events), 5L)
  expect_true(all(r$events$amplitude_uv > 55 & r$events$amplitude_uv < 100))        # about 80, not 160
  expect_equal(nrow(.dr(one, .stg, min_amplitude_uv = 100)$events), 0L)
})

test_that("min_amplitude_uv is the smallest swing that counts", {
  small <- lapply(c(310, 320, 330), function(s) c(s, 15))                          # 2 x 15 = 30 in the difference
  mid   <- lapply(c(310, 320, 330), function(s) c(s, 40))                          # 2 x 40 = 80
  q <- function(s) .eog_psg(s, noise = 2)                                          # quiet, so thresholds are about the swing
  expect_equal(nrow(.dr(q(small), .stg)$events), 0L)
  expect_equal(nrow(.dr(q(mid), .stg)$events), 3L)
  expect_equal(nrow(.dr(q(small), .stg, min_amplitude_uv = 20)$events), 3L)
  expect_equal(nrow(.dr(q(mid), .stg, min_amplitude_uv = 100)$events), 0L)
})

test_that("a slow swing is not a rapid eye movement, and max_rise_s changes that", {
  slow <- lapply(c(310, 330, 350), function(s) c(s, 80, 1.2, 3))                    # 1.2 s to rise
  expect_equal(nrow(.dr(.eog_psg(slow), .stg)$events), 0L)
  expect_gt(nrow(.dr(.eog_psg(slow), .stg, max_rise_s = 1.5)$events), 0L)
})

test_that("lowpass_hz limits how fast a swing can be: a 0.1 s pulse survives 10 Hz and not 2 Hz", {
  pulses <- lapply(c(310, 320, 330), function(s) c(s, 40, 0.05, 0.05))
  expect_equal(nrow(.dr(.eog_psg(pulses, noise = 2), .stg)$events), 3L)
  expect_equal(nrow(.dr(.eog_psg(pulses, noise = 2), .stg, lowpass_hz = 2)$events), 0L)
})

test_that("a very slow drift gives no movements", {
  psg <- .eog_psg(list())
  t <- (seq_len(20 * 30 * 100) - 1) / 100
  drift <- 200 * sin(2 * pi * 0.05 * t)
  psg$epochs <- lapply(seq_along(psg$epochs), function(e) {
    i <- ((e - 1) * 3000 + 1):(e * 3000)
    list(LOC = psg$epochs[[e]]$LOC + drift[i], ROC = psg$epochs[[e]]$ROC - drift[i])
  })
  expect_equal(nrow(.dr(psg, .stg)$events), 0L)
})

test_that("movements closer than min_interval_s are reduced to the larger", {
  pair <- list(c(400, 40), c(400.7, 60))                                           # 2 x 40 then 2 x 60, 0.7 s apart
  r <- .dr(.eog_psg(pair), .stg)
  expect_equal(nrow(r$events), 2L)
  one <- .dr(.eog_psg(pair), .stg, min_interval_s = 1.2)
  expect_equal(nrow(one$events), 1L)
  expect_gt(one$events$time_s, 400.4)                                              # the second, larger one
})

test_that("REM density is movements per minute of REM; phasic REM is mini-epochs holding one", {
  sacs <- list(c(421, 80), c(422.5, 80), c(427, 80), c(440, 80))                  # epoch 15; minis [420,423), [426,429), [438,441)
  r <- .dr(.eog_psg(sacs), .stg)
  expect_equal(r$summary$n_rems, 4L)
  expect_equal(r$summary$rem_minutes, 5)
  expect_equal(r$summary$rem_density_per_min, 4 / 5)
  expect_equal(r$summary$n_mini, 100L)
  expect_equal(r$summary$n_phasic_mini, 3L)
  expect_equal(r$summary$pct_phasic_mini, 3)
  expect_equal(nrow(r$by_epoch), 10L)
  e15 <- r$by_epoch[r$by_epoch$epoch == 15, ]
  expect_equal(c(e15$n_rems, e15$n_phasic_mini), c(4L, 3L))
  expect_equal(sum(r$by_epoch$n_rems[r$by_epoch$epoch != 15]), 0L)
  expect_equal(r$by_epoch$epoch, 11:20)
})

test_that("a recording with no REM has no density", {
  r <- .dr(.eog_psg(five), .stage_tbl("N2", 20))
  expect_equal(r$summary$n_rems, 0L)
  expect_true(is.na(r$summary$rem_density_per_min)); expect_true(is.na(r$summary$pct_phasic_mini))
  expect_equal(nrow(r$by_epoch), 0L)
})

test_that("loc_channel and roc_channel choose the pair, and the default is the first two EOG channels", {
  base <- .eog_psg(five)
  quiet <- .eog_psg(list(), seed = 3)
  psg <- .psg_from(list(LOC = .sr(unlist(lapply(base$epochs, `[[`, "LOC")), 100),
                        ROC = .sr(unlist(lapply(base$epochs, `[[`, "ROC")), 100),
                        X1 = .sr(unlist(lapply(quiet$epochs, `[[`, "LOC")), 100),
                        X2 = .sr(unlist(lapply(quiet$epochs, `[[`, "ROC")), 100)), rep("EOG", 4), 20)
  expect_equal(nrow(.dr(psg, .stg)$events), 5L)
  expect_equal(nrow(.dr(psg, .stg, loc_channel = "X1", roc_channel = "X2")$events), 0L)
  psg$channel_map$bad[1:2] <- TRUE                                                 # LOC and ROC bad: the next two are used
  expect_equal(nrow(.dr(psg, .stg)$events), 0L)
})

test_that("the input is checked", {
  psg <- .eog_psg(five)
  none <- psg; none$channel_map$type <- c("OTHER", "OTHER")
  expect_error(.dr(none, .stg), "No EOG channel")
  expect_error(.dr(psg, .stage_tbl("REM", 5)), "20 epoch")
  mixed <- psg; mixed$channel_map$sample_rate[2] <- 50
  expect_error(.dr(mixed, .stg), "same sampling rate")
  expect_error(detect_rems(list(), .stg))
})

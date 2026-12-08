# tests/testthat/test-summarise_ahi.R
#
# summarise_ahi(): AHI for all sleep, NREM, REM and, with a position channel, by position.

.stages10 <- c("W", "N1", "N2", "N2", "N3", "REM", "REM", "N2", "W", "N2")
.st10 <- tibble::tibble(epoch = 1:10, stage = .stages10)
# events: epochs 3 apnea, 4 hypopnea, 6 apnea (REM); 1 and 9 are in wake; one non-respiratory event
.ev10 <- tibble::tibble(epoch = c(3, 4, 6, 1, 9, 3),
                        type  = c("apnea", "hypopnea", "apnea", "apnea", "hypopnea", "arousal"))
.row <- function(tbl, g) tbl[tbl$group == g, ]

# position channel, 1 Hz: epochs 1-5 supine (2), 6-7 left (1), 8-10 prone (3); epoch 2 is mostly supine
.position_psg <- function(codes = c(right = 0, left = 1, supine = 2, prone = 3)) {
  per_epoch <- c(codes[["supine"]], codes[["supine"]], codes[["supine"]], codes[["supine"]], codes[["supine"]],
                 codes[["left"]], codes[["left"]], codes[["prone"]], codes[["prone"]], codes[["prone"]])
  x <- unlist(lapply(per_epoch, function(v) rep(v, 30)))
  x[31:35] <- codes[["left"]]                       # a minority of epoch 2 samples
  .psg_from(list(pos = .sr(x, 1)), "POSITION", 10)
}

test_that("all, NREM and REM are events per hour of sleep in that group", {
  r <- summarise_ahi(.ev10, .st10)
  expect_equal(r$group, c("all", "NREM", "REM"))
  expect_equal(r$n_events, c(3L, 2L, 1L))
  expect_equal(r$hours, c(8, 6, 2) * 30 / 3600)
  expect_equal(r$ahi, c(3 / (8 * 30 / 3600), 2 / (6 * 30 / 3600), 1 / (2 * 30 / 3600)))
})

test_that("events in wake, and events that are not apneas or hypopneas, are not counted", {
  r <- summarise_ahi(.ev10, .st10)
  expect_equal(.row(r, "all")$n_events, 3L)           # epochs 1 and 9 (wake) and the arousal are out
})

test_that("wake and unscored epochs count in no group's hours", {
  st <- tibble::tibble(epoch = 1:4, stage = c("W", NA, "N2", "REM"))
  r <- summarise_ahi(tibble::tibble(epoch = c(3, 4), type = "apnea"), st)
  expect_equal(.row(r, "all")$hours, 2 * 30 / 3600)
})

test_that("a group with no sleep time has hours 0 and an NA index", {
  st <- tibble::tibble(epoch = 1:3, stage = c("N2", "N2", "W"))
  r <- summarise_ahi(tibble::tibble(epoch = 1, type = "apnea"), st)
  expect_equal(.row(r, "REM")$hours, 0)
  expect_true(is.na(.row(r, "REM")$ahi))
  expect_equal(.row(r, "REM")$n_events, 0L)
})

test_that("the events may be the list from detect_apneas() or its table", {
  expect_equal(summarise_ahi(list(events = .ev10), .st10), summarise_ahi(.ev10, .st10))
  expect_error(summarise_ahi(5, .st10), "detect_apneas")
  expect_error(summarise_ahi(tibble::tibble(epoch = 1), .st10), "detect_apneas")
  expect_error(summarise_ahi(.ev10, tibble::tibble(epoch = 1:10)), "staging")
})

test_that("events outside the recording are ignored", {
  ev <- tibble::tibble(epoch = c(0, 3, 99), type = "apnea")
  expect_equal(.row(summarise_ahi(ev, .st10), "all")$n_events, 1L)
})

test_that("epoch_s sets the hours when there is no psg, and psg$epoch_s when there is", {
  expect_equal(.row(summarise_ahi(.ev10, .st10, epoch_s = 60), "all")$hours, 8 * 60 / 3600)
  psg <- .position_psg(); psg$epoch_s <- 30
  expect_equal(.row(summarise_ahi(.ev10, .st10, psg = psg, epoch_s = 60), "all")$hours, 8 * 30 / 3600)
})

test_that("with a position channel, each position gets the sleep time and events in it", {
  r <- summarise_ahi(.ev10, .st10, psg = .position_psg(), position_channel = "pos")
  expect_equal(r$group, c("all", "NREM", "REM", "supine", "non_supine", "left", "right", "prone"))
  # supine: epochs 1-5, asleep 2-5; events in 3 and 4
  expect_equal(.row(r, "supine")$hours, 4 * 30 / 3600)
  expect_equal(.row(r, "supine")$n_events, 2L)
  # left: epochs 6-7, both asleep (REM); event in 6
  expect_equal(.row(r, "left")$hours, 2 * 30 / 3600)
  expect_equal(.row(r, "left")$n_events, 1L)
  # prone: epochs 8-10, asleep 8 and 10; no events
  expect_equal(.row(r, "prone")$hours, 2 * 30 / 3600)
  expect_equal(.row(r, "prone")$ahi, 0)
  # nobody on the right
  expect_equal(.row(r, "right")$hours, 0)
  expect_true(is.na(.row(r, "right")$ahi))
  # non-supine: sleep epochs 6, 7, 8, 10
  expect_equal(.row(r, "non_supine")$hours, 4 * 30 / 3600)
  expect_equal(.row(r, "non_supine")$n_events, 1L)
})

test_that("epochs without a position reading are in no position group", {
  psg <- .position_psg()
  psg$epochs[[10]]$pos[] <- NA                           # epoch 10 is asleep and was prone
  r <- summarise_ahi(.ev10, .st10, psg = psg, position_channel = "pos")
  expect_equal(.row(r, "prone")$hours, 1 * 30 / 3600)    # only epoch 8 is left
  expect_equal(.row(r, "non_supine")$hours, 3 * 30 / 3600)   # 6, 7, 8 (not the unknown epoch 10)
})

test_that("an epoch's position is its most frequent value", {
  # epoch 2 has 25 supine samples and 5 left: it is supine, so the supine hours include it
  r <- summarise_ahi(.ev10, .st10, psg = .position_psg(), position_channel = "pos")
  expect_equal(.row(r, "supine")$hours, 4 * 30 / 3600)   # epochs 2, 3, 4, 5
  expect_equal(.row(r, "left")$hours, 2 * 30 / 3600)
})

test_that("position_codes sets the coding of the position channel", {
  codes <- c(right = 10, left = 11, supine = 12, prone = 13)
  r <- summarise_ahi(.ev10, .st10, psg = .position_psg(codes), position_channel = "pos", position_codes = codes)
  expect_equal(.row(r, "supine")$n_events, 2L)
  expect_equal(.row(r, "left")$n_events, 1L)
  # read with the default (SHHS) coding the same channel is not supine
  r2 <- summarise_ahi(.ev10, .st10, psg = .position_psg(codes), position_channel = "pos")
  expect_equal(.row(r2, "supine")$hours, 0)
})

test_that("a position channel needs the psg that holds it, and matching epochs", {
  expect_error(summarise_ahi(.ev10, .st10, position_channel = "pos"), "position_channel")
  expect_error(summarise_ahi(.ev10, .st10, psg = .position_psg(), position_channel = "nope"), "position_channel")
  expect_error(summarise_ahi(.ev10, .st10[1:5, ], psg = .position_psg(), position_channel = "pos"), "different numbers")
})

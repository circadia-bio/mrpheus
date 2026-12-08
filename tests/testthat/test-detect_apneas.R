# tests/testthat/test-detect_apneas.R
#
# detect_apneas() on synthetic recordings: 0.25 Hz breathing at 10 Hz with amplitude
# steps for the events, SpO2 at 1 Hz with square dips, effort in the same form.

.da <- function(...) suppressMessages(detect_apneas(...))
.flow_psg <- function(steps, n = 14, spo2 = NULL, effort = NULL, types = "AIRFLOW") {
  sigs <- list(flow = .breathing(n, steps))
  ty <- types
  if (!is.null(spo2))   { sigs$spo2 <- spo2;   ty <- c(ty, "SPO2") }
  if (!is.null(effort)) { sigs$eff  <- effort; ty <- c(ty, "EFFORT") }
  .psg_from(sigs, ty, n)
}

# ── apneas ────────────────────────────────────────────────────────────────

test_that("a 95% drop for 15 s is an apnea, with about the right timing and shape", {
  r <- .da(.flow_psg(list(c(120, 15, 0.05))))
  expect_equal(nrow(r$events), 1L)
  expect_equal(r$events$type, "apnea")
  expect_lt(abs(r$events$start_s - 120), 2)
  expect_lt(abs(r$events$end_s - 135), 2)
  expect_equal(r$events$epoch, 5L)
  expect_named(r$events, c("epoch", "start_s", "end_s", "duration_s", "type", "subtype",
                           "desaturation", "arousal", "stage"))
  expect_equal(r$summary$n_apneas, 1L)
  expect_equal(r$summary$n_hypopneas, 0L)
  expect_equal(r$summary$n_events, 1L)
  expect_identical(attr(r, "hypopnea_rule"), "aasm_recommended")
})

test_that("clean breathing has no events", {
  expect_equal(nrow(.da(.flow_psg(list()))$events), 0L)
})

test_that("a drop shorter than 10 s is not an event, and min_duration_s changes that", {
  expect_equal(nrow(.da(.flow_psg(list(c(120, 8, 0.05))))$events), 0L)
  # a short, shallower drop that a desaturation confirms: scored only when the minimum is lowered
  psg <- .flow_psg(list(c(120, 8, 0.5)), spo2 = .spo2(14, list(c(125, 25, 5))))
  expect_equal(nrow(.da(psg)$events), 0L)
  expect_equal(.da(psg, min_duration_s = 4)$events$type, "hypopnea")
})

test_that("an unplugged (flat) airflow channel reads as an apnea", {
  psg <- .flow_psg(list(c(120, 15, 0)))
  r <- .da(psg)
  expect_equal(r$events$type, "apnea")
})

test_that("apnea_threshold and apnea_share decide apnea or hypopnea", {
  # an 80% drop: a hypopnea candidate by default, an apnea when the threshold is 70%
  spo2 <- .spo2(14, list(c(130, 25, 5)))
  psg  <- .flow_psg(list(c(120, 18, 0.2)), spo2 = spo2)
  expect_equal(.da(psg)$events$type, "hypopnea")
  expect_equal(.da(psg, apnea_threshold = 0.7)$events$type, "apnea")
  # a 95% drop is a hypopnea when the share of windows needed is above what it reaches
  expect_equal(.da(.flow_psg(list(c(120, 15, 0.05))), apnea_share = 1.1)$events$type, character(0))
})

test_that("frequent events do not drag the baseline down", {
  steps <- lapply(seq(100, 460, by = 40), function(s) c(s, 12, 0.05))   # 10 apneas, one every 40 s
  r <- .da(.flow_psg(steps, n = 17))
  expect_equal(r$summary$n_apneas, 10L)
})

test_that("two drops closer than merge_gap_s are one event; further apart they are two", {
  near <- .flow_psg(list(c(120, 12, 0.05), c(133, 12, 0.05)))              # about 1 s of normal breathing between
  expect_equal(nrow(.da(near)$events), 1L)
  far <- .flow_psg(list(c(120, 12, 0.05), c(138, 12, 0.05)),              # about 6 s between
                   spo2 = .spo2(14, list(c(125, 40, 5))))
  expect_equal(nrow(.da(far)$events), 2L)
  # joined, the two drops are one longer event, which is half apnea windows: a hypopnea, confirmed by the dip
  m <- .da(far, merge_gap_s = 8)
  expect_equal(nrow(m$events), 1L)
  expect_gt(m$events$duration_s, 25)
})

test_that("baseline_quantile sets how much of the recent past counts as normal breathing", {
  steps <- lapply(seq(100, 460, by = 40), function(s) c(s, 12, 0.05))
  psg <- .flow_psg(steps, n = 17)
  expect_equal(.da(psg)$summary$n_apneas, 10L)
  # the lowest quartile of the last 2 minutes is itself an apnea: the drops are no longer drops
  expect_lt(.da(psg, baseline_quantile = 0.1)$summary$n_apneas, 10L)
})

# ── hypopneas ─────────────────────────────────────────────────────────────

hyp_psg <- function(depth, ...) {
  .flow_psg(list(c(120, 18, 0.5)), spo2 = .spo2(14, list(c(130, 25, depth))), ...)
}

test_that("a 50% drop with a desaturation of at least 3 points is a hypopnea", {
  r <- .da(hyp_psg(5))
  expect_equal(r$events$type, "hypopnea")
  expect_equal(r$summary$n_hypopneas, 1L)
  expect_lt(abs(r$events$desaturation - 5), 0.1)
  expect_true(is.na(r$events$subtype))
})

test_that("hypopnea_threshold is the smallest drop that counts", {
  spo2 <- .spo2(14, list(c(130, 25, 5)))
  weak   <- .flow_psg(list(c(120, 18, 0.75)), spo2 = spo2)                # a 25% drop
  strong <- .flow_psg(list(c(120, 18, 0.65)), spo2 = spo2)                # a 35% drop
  expect_equal(nrow(.da(weak)$events), 0L)
  expect_equal(nrow(.da(strong)$events), 1L)
  expect_equal(nrow(.da(weak, hypopnea_threshold = 0.2)$events), 1L)
  expect_equal(nrow(.da(strong, hypopnea_threshold = 0.5)$events), 0L)
})

test_that("a desaturation of exactly the threshold counts", {
  expect_equal(nrow(.da(hyp_psg(3))$events), 1L)
  expect_equal(nrow(.da(hyp_psg(4), hypopnea_rule = "aasm_acceptable")$events), 1L)
})

test_that("the nadir is searched until desaturation_lag_s after the event ends", {
  # the dip starts about 40 s after the event ends (about 138 s)
  psg <- .flow_psg(list(c(120, 18, 0.5)), spo2 = .spo2(14, list(c(178, 25, 5))))
  expect_equal(nrow(.da(psg)$events), 0L)
  expect_equal(nrow(.da(psg, desaturation_lag_s = 60)$events), 1L)
})

test_that("the recommended rule needs 3 points, the acceptable rule 4", {
  psg <- hyp_psg(3.5)
  expect_equal(nrow(.da(psg)$events), 1L)
  expect_equal(nrow(.da(psg, hypopnea_rule = "aasm_acceptable")$events), 0L)
  expect_equal(nrow(.da(hyp_psg(5), hypopnea_rule = "aasm_acceptable")$events), 1L)
  expect_identical(attr(.da(psg, hypopnea_rule = "aasm_acceptable"), "hypopnea_rule"), "aasm_acceptable")
  # below 3 points: not scored by either rule
  expect_equal(nrow(.da(hyp_psg(2))$events), 0L)
  expect_equal(nrow(.da(hyp_psg(2), hypopnea_rule = "aasm_acceptable")$events), 0L)
})

test_that("desaturation_threshold overrides the rule's 3 or 4 points", {
  expect_equal(nrow(.da(hyp_psg(2.5), desaturation_threshold = 2)$events), 1L)
  expect_equal(nrow(.da(hyp_psg(5), desaturation_threshold = 6)$events), 0L)
  expect_equal(nrow(.da(hyp_psg(2.5), hypopnea_rule = "aasm_acceptable", desaturation_threshold = 2)$events), 1L)
})

test_that("an arousal confirms a hypopnea under the recommended rule only", {
  psg <- hyp_psg(1)                                   # a 1-point dip: no desaturation criterion met
  ar  <- tibble::tibble(start_s = 140, end_s = 144)   # 2 s after the event ends (about 138)
  r <- .da(psg, arousals = ar)
  expect_equal(r$events$type, "hypopnea")
  expect_true(r$events$arousal)
  expect_equal(nrow(.da(psg, arousals = ar, hypopnea_rule = "aasm_acceptable")$events), 0L)
})

test_that("an arousal counts only from the event start to arousal_window_s after its end", {
  psg <- hyp_psg(1)
  expect_equal(nrow(.da(psg, arousals = tibble::tibble(start_s = 118, end_s = 119))$events), 0L)   # before the event
  expect_equal(nrow(.da(psg, arousals = tibble::tibble(start_s = 145, end_s = 148))$events), 0L)   # 7 s after the end
  expect_equal(nrow(.da(psg, arousals = tibble::tibble(start_s = 145, end_s = 148), arousal_window_s = 10)$events), 1L)
  expect_equal(nrow(.da(psg, arousals = tibble::tibble(start_s = 125, end_s = 128))$events), 1L)   # inside
})

test_that("arousals may be given as the list from detect_arousals() or its events table", {
  psg <- hyp_psg(1)
  ev  <- tibble::tibble(start_s = 140, end_s = 144)
  expect_equal(.da(psg, arousals = list(events = ev))$events, .da(psg, arousals = ev)$events)
  expect_error(.da(psg, arousals = list(events = tibble::tibble(x = 1))), "detect_arousals")
  expect_error(.da(psg, arousals = 5), "detect_arousals")
})

test_that("without SpO2 and without arousals no hypopnea is scored, with a warning; an apnea still is", {
  psg <- .flow_psg(list(c(120, 18, 0.5), c(250, 15, 0.05)))
  expect_message(r <- detect_apneas(psg), "cannot be confirmed")
  expect_equal(r$summary$n_hypopneas, 0L)
  expect_equal(r$summary$n_apneas, 1L)
})

test_that("SpO2 dropouts (outside spo2_range, or missing) do not count as desaturation", {
  spo2 <- .spo2(14, list(c(130, 25, 5)))
  x <- as.numeric(spo2); x[150:155] <- 0; x[160] <- NA          # zeros and an NA inside the nadir window
  psg <- .flow_psg(list(c(120, 18, 0.5)), spo2 = .sr(x, 1))
  r <- .da(psg)
  expect_lt(abs(r$events$desaturation - 5), 0.1)
  # narrowing the range turns the dip itself into dropouts, so no desaturation is seen
  expect_equal(nrow(.da(psg, spo2_range = c(95, 100))$events), 0L)
})

# ── apnea type ────────────────────────────────────────────────────────────

test_that("effort absent throughout is central, present throughout obstructive, absent then back mixed", {
  steps <- list(c(120, 15, 0.05))
  eff <- function(s) .breathing(14, s, phase = 1)
  expect_equal(.da(.flow_psg(steps, effort = eff(list(c(120, 15, 0.05)))))$events$subtype, "central")
  expect_equal(.da(.flow_psg(steps, effort = eff(list())))$events$subtype, "obstructive")
  expect_equal(.da(.flow_psg(steps, effort = eff(list(c(120, 7, 0.05)))))$events$subtype, "mixed")
  r <- .da(.flow_psg(steps, effort = eff(list(c(120, 15, 0.05)))))
  expect_equal(r$summary$n_central, 1L)
  expect_equal(r$summary$n_obstructive, 0L)
  expect_equal(r$summary$n_mixed, 0L)
  ro <- .da(.flow_psg(steps, effort = eff(list())))
  expect_equal(c(ro$summary$n_obstructive, ro$summary$n_central, ro$summary$n_mixed), c(1L, 0L, 0L))
  rm <- .da(.flow_psg(steps, effort = eff(list(c(120, 7, 0.05)))))
  expect_equal(c(rm$summary$n_obstructive, rm$summary$n_central, rm$summary$n_mixed), c(0L, 0L, 1L))
})

test_that("effort that is reduced but not absent does not make an apnea central", {
  steps <- list(c(120, 15, 0.05))
  eff <- function(a) .breathing(14, list(c(120, 15, a)), phase = 1)
  expect_equal(.da(.flow_psg(steps, effort = eff(0.5)))$events$subtype, "obstructive")     # a 50% drop: still present
  expect_equal(.da(.flow_psg(steps, effort = eff(0.1)))$events$subtype, "central")         # a 90% drop: absent
})

test_that("an apnea and a hypopnea are counted separately", {
  psg <- .flow_psg(list(c(120, 18, 0.5), c(250, 15, 0.05)), spo2 = .spo2(14, list(c(130, 25, 5))))
  r <- .da(psg)
  expect_equal(r$events$type, c("hypopnea", "apnea"))
  expect_equal(c(r$summary$n_apneas, r$summary$n_hypopneas, r$summary$n_events), c(1L, 1L, 2L))
})

test_that("without an effort channel the apnea type is NA, and effort_channel picks one by label", {
  expect_true(is.na(.da(.flow_psg(list(c(120, 15, 0.05))))$events$subtype))
  psg <- .flow_psg(list(c(120, 15, 0.05)), effort = .breathing(14, list(c(120, 15, 0.05)), phase = 1))
  psg$channel_map$type[psg$channel_map$label == "eff"] <- "OTHER"           # not typed EFFORT
  expect_true(is.na(.da(psg)$events$subtype))
  expect_equal(.da(psg, effort_channel = "eff")$events$subtype, "central")
})

# ── staging ───────────────────────────────────────────────────────────────

test_that("events that start in wake are dropped, and the others get their stage", {
  psg <- .flow_psg(list(c(120, 15, 0.05), c(300, 15, 0.05)))
  st  <- .stage_tbl(c("N2", "N2", "N2", "N2", "W", "N2", "N2", "N2", "N2", "N2", "REM", "N2", "N2", "N2"), 14)
  r <- .da(psg, staging = st)                         # the first event is in epoch 5 (wake)
  expect_equal(nrow(r$events), 1L)
  expect_equal(r$events$stage, "REM")                 # the second is in epoch 11
  # without staging both are kept and the stage is NA
  r0 <- .da(psg)
  expect_equal(nrow(r0$events), 2L)
  expect_true(all(is.na(r0$events$stage)))
})

test_that("events that start in an unscored epoch are dropped too", {
  psg <- .flow_psg(list(c(120, 15, 0.05)))
  st <- .stage_tbl("N2", 14); st$stage[5] <- NA
  expect_equal(nrow(.da(psg, staging = st)$events), 0L)
})

test_that("staging must match the recording", {
  psg <- .flow_psg(list())
  expect_error(.da(psg, staging = .stage_tbl("N2", 5)), "14 epoch")
  expect_error(.da(psg, staging = tibble::tibble(epoch = 1:14)), "staging")
})

# ── channels and input ────────────────────────────────────────────────────

test_that("a RESP channel is used when there is no AIRFLOW channel, and airflow_channel overrides", {
  psg <- .flow_psg(list(c(120, 15, 0.05)), types = "RESP")
  expect_equal(nrow(.da(psg)$events), 1L)
  psg2 <- .psg_from(list(a = .breathing(14, list()), b = .breathing(14, list(c(120, 15, 0.05)))),
                    c("OTHER", "OTHER"), 14)
  expect_error(.da(psg2), "No AIRFLOW or RESP")
  expect_equal(nrow(.da(psg2, airflow_channel = "b")$events), 1L)
  expect_equal(nrow(.da(psg2, airflow_channel = "a")$events), 0L)
})

test_that(".events_table() takes the list or the table and refuses anything else", {
  ev <- tibble::tibble(start_s = 1)
  expect_identical(mrpheus:::.events_table(list(events = ev), "x", "f"), ev)
  expect_identical(mrpheus:::.events_table(ev, "x", "f"), ev)
  expect_error(mrpheus:::.events_table(5, "x", "f"), "must be the output of")
  expect_error(mrpheus:::.events_table(list(a = 1), "x", "f"), "must be the output of")
})

test_that("input is checked", {
  expect_error(detect_apneas(list()))
  expect_error(.da(.flow_psg(list()), hypopnea_rule = "other"))
})

# ── internal helpers ──────────────────────────────────────────────────────

test_that(".join_runs() joins runs separated by at most `gap` windows", {
  runs <- list(first = c(1L, 5L, 20L), last = c(3L, 8L, 25L))
  j <- mrpheus:::.join_runs(runs, 1L)
  expect_equal(j$first, c(1L, 20L)); expect_equal(j$last, c(8L, 25L))
  j0 <- mrpheus:::.join_runs(runs, 0L)
  expect_equal(j0$first, c(1L, 5L, 20L))
  expect_equal(mrpheus:::.join_runs(list(first = 4L, last = 9L), 5L), list(first = 4L, last = 9L))
})

test_that(".causal_quantile() uses the n values before each position, and the first n at the start", {
  expect_equal(mrpheus:::.causal_quantile(as.numeric(1:10), 3, 0.5), c(2, 1, 1.5, 2, 3, 4, 5, 6, 7, 8))
  expect_equal(mrpheus:::.causal_quantile(c(1, NA, 3, 4), 2, 0.5)[3], 1)          # NA is skipped
  expect_equal(mrpheus:::.causal_quantile(numeric(0), 3, 0.5), numeric(0))
})

test_that(".apnea_subtype() reads the effort reduction in the windows of an apnea", {
  expect_equal(mrpheus:::.apnea_subtype(rep(0.95, 15)), "central")
  expect_equal(mrpheus:::.apnea_subtype(rep(0.1, 15)), "obstructive")
  expect_equal(mrpheus:::.apnea_subtype(c(rep(0.95, 5), rep(0.1, 10))), "mixed")
  expect_equal(mrpheus:::.apnea_subtype(c(0.95, 0.9)), NA_character_)
  # absent in the first and last thirds with a gap between: central, unless the share asked for is higher
  mix <- c(rep(0.95, 7), rep(0.1, 3), rep(0.95, 5))
  expect_equal(mrpheus:::.apnea_subtype(mix, share = 0.6), "central")
  expect_equal(mrpheus:::.apnea_subtype(mix, share = 0.9), "obstructive")
  expect_equal(mrpheus:::.apnea_subtype(c(NA, rep(0.95, 15))), "central")
})

test_that(".event_desaturation() is the 90th percentile of the baseline minus the nadir", {
  x <- c(rep(96, 200), rep(91, 20), rep(96, 50))
  expect_equal(mrpheus:::.event_desaturation(x, 1, 200, 215, 120, 30), 5)
  expect_equal(mrpheus:::.event_desaturation(x, 1, 200, 215, 120, 0), 5)
  expect_equal(mrpheus:::.event_desaturation(x, 1, 30, 40, 120, 30), 0)           # nothing lower after it
  expect_equal(mrpheus:::.event_desaturation(c(rep(90, 100), rep(96, 50)), 1, 100, 110, 120, 30), 0)   # higher, not negative
  expect_true(is.na(mrpheus:::.event_desaturation(rep(NA_real_, 300), 1, 200, 215, 120, 30)))
  expect_equal(mrpheus:::.event_desaturation(c(rep(98, 100), 97, 80, rep(98, 50)), 1, 100, 102, 120, 0), 18)
  # the baseline is the 90th percentile, so one high reading does not set it
  expect_equal(mrpheus:::.event_desaturation(c(rep(96, 199), 100, rep(91, 20)), 1, 200, 219, 120, 0), 5)
  expect_true(is.na(mrpheus:::.event_desaturation(c(rep(98, 100), 97, 80, rep(98, 50)), 1, 100, 100, 120, 0)))   # empty window
})

test_that(".amplitude_reduction() is about 0.95 in a 95% drop and about 0 in normal breathing", {
  rd <- mrpheus:::.amplitude_reduction(.breathing(14, list(c(120, 40, 0.05))), 10, 4, 1, 120, 0.75)
  expect_gt(rd$reduction[rd$centre > 125 & rd$centre < 155] |> min(), 0.9)
  expect_lt(abs(stats::median(rd$reduction[rd$centre > 200])), 0.05)
})

test_that(".check_staging() returns one stage per epoch in epoch order", {
  st <- tibble::tibble(epoch = c(2, 1, 3), stage = c("N2", "W", "REM"))
  expect_equal(mrpheus:::.check_staging(st, 3), c("W", "N2", "REM"))
})

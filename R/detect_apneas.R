#' Detect respiratory events (apneas and hypopneas)
#'
#' Detects apneas and hypopneas on the continuous airflow signal, following the
#' AASM scoring rules: an apnea is a drop of at least 90% in airflow amplitude
#' from the pre-event baseline lasting at least 10 s; a hypopnea is a drop of at
#' least 30% lasting at least 10 s that is accompanied by an oxygen desaturation
#' or an arousal. Where an effort channel exists, apneas are typed obstructive,
#' central or mixed.
#'
#' **Experimental.** The detector approximates the rules without access to
#' expert-scored recordings: its thresholds and the amplitude measure are untested
#' defaults and its agreement with human scoring has not been measured. An
#' unplugged or saturated sensor reads as an apnea, so check the airflow channel
#' first.
#'
#' @details
#' Airflow amplitude is the root-mean-square of the demeaned signal in windows of
#' `window_s` seconds every `step_s` seconds. The pre-event baseline is the
#' `baseline_quantile` quantile of that amplitude over the `baseline_s` seconds
#' before each window (the upper quartile stands in for the AASM "stable breathing"
#' level, so frequent events do not drag the baseline down). A window is flagged
#' when its amplitude is at least `hypopnea_threshold` below baseline; runs of
#' flagged windows, joined across gaps up to `merge_gap_s`, that last at least
#' `min_duration_s` are events. An event is an apnea when at least `apnea_share` of
#' its windows reach the `apnea_threshold` drop (the AASM wording is "at least 90%
#' of the event"; the share is lower because the amplitude windows smooth the
#' edges), otherwise a hypopnea candidate. Event boundaries are the centres of the
#' first and last flagged window, accurate to about `step_s`.
#'
#' **Hypopnea rule.** With `"aasm_recommended"` (AASM rule 1A) a hypopnea needs a
#' desaturation of at least 3 percentage points or an arousal; with
#' `"aasm_acceptable"` (rule 1B) it needs a desaturation of at least 4 points and
#' arousals are not used. `desaturation_threshold` overrides the 3 or 4. The
#' desaturation is the pre-event SpO2 baseline (the 90th percentile of valid SpO2 in
#' the `baseline_s` before the event) minus the lowest valid SpO2 from the event
#' start to `desaturation_lag_s` after its end. An arousal is associated when it
#' starts from the event start to `arousal_window_s` after its end. Without an SpO2
#' channel and without arousals no hypopnea can be confirmed, and none is scored.
#'
#' **Apnea type.** With an effort channel, the effort amplitude is compared with
#' its baseline in the same way: a window with at least 80% reduction is absent.
#' An apnea with effort absent in its first third and present in its last third is
#' mixed; one with effort absent in at least `apnea_share` of its windows is
#' central; otherwise it is obstructive. Without an effort channel the type is `NA`.
#'
#' If `staging` is given, events that start in a wake or unscored epoch are
#' dropped and each event gets its stage. Not implemented: the flow-limitation and
#' snoring criteria for central hypopneas, and respiratory effort-related arousals.
#' The rules follow the AASM Manual for the Scoring of Sleep and Associated Events
#' (version 3, 2023; checked against the published 2012 to 2014 rules).
#'
#' @param psg An `mrpheus_psg` object from [mrpheus::prepare_psg()].
#' @param airflow_channel Character. Airflow channel label (e.g. nasal pressure
#'   or thermistor). If `NULL` (default), the first non-bad AIRFLOW channel is
#'   used, or failing that the first non-bad RESP channel. An SPO2 or EFFORT
#'   channel is never chosen automatically.
#' @param spo2_channel Character or `NULL`. SpO2 channel label. If `NULL`
#'   (default), the first non-bad SPO2 channel, if there is one.
#' @param min_duration_s Numeric. Minimum event duration in seconds. Default `10`.
#' @param apnea_threshold Numeric. Fractional reduction required for apnea
#'   classification. Default `0.90`.
#' @param hypopnea_threshold Numeric. Fractional reduction required for
#'   hypopnea classification. Default `0.30`.
#' @param desaturation_threshold Numeric or `NULL`. SpO2 drop (percentage points)
#'   required to confirm a hypopnea. If `NULL` (default), 3 for the recommended
#'   rule and 4 for the acceptable rule.
#' @param effort_channel Character or `NULL`. Respiratory effort channel label. If
#'   `NULL` (default), the first non-bad EFFORT channel, if there is one.
#' @param arousals Output of [mrpheus::detect_arousals()] (the list or its
#'   `events` table) or `NULL`. Used by the recommended hypopnea rule.
#' @param staging Tibble from [mrpheus::stage_epochs()] or `NULL`.
#' @param hypopnea_rule Character. `"aasm_recommended"` (default) or
#'   `"aasm_acceptable"`.
#' @param window_s,step_s Numeric. Amplitude window and step in seconds. Defaults
#'   `4` and `1`.
#' @param baseline_s Numeric. Baseline length in seconds. Default `120`.
#' @param baseline_quantile Numeric. Quantile of the amplitude used as baseline.
#'   Default `0.75`.
#' @param apnea_share Numeric. Share of an event's windows that must reach
#'   `apnea_threshold` for it to be an apnea. Default `0.6`.
#' @param merge_gap_s Numeric. Flagged runs closer than this are joined. Default `2`.
#' @param arousal_window_s Numeric. Seconds after the event end in which an arousal
#'   still counts as associated. Default `3`.
#' @param desaturation_lag_s Numeric. Seconds after the event end searched for the
#'   SpO2 nadir. Default `30`.
#' @param spo2_range Numeric vector of length 2. Valid SpO2 range in percent;
#'   samples outside it are dropouts. Default `c(50, 100)`.
#'
#' @return A list with:
#' \describe{
#'   \item{events}{Tibble. One row per event: `epoch`, `start_s`, `end_s`,
#'     `duration_s`, `type` (`"apnea"` / `"hypopnea"`), `subtype` (`"obstructive"`,
#'     `"central"`, `"mixed"` or `NA`), `desaturation` (percentage points, `NA`
#'     without SpO2), `arousal` (logical) and `stage` (`NA` without `staging`).}
#'   \item{summary}{Tibble. `n_apneas`, `n_hypopneas`, `n_events`, `n_obstructive`,
#'     `n_central`, `n_mixed`.}
#' }
#' The hypopnea rule used is attached as the attribute `"hypopnea_rule"`.
#'
#' @seealso [mrpheus::compute_ahi()], [mrpheus::summarise_ahi()],
#'   [mrpheus::compute_odi()], [mrpheus::detect_arousals()]
#'
#' @export
detect_apneas <- function(psg,
                          airflow_channel        = NULL,
                          spo2_channel           = NULL,
                          min_duration_s         = 10,
                          apnea_threshold        = 0.90,
                          hypopnea_threshold     = 0.30,
                          desaturation_threshold = NULL,
                          effort_channel         = NULL,
                          arousals               = NULL,
                          staging                = NULL,
                          hypopnea_rule          = c("aasm_recommended", "aasm_acceptable"),
                          window_s               = 4,
                          step_s                 = 1,
                          baseline_s             = 120,
                          baseline_quantile      = 0.75,
                          apnea_share            = 0.6,
                          merge_gap_s            = 2,
                          arousal_window_s       = 3,
                          desaturation_lag_s     = 30,
                          spo2_range             = c(50, 100)) {
  stopifnot(inherits(psg, "mrpheus_psg"))
  hypopnea_rule <- match.arg(hypopnea_rule)
  cm <- psg$channel_map
  n_epochs <- length(psg$epochs)
  epoch_s  <- psg$epoch_s

  airflow_channel <- airflow_channel %||% .default_airflow_channel(cm)
  if (is.na(airflow_channel)) {
    cli::cli_abort("No AIRFLOW or RESP channel available. Check `prepare_psg()` channel map.")
  }
  pick <- function(type) cm$label[cm$type == type & !cm$bad][1]
  spo2_channel   <- spo2_channel   %||% pick("SPO2")
  effort_channel <- effort_channel %||% pick("EFFORT")
  has_spo2   <- !is.na(spo2_channel)
  has_effort <- !is.na(effort_channel)
  if (is.null(desaturation_threshold)) {
    desaturation_threshold <- if (hypopnea_rule == "aasm_recommended") 3 else 4
  }
  use_arousals <- hypopnea_rule == "aasm_recommended"

  stage <- NULL
  if (!is.null(staging)) {
    stage <- .check_staging(staging, n_epochs)
  }
  arousal_start <- .arousal_starts(arousals)

  # airflow amplitude relative to its baseline
  flow <- .psg_signal(psg, airflow_channel)
  sr_f <- cm$sample_rate[cm$label == airflow_channel]
  rd   <- .amplitude_reduction(flow, sr_f, window_s, step_s, baseline_s, baseline_quantile)
  red  <- rd$reduction
  ctr  <- rd$centre
  runs <- .join_runs(.true_runs(!is.na(red) & red >= hypopnea_threshold),
                     floor(merge_gap_s / step_s + 1e-9))
  start <- ctr[runs$first]; end <- ctr[runs$last]
  keep  <- (end - start) >= min_duration_s
  runs$first <- runs$first[keep]; runs$last <- runs$last[keep]
  start <- start[keep]; end <- end[keep]
  n_ev <- length(start)

  epoch_at <- function(t) pmin(pmax(floor(t / epoch_s) + 1L, 1L), n_epochs)
  type <- character(n_ev)
  for (i in seq_len(n_ev)) {
    share <- mean(red[runs$first[i]:runs$last[i]] >= apnea_threshold, na.rm = TRUE)
    type[i] <- if (!is.na(share) && share >= apnea_share) "apnea" else "hypopnea"
  }

  # desaturation and arousal association
  desat <- rep(NA_real_, n_ev)
  if (has_spo2 && n_ev) {
    x <- .psg_signal(psg, spo2_channel)
    x[!(x >= spo2_range[1L] & x <= spo2_range[2L])] <- NA_real_
    sr_s <- cm$sample_rate[cm$label == spo2_channel]
    desat <- vapply(seq_len(n_ev), function(i) {
      .event_desaturation(x, sr_s, start[i], end[i], baseline_s, desaturation_lag_s)
    }, numeric(1))
  }
  arousal <- vapply(seq_len(n_ev), function(i) {
    any(arousal_start >= start[i] & arousal_start <= end[i] + arousal_window_s)
  }, logical(1))

  confirmed <- if (hypopnea_rule == "aasm_recommended") {
    (!is.na(desat) & desat >= desaturation_threshold) | (use_arousals & arousal)
  } else {
    !is.na(desat) & desat >= desaturation_threshold
  }
  if (!has_spo2 && is.null(arousals) && any(type == "hypopnea")) {
    cli::cli_alert_warning("No SpO2 channel and no arousals: hypopneas cannot be confirmed and are not scored.")
  }
  keep <- type == "apnea" | confirmed

  # apnea type from the effort channel
  subtype <- rep(NA_character_, n_ev)
  if (has_effort && any(type == "apnea" & keep)) {
    eff <- .psg_signal(psg, effort_channel)
    sr_e <- cm$sample_rate[cm$label == effort_channel]
    er <- .amplitude_reduction(eff, sr_e, window_s, step_s, baseline_s, baseline_quantile)
    for (i in which(type == "apnea" & keep)) {
      w <- which(er$centre >= start[i] & er$centre <= end[i])
      subtype[i] <- .apnea_subtype(er$reduction[w], apnea_share)
    }
  }

  # sleep only, when the stages are known
  ev_stage <- if (!is.null(stage)) stage[epoch_at(start)] else rep(NA_character_, n_ev)
  if (!is.null(stage)) keep <- keep & !is.na(ev_stage) & ev_stage != "W"

  events <- tibble::tibble(
    epoch        = as.integer(epoch_at(start))[keep],
    start_s      = as.numeric(start)[keep],
    end_s        = as.numeric(end)[keep],
    duration_s   = as.numeric(end - start)[keep],
    type         = type[keep],
    subtype      = subtype[keep],
    desaturation = desat[keep],
    arousal      = arousal[keep],
    stage        = ev_stage[keep]
  )
  summary <- tibble::tibble(
    n_apneas      = sum(events$type == "apnea"),
    n_hypopneas   = sum(events$type == "hypopnea"),
    n_events      = nrow(events),
    n_obstructive = sum(events$subtype %in% "obstructive"),
    n_central     = sum(events$subtype %in% "central"),
    n_mixed       = sum(events$subtype %in% "mixed")
  )

  rlang::inform(
    "`detect_apneas()` is experimental: its agreement with expert scoring has not been measured.",
    .frequency = "once", .frequency_id = "mrpheus_detect_apneas_unvalidated"
  )
  cli::cli_alert_success(
    "Detected {summary$n_apneas} apnea{?s} and {summary$n_hypopneas} hypopnea{?s} ({hypopnea_rule} rule)."
  )
  structure(list(events = events, summary = summary), hypopnea_rule = hypopnea_rule)
}

# Airflow (or effort) amplitude as a reduction from its causal baseline, per window.
.amplitude_reduction <- function(x, sr, window_s, step_s, baseline_s, quantile) {
  env  <- .window_apply(x, sr, window_s, step_s, function(M) sqrt(colMeans(M^2)))
  base <- .causal_quantile(env, as.integer(round(baseline_s / step_s)), quantile)
  list(
    reduction = 1 - env / pmax(base, 1e-12),
    centre    = (seq_along(env) - 1L) * step_s + window_s / 2
  )
}

# Quantile `p` of the n values before each position (the first positions use the first n).
.causal_quantile <- function(x, n, p) {
  N   <- length(x)
  out <- rep(NA_real_, N)
  n   <- max(1L, as.integer(n))
  for (i in seq_len(N)) {
    lo <- max(1L, i - n); hi <- i - 1L
    if (hi < lo) { lo <- 1L; hi <- min(N, n) }
    v <- x[lo:hi]; v <- v[!is.na(v)]
    if (length(v)) out[i] <- stats::quantile(v, p, names = FALSE, type = 7)
  }
  out
}

# Join runs of TRUE (from .true_runs()) separated by at most `gap` windows.
.join_runs <- function(runs, gap) {
  n <- length(runs$first)
  if (n < 2L) return(runs)
  first <- integer(0); last <- integer(0)
  f <- runs$first[1L]; l <- runs$last[1L]
  for (k in 2:n) {
    if (runs$first[k] - l - 1L <= gap) {
      l <- runs$last[k]
    } else {
      first <- c(first, f); last <- c(last, l)
      f <- runs$first[k]; l <- runs$last[k]
    }
  }
  list(first = c(first, f), last = c(last, l))
}

# Pre-event baseline SpO2 minus the lowest SpO2 from the event start to `lag` s after its end.
.event_desaturation <- function(x, sr, start, end, baseline_s, lag) {
  n  <- length(x)
  b0 <- max(1L, floor((start - baseline_s) * sr) + 1L)
  b1 <- max(1L, floor(start * sr))
  n0 <- min(n, floor(start * sr) + 1L)
  n1 <- min(n, ceiling((end + lag) * sr))
  if (b1 < b0 || n1 < n0) return(NA_real_)
  base <- x[b0:b1]; base <- base[!is.na(base)]
  nad  <- x[n0:n1]; nad  <- nad[!is.na(nad)]
  if (!length(base) || !length(nad)) return(NA_real_)
  max(0, stats::quantile(base, 0.9, names = FALSE) - min(nad))
}

# Obstructive, central or mixed, from the effort reduction in the windows of an apnea.
.apnea_subtype <- function(red, share = 0.6) {
  red <- red[!is.na(red)]
  if (length(red) < 3L) return(NA_character_)
  absent <- red >= 0.8
  k <- length(absent)
  third <- max(1L, k %/% 3L)
  first_absent <- mean(absent[seq_len(third)]) >= 0.5
  last_absent  <- mean(absent[(k - third + 1L):k]) >= 0.5
  if (first_absent && !last_absent) "mixed"
  else if (mean(absent) >= share) "central"
  else "obstructive"
}

# One stage per epoch from a staging tibble, checked against the number of epochs.
.check_staging <- function(staging, n_epochs) {
  if (!is.data.frame(staging) || !all(c("epoch", "stage") %in% names(staging))) {
    cli::cli_abort("{.arg staging} must be the tibble from {.fn stage_epochs}, with columns {.field epoch} and {.field stage}.")
  }
  if (nrow(staging) != n_epochs) {
    cli::cli_abort("{.arg staging} has {nrow(staging)} row{?s} but the recording has {n_epochs} epoch{?s}.")
  }
  as.character(staging$stage[match(seq_len(n_epochs), staging$epoch)])
}

# The events table from a detector's output (the list, or the table itself); stops with a clear
# message for anything else.
.events_table <- function(x, arg, from) {
  ev <- if (is.data.frame(x)) x else if (is.list(x)) x$events else NULL
  if (!is.data.frame(ev)) {
    cli::cli_abort("{.arg {arg}} must be the output of {.fn {from}} or its events table.")
  }
  ev
}

# Start times of arousals from detect_arousals() output (list or events table) or NULL.
.arousal_starts <- function(arousals) {
  if (is.null(arousals)) return(numeric(0))
  ev <- .events_table(arousals, "arousals", "detect_arousals")
  if (!"start_s" %in% names(ev)) {
    cli::cli_abort("{.arg arousals} must be the output of {.fn detect_arousals} or its events table.")
  }
  as.numeric(ev$start_s)
}

# The airflow channel detect_apneas() uses when none is given: the first non-bad
# AIRFLOW channel, else the first non-bad RESP channel, else NA. SPO2 and EFFORT
# channels are never chosen.
.default_airflow_channel <- function(channel_map) {
  for (type in c("AIRFLOW", "RESP")) {
    lbl <- channel_map$label[channel_map$type == type & !channel_map$bad][1]
    if (!is.na(lbl)) return(lbl)
  }
  NA_character_
}

#' Compute Apnea-Hypopnea Index (AHI)
#'
#' Calculates the AHI from respiratory event data and total sleep time.
#'
#' @param events Output of [mrpheus::detect_apneas()]. Only events whose `type`
#'   is `"apnea"` or `"hypopnea"` are counted; if the events table has no `type`
#'   column, every row is.
#' @param tst_hours Numeric. Total sleep time in hours.
#'
#' @return Numeric scalar. AHI (apneas and hypopneas per hour).
#'
#' @export
compute_ahi <- function(events, tst_hours) {
  stopifnot(is.list(events), "events" %in% names(events))
  ev <- events$events
  n  <- if ("type" %in% names(ev)) sum(ev$type %in% c("apnea", "hypopnea")) else nrow(ev)
  n / tst_hours
}

#' AHI by sleep stage and body position
#'
#' Apnea-hypopnea index (apneas and hypopneas per hour) for all sleep, for NREM and
#' REM, and, when a body position channel is given, for each position.
#'
#' The hours in each group come from the staging (sleep epochs only; wake and
#' unscored epochs count in none) and, for positions, from the most frequent
#' position value in each sleep epoch. Events are assigned to a stage by their
#' epoch and to a position by the epoch they start in. `position_codes` defaults to
#' the SHHS coding (0 right, 1 left, 2 supine, 3 prone); other datasets code position
#' differently, so check yours. Groups with no sleep time have `NA`.
#'
#' @param events Output of [mrpheus::detect_apneas()] (the list or its events
#'   table). Only events of type `"apnea"` or `"hypopnea"` are counted.
#' @param staging Tibble from [mrpheus::stage_epochs()], one row per epoch.
#' @param psg An `mrpheus_psg` object. Needed for `position_channel` and for the
#'   epoch length; otherwise `epoch_s` is used.
#' @param position_channel Character or `NULL`. Body position channel label.
#' @param position_codes Named numeric vector. Values of the position channel for
#'   `right`, `left`, `supine` and `prone`. Default `c(right = 0, left = 1, supine =
#'   2, prone = 3)`.
#' @param epoch_s Numeric. Epoch length in seconds when `psg` is not given.
#'   Default `30`.
#'
#' @return A tibble with `group` (`"all"`, `"NREM"`, `"REM"` and, with a position
#'   channel, `"supine"`, `"non_supine"`, `"left"`, `"right"`, `"prone"`),
#'   `n_events`, `hours` and `ahi`.
#'
#' @seealso [mrpheus::detect_apneas()], [mrpheus::compute_ahi()]
#'
#' @export
summarise_ahi <- function(events,
                          staging,
                          psg              = NULL,
                          position_channel = NULL,
                          position_codes   = c(right = 0, left = 1, supine = 2, prone = 3),
                          epoch_s          = 30) {
  ev <- .events_table(events, "events", "detect_apneas")
  if (!all(c("epoch", "type") %in% names(ev))) {
    cli::cli_abort("{.arg events} must be the output of {.fn detect_apneas} or its events table.")
  }
  if (!is.data.frame(staging) || !all(c("epoch", "stage") %in% names(staging))) {
    cli::cli_abort("{.arg staging} must be the tibble from {.fn stage_epochs}.")
  }
  if (!is.null(psg)) epoch_s <- psg$epoch_s
  n <- nrow(staging)
  stage <- as.character(staging$stage[order(staging$epoch)])
  sleep <- !is.na(stage) & stage != "W"
  ev <- ev[ev$type %in% c("apnea", "hypopnea") & ev$epoch >= 1L & ev$epoch <= n, , drop = FALSE]

  group_row <- function(name, epoch_mask) {
    hours <- sum(epoch_mask) * epoch_s / 3600
    k <- sum(epoch_mask[ev$epoch])
    tibble::tibble(group = name, n_events = as.integer(k), hours = hours,
                   ahi = if (hours > 0) k / hours else NA_real_)
  }
  rows <- list(
    group_row("all",  sleep),
    group_row("NREM", stage %in% c("N1", "N2", "N3")),
    group_row("REM",  stage %in% "REM")
  )

  if (!is.null(position_channel)) {
    if (is.null(psg) || !position_channel %in% psg$channel_map$label) {
      cli::cli_abort("{.arg position_channel} needs {.arg psg} to hold the channel {.val {position_channel}}.")
    }
    pos <- vapply(psg$epochs, function(e) {
      v <- round(e[[position_channel]]); v <- v[!is.na(v)]
      if (!length(v)) return(NA_real_)
      as.numeric(names(which.max(table(v))))
    }, numeric(1))
    if (length(pos) != n) cli::cli_abort("{.arg staging} and {.arg psg} have different numbers of epochs.")
    code <- function(nm) position_codes[[nm]]
    rows <- c(rows, list(
      group_row("supine",     sleep & pos %in% code("supine")),
      group_row("non_supine", sleep & !is.na(pos) & !(pos %in% code("supine"))),
      group_row("left",       sleep & pos %in% code("left")),
      group_row("right",      sleep & pos %in% code("right")),
      group_row("prone",      sleep & pos %in% code("prone"))
    ))
  }
  do.call(rbind, rows)
}

#' Compute Oxygen Desaturation Index (ODI)
#'
#' Calculates the ODI, the number of desaturations of at least `threshold`
#' percentage points per hour of sleep, from the SpO2 signal.
#'
#' **Experimental.** The AASM manual does not define the ODI, so the definition
#' here is the common clinical one, and its agreement with other scorers has not
#' been measured. The SpO2 samples outside `range` are dropouts, as in
#' [mrpheus::compute_spo2()]; the signal is reduced to one value per second (the
#' median of the valid samples), the baseline is the 90th percentile of the valid
#' values over the `baseline_s` seconds before each second, and a desaturation is a
#' run of seconds at least `threshold` points below baseline, joined across gaps up
#' to `merge_gap_s`, that lasts between `min_duration_s` and `max_duration_s`
#' (longer runs are a change of baseline, not an event). With `staging`, only
#' desaturations that start in a sleep epoch are counted.
#'
#' @param psg An `mrpheus_psg` object from [mrpheus::prepare_psg()].
#' @param spo2_channel Character. SpO2 channel label.
#' @param tst_hours Numeric. Total sleep time in hours.
#' @param threshold Numeric. Desaturation threshold (percentage points).
#'   Default `3`.
#' @param staging Tibble from [mrpheus::stage_epochs()] or `NULL`.
#' @param range Numeric vector of length 2. Valid SpO2 range in percent.
#'   Default `c(50, 100)`.
#' @param baseline_s Numeric. Baseline length in seconds. Default `120`.
#' @param min_duration_s,max_duration_s Numeric. Duration limits in seconds.
#'   Defaults `10` and `180`.
#' @param merge_gap_s Numeric. Runs closer than this are joined. Default `3`.
#'
#' @return Numeric scalar. ODI (desaturations per hour). The desaturations are
#'   attached as the attribute `"events"`, a tibble with `start_s`, `end_s`,
#'   `duration_s`, `nadir` and `drop`.
#'
#' @seealso [mrpheus::compute_spo2()], [mrpheus::detect_apneas()]
#'
#' @export
compute_odi <- function(psg,
                        spo2_channel,
                        tst_hours,
                        threshold       = 3,
                        staging         = NULL,
                        range           = c(50, 100),
                        baseline_s      = 120,
                        min_duration_s  = 10,
                        max_duration_s  = 180,
                        merge_gap_s     = 3) {
  stopifnot(inherits(psg, "mrpheus_psg"))
  cm <- psg$channel_map
  n_epochs <- length(psg$epochs)
  stage <- if (!is.null(staging)) .check_staging(staging, n_epochs) else NULL
  sr <- cm$sample_rate[cm$label == spo2_channel]
  x  <- .psg_signal(psg, spo2_channel)
  x[!(x >= range[1L] & x <= range[2L])] <- NA_real_

  # one value per second: the median of the valid samples
  sec <- floor((seq_along(x) - 1L) / sr)
  x1  <- as.numeric(tapply(x, sec, function(v) if (all(is.na(v))) NA_real_ else stats::median(v, na.rm = TRUE)))
  base <- .causal_quantile(x1, baseline_s, 0.9)
  drop <- base - x1
  runs <- .join_runs(.true_runs(!is.na(drop) & drop >= threshold), floor(merge_gap_s))
  start <- runs$first - 1L                      # seconds
  end   <- runs$last                            # end of the last flagged second
  dur   <- end - start
  keep  <- dur >= min_duration_s & dur <= max_duration_s
  if (!is.null(stage) && length(start)) {
    ep <- pmin(pmax(floor(start / psg$epoch_s) + 1L, 1L), n_epochs)
    keep <- keep & !is.na(stage[ep]) & stage[ep] != "W"
  }
  idx <- which(keep)
  events <- tibble::tibble(
    start_s    = as.numeric(start[idx]),
    end_s      = as.numeric(end[idx]),
    duration_s = as.numeric(dur[idx]),
    nadir      = vapply(idx, function(i) min(x1[runs$first[i]:runs$last[i]], na.rm = TRUE), numeric(1)),
    drop       = vapply(idx, function(i) max(drop[runs$first[i]:runs$last[i]], na.rm = TRUE), numeric(1))
  )
  rlang::inform(
    "`compute_odi()` is experimental: the definition is the common clinical one and has not been compared with other scorers.",
    .frequency = "once", .frequency_id = "mrpheus_compute_odi_unvalidated"
  )
  structure(nrow(events) / tst_hours, events = events)
}

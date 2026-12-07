#' Detect leg movements and periodic limb movements in sleep
#'
#' Detects leg movements (LMs) on the tibialis anterior EMG and scores the periodic
#' ones, following the AASM rules: an LM starts when the EMG rises at least 8 uV above
#' its resting level, ends when it has been less than 2 uV above rest for at least
#' 0.5 s, and lasts 0.5 to 10 s; a periodic series is at least four LMs in a row with
#' 5 to 90 s between their onsets.
#'
#' **Experimental.** The detector approximates the rules without access to
#' expert-scored recordings: the EMG amplitude measure and its resting baseline are
#' untested choices and its agreement with human scoring has not been measured. The
#' channel must be in microvolts and, ideally, band-passed (10 to 100 Hz) beforehand.
#'
#' @details
#' EMG amplitude is the root-mean-square of the demeaned signal in windows of
#' `window_s` seconds every `window_s / 2` seconds. The resting level is the running
#' median of that amplitude over `baseline_s` seconds, so movements shorter than half
#' that length do not move it. The processing, per leg and then across legs, is:
#'
#' 1. a movement is a stretch where the amplitude is at least `lm_end_uv` above
#'    rest, with breaks shorter than `lm_end_min_s` ignored, that contains at least one
#'    window `lm_onset_uv` above rest; it starts at the first such window;
#' 2. movements shorter than `min_lm_s` or longer than `max_lm_s` are dropped;
#' 3. movements in different legs that start less than `bilateral_gap_s` apart are one
#'    movement (leg `"both"`);
#' 4. movements from `resp_exclusion_s` before to `resp_exclusion_s` after a
#'    respiratory event (from [mrpheus::detect_apneas()]) are dropped;
#' 5. if `staging` is given, movements that start in a wake or unscored epoch are
#'    dropped;
#' 6. a run of at least `min_series` movements, each starting `min_interval_s` to
#'    `max_interval_s` after the one before, is a periodic series, and its movements
#'    are periodic limb movements (PLMs). A movement outside that interval starts a
#'    new run.
#'
#' A movement is associated with an arousal when an arousal (from
#' [mrpheus::detect_arousals()]) overlaps it or starts or ends within `arousal_gap_s` of
#' it. Indices are per hour of sleep and need `staging`; without it they are `NA`.
#'
#' @param psg An `mrpheus_psg` object from [mrpheus::prepare_psg()].
#' @param leg_channels Character vector or `NULL`. Leg EMG channel labels. If `NULL`
#'   (default), every non-bad LEG_EMG channel.
#' @param staging Tibble from [mrpheus::stage_epochs()] or `NULL`.
#' @param respiratory_events Output of [mrpheus::detect_apneas()] (the list or its
#'   events table) or `NULL`.
#' @param arousals Output of [mrpheus::detect_arousals()] (the list or its events
#'   table) or `NULL`.
#' @param lm_onset_uv,lm_end_uv Numeric. EMG rise above rest (uV) that starts a
#'   movement and that ends it. Defaults `8` and `2`.
#' @param lm_end_min_s Numeric. Time below `lm_end_uv` that ends a movement. Default
#'   `0.5`.
#' @param min_lm_s,max_lm_s Numeric. Movement duration limits. Defaults `0.5` and
#'   `10`.
#' @param bilateral_gap_s Numeric. Movements in two legs closer than this are one.
#'   Default `5`.
#' @param min_interval_s,max_interval_s Numeric. Interval between the onsets of
#'   consecutive movements in a series. Defaults `5` and `90`.
#' @param min_series Integer. Movements needed for a series. Default `4`.
#' @param resp_exclusion_s Numeric. Margin around respiratory events. Default `0.5`.
#' @param arousal_gap_s Numeric. Maximum gap for an associated arousal. Default `0.5`.
#' @param window_s Numeric. EMG amplitude window in seconds. Default `0.2`.
#' @param baseline_s Numeric. Length of the resting-level running median in seconds.
#'   Default `60`.
#'
#' @return A list with:
#' \describe{
#'   \item{events}{Tibble. One row per leg movement: `epoch`, `start_s`, `end_s`,
#'     `duration_s`, `leg` (channel label, or `"both"`), `plm` (logical), `series`
#'     (series number or `NA`), `arousal` (logical) and `stage` (`NA` without
#'     `staging`).}
#'   \item{summary}{Tibble with one row: `n_lm`, `n_plm`, `n_series`, `sleep_hours`,
#'     `lm_index`, `plm_index` and `plm_arousal_index` (per hour of sleep).}
#' }
#'
#' @seealso [mrpheus::detect_apneas()], [mrpheus::detect_arousals()]
#'
#' @export
detect_plms <- function(psg,
                        leg_channels       = NULL,
                        staging            = NULL,
                        respiratory_events = NULL,
                        arousals           = NULL,
                        lm_onset_uv        = 8,
                        lm_end_uv          = 2,
                        lm_end_min_s       = 0.5,
                        min_lm_s           = 0.5,
                        max_lm_s           = 10,
                        bilateral_gap_s    = 5,
                        min_interval_s     = 5,
                        max_interval_s     = 90,
                        min_series         = 4L,
                        resp_exclusion_s   = 0.5,
                        arousal_gap_s      = 0.5,
                        window_s           = 0.2,
                        baseline_s         = 60) {
  stopifnot(inherits(psg, "mrpheus_psg"))
  cm <- psg$channel_map
  n_epochs <- length(psg$epochs)
  epoch_s  <- psg$epoch_s
  leg_channels <- leg_channels %||% cm$label[cm$type == "LEG_EMG" & !cm$bad]
  if (!length(leg_channels)) {
    cli::cli_abort("No LEG_EMG channel available. Check the `prepare_psg()` channel map.")
  }
  missing <- setdiff(leg_channels, cm$label)
  if (length(missing)) {
    cli::cli_abort("Channel{?s} {.val {missing}} {?is/are} not in the channel map of this recording.")
  }
  stage <- if (!is.null(staging)) .check_staging(staging, n_epochs) else NULL

  # leg movements, leg by leg
  per_leg <- lapply(leg_channels, function(ch) {
    sr <- cm$sample_rate[cm$label == ch]
    lm <- .leg_movements(.psg_signal(psg, ch), sr, window_s, baseline_s, lm_onset_uv,
                         lm_end_uv, lm_end_min_s, min_lm_s, max_lm_s)
    if (nrow(lm)) lm$leg <- ch
    lm
  })
  lm <- do.call(rbind, per_leg)
  if (is.null(lm) || !nrow(lm)) {
    lm <- tibble::tibble(start_s = numeric(), end_s = numeric(), leg = character())
  }
  lm <- lm[order(lm$start_s), , drop = FALSE]

  # movements in two legs that start close together are one movement
  if (nrow(lm) > 1L) {
    keep <- rep(TRUE, nrow(lm))
    for (i in 2:nrow(lm)) {
      j <- max(which(keep[seq_len(i - 1L)]))
      if (keep[i] && lm$leg[i] != lm$leg[j] && lm$leg[j] != "both" &&
          lm$start_s[i] - lm$start_s[j] < bilateral_gap_s) {
        lm$end_s[j] <- max(lm$end_s[j], lm$end_s[i])
        lm$leg[j]   <- "both"
        keep[i]     <- FALSE
      }
    }
    lm <- lm[keep, , drop = FALSE]
  }

  # not scored near respiratory events, and in sleep only
  resp <- if (is.null(respiratory_events)) NULL else if (is.data.frame(respiratory_events)) respiratory_events else respiratory_events$events
  if (!is.null(resp) && nrow(resp) && nrow(lm)) {
    near <- vapply(seq_len(nrow(lm)), function(i) {
      any(lm$start_s[i] <= resp$end_s + resp_exclusion_s & lm$end_s[i] >= resp$start_s - resp_exclusion_s)
    }, logical(1))
    lm <- lm[!near, , drop = FALSE]
  }
  epoch_at <- function(t) pmin(pmax(floor(t / epoch_s) + 1L, 1L), n_epochs)
  ev_stage <- if (!is.null(stage) && nrow(lm)) stage[epoch_at(lm$start_s)] else rep(NA_character_, nrow(lm))
  if (!is.null(stage) && nrow(lm)) {
    ok <- !is.na(ev_stage) & ev_stage != "W"
    lm <- lm[ok, , drop = FALSE]; ev_stage <- ev_stage[ok]
  }

  # periodic series
  series <- rep(NA_integer_, nrow(lm))
  if (nrow(lm) >= min_series) {
    id <- 0L; run <- 1L
    chains <- list(); cur <- 1L
    for (i in seq_len(nrow(lm))[-1L]) {
      gap <- lm$start_s[i] - lm$start_s[i - 1L]
      if (gap >= min_interval_s && gap <= max_interval_s) {
        cur <- c(cur, i)
      } else {
        chains[[length(chains) + 1L]] <- cur
        cur <- i
      }
    }
    chains[[length(chains) + 1L]] <- cur
    for (ch in chains) {
      if (length(ch) >= min_series) { id <- id + 1L; series[ch] <- id }
    }
  }

  ar_ev <- if (is.null(arousals)) NULL else if (is.data.frame(arousals)) arousals else arousals$events
  has_ar <- !is.null(ar_ev) && nrow(ar_ev) > 0L
  arousal <- if (nrow(lm) && has_ar) {
    vapply(seq_len(nrow(lm)), function(i) {
      any(ar_ev$start_s <= lm$end_s[i] + arousal_gap_s & ar_ev$end_s >= lm$start_s[i] - arousal_gap_s)
    }, logical(1))
  } else {
    rep(FALSE, nrow(lm))
  }

  events <- tibble::tibble(
    epoch      = if (nrow(lm)) as.integer(epoch_at(lm$start_s)) else integer(0),
    start_s    = as.numeric(lm$start_s),
    end_s      = as.numeric(lm$end_s),
    duration_s = as.numeric(lm$end_s - lm$start_s),
    leg        = as.character(lm$leg),
    plm        = !is.na(series),
    series     = series,
    arousal    = arousal,
    stage      = ev_stage
  )

  sleep_hours <- if (is.null(stage)) NA_real_ else sum(!is.na(stage) & stage != "W") * epoch_s / 3600
  idx <- function(n) if (!is.na(sleep_hours) && sleep_hours > 0) n / sleep_hours else NA_real_
  summary <- tibble::tibble(
    n_lm        = nrow(events),
    n_plm       = sum(events$plm),
    n_series    = length(unique(stats::na.omit(events$series))),
    sleep_hours = sleep_hours,
    lm_index    = idx(nrow(events)),
    plm_index   = idx(sum(events$plm)),
    plm_arousal_index = idx(sum(events$plm & events$arousal))
  )
  if (is.null(stage)) {
    cli::cli_alert_info("No staging given: movements in wake are not excluded and the indices are NA.")
  }
  rlang::inform(
    "`detect_plms()` is experimental: its agreement with expert scoring has not been measured.",
    .frequency = "once", .frequency_id = "mrpheus_detect_plms_unvalidated"
  )
  cli::cli_alert_success("Detected {summary$n_lm} leg movement{?s}, {summary$n_plm} periodic.")
  list(events = events, summary = summary)
}

# Leg movements on one EMG channel: start and end times in seconds.
.leg_movements <- function(x, sr, window_s, baseline_s, onset_uv, end_uv, end_min_s,
                           min_lm_s, max_lm_s) {
  empty <- tibble::tibble(start_s = numeric(), end_s = numeric())
  hop <- window_s / 2
  amp <- .window_apply(x, sr, window_s, hop, function(M) sqrt(colMeans(M^2)))
  if (length(amp) < 3L) return(empty)
  inc <- amp - .running_median(amp, baseline_s / hop)
  inc[is.na(amp)] <- NA_real_
  active <- !is.na(inc) & inc >= end_uv
  runs <- .join_runs(.true_runs(active), floor(end_min_s / hop + 1e-9) - 1L)
  if (!length(runs$first)) return(empty)
  start <- numeric(0); end <- numeric(0)
  for (k in seq_along(runs$first)) {
    w <- runs$first[k]:runs$last[k]
    hi <- w[inc[w] >= onset_uv]
    if (!length(hi)) next
    start <- c(start, (hi[1L] - 1L) * hop)                 # start of the first window above onset
    end   <- c(end, (runs$last[k] - 1L) * hop + window_s)  # end of the last active window
  }
  dur <- end - start
  keep <- dur >= min_lm_s & dur <= max_lm_s
  tibble::tibble(start_s = start[keep], end_s = end[keep])
}

# Centred running median over about `k` values; missing values take the overall median.
.running_median <- function(x, k) {
  y <- x
  y[is.na(y)] <- stats::median(x, na.rm = TRUE)
  if (is.na(y[1L])) return(rep(NA_real_, length(x)))
  k <- as.integer(k); if (k %% 2L == 0L) k <- k + 1L
  k <- min(k, if (length(y) %% 2L == 1L) length(y) else length(y) - 1L)
  if (k < 3L) return(y)
  stats::runmed(y, k, endrule = "median")
}

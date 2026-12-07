#' Detect EEG arousals
#'
#' Detects arousals on the continuous EEG signal, following the AASM rule: an
#' abrupt shift of EEG frequency, including alpha, theta and/or frequencies above
#' 16 Hz but not spindles, lasting at least 3 s, with at least 10 s of stable sleep
#' before it. In REM sleep an arousal also needs a concurrent increase of
#' submental EMG lasting at least 1 s.
#'
#' **Experimental.** The detector is an approximation of the rule, written without
#' access to expert-scored recordings: its thresholds are untested defaults and its
#' agreement with human scoring has not been measured. Treat the output as a
#' screening tool until it has been validated.
#'
#' @details
#' The EEG is cut into overlapping windows of `window_s` seconds (hop `window_s / 2`).
#' In each window the power in `fast_bands` is computed with a Hann-tapered FFT; the
#' default bands, 8 to 11 Hz and 16 to 30 Hz, are alpha and beta and leave out the
#' spindle range (11 to 16 Hz). A window is flagged when that power is at least
#' `ratio_threshold` times its running median over `baseline_s` seconds. Runs of
#' flagged windows are turned into events, then:
#'
#' 1. runs separated by at most `merge_gap_s` are joined;
#' 2. runs shorter than `min_duration_s` are dropped, before any further joining, so
#'    that two bursts that are each too short are not scored together;
#' 3. events less than `preceding_sleep_s` apart are joined into one event, because
#'    a second arousal needs that much sleep between;
#' 4. an event is dropped if it starts in a wake or unscored epoch, if the
#'    `preceding_sleep_s` before it are not all in sleep epochs, or if it lasts longer
#'    than `max_duration_s`;
#' 5. an event that starts in REM is dropped unless the EMG channel rises: the
#'    root-mean-square amplitude must reach `emg_ratio_threshold` times its running
#'    median for at least `emg_min_s` seconds inside the event. Without an EMG
#'    channel, REM events are dropped when `rem_requires_emg` is `TRUE`.
#'
#' Event boundaries are found from overlapping windows, so they are accurate to
#' about one hop (`window_s / 2`): an event starts at the centre of its first flagged
#' window and ends at the centre of its last. The EMG increase is measured with windows
#' half as long as `emg_min_s` (at most `window_s`), so that a short burst is not
#' stretched to the minimum.
#'
#' Not implemented: the AASM v3 recommendation to score arousals immediately before
#' a transition to wake, and the exclusion of artefacts, K-complexes and delta
#' waves. The rules follow the AASM Manual for the Scoring of Sleep and Associated
#' Events (version 3, 2023; the arousal text was checked against version 2.1).
#'
#' @param psg An `mrpheus_psg` object from [mrpheus::prepare_psg()].
#' @param staging The tibble from [mrpheus::stage_epochs()] (or any tibble with
#'   `epoch` and `stage`, stages `W`, `N1`, `N2`, `N3`, `REM`, `NA`), one row per epoch.
#' @param eeg_channel Character or `NULL`. EEG channel label. If `NULL` (default), the
#'   first non-bad EEG channel is used.
#' @param emg_channel Character or `NULL`. Submental EMG channel label. If `NULL`
#'   (default), the first non-bad EMG channel is used, if there is one.
#' @param min_duration_s Numeric. Minimum arousal duration. Default `3`.
#' @param max_duration_s Numeric. Longer events are dropped, as awakenings. Default
#'   `15` (the limit of the 1992 ASDA definition).
#' @param preceding_sleep_s Numeric. Sleep needed before an arousal, and between two
#'   arousals. Default `10`.
#' @param ratio_threshold Numeric. Power, relative to the running median, at which a
#'   window is flagged. Default `2`.
#' @param window_s Numeric. Window length in seconds. Default `1`.
#' @param baseline_s Numeric. Length of the running median, in seconds. Default `60`.
#' @param fast_bands List of length-2 numeric vectors. Frequency bands (Hz) whose
#'   power marks an arousal. Default `list(c(8, 11), c(16, 30))`.
#' @param merge_gap_s Numeric. Flagged runs closer than this are joined. Default `1`.
#' @param rem_requires_emg Logical. Require an EMG increase for arousals in REM.
#'   Default `TRUE`.
#' @param emg_ratio_threshold Numeric. EMG amplitude, relative to its running median,
#'   that counts as an increase. Default `2`.
#' @param emg_min_s Numeric. Time the EMG increase must last inside the event.
#'   Default `1`.
#'
#' @return A list with:
#' \describe{
#'   \item{events}{Tibble. One row per arousal: `epoch` (of the start), `start_s`,
#'     `end_s`, `duration_s`, `stage` (at the start).}
#'   \item{summary}{Tibble with one row: `n_arousals`, `sleep_hours` (epochs staged
#'     N1, N2, N3 or REM) and `arousal_index` (arousals per hour of sleep).}
#'   \item{by_stage}{Tibble with `stage`, `n_arousals`, `sleep_hours` and
#'     `arousal_index` for N1, N2, N3 and REM.}
#' }
#'
#' @seealso [mrpheus::stage_epochs()], [mrpheus::compute_slow_oscillations()]
#'
#' @export
detect_arousals <- function(psg,
                            staging,
                            eeg_channel         = NULL,
                            emg_channel         = NULL,
                            min_duration_s      = 3,
                            max_duration_s      = 15,
                            preceding_sleep_s   = 10,
                            ratio_threshold     = 2,
                            window_s            = 1,
                            baseline_s          = 60,
                            fast_bands          = list(c(8, 11), c(16, 30)),
                            merge_gap_s         = 1,
                            rem_requires_emg    = TRUE,
                            emg_ratio_threshold = 2,
                            emg_min_s           = 1) {
  stopifnot(inherits(psg, "mrpheus_psg"))
  if (!is.data.frame(staging) || !all(c("epoch", "stage") %in% names(staging))) {
    cli::cli_abort("{.arg staging} must be the tibble from {.fn stage_epochs}, with columns {.field epoch} and {.field stage}.")
  }
  n_epochs <- length(psg$epochs)
  if (nrow(staging) != n_epochs) {
    cli::cli_abort("{.arg staging} has {nrow(staging)} row{?s} but the recording has {n_epochs} epoch{?s}.")
  }
  epoch_s <- psg$epoch_s
  stage   <- as.character(staging$stage[match(seq_len(n_epochs), staging$epoch)])
  asleep  <- !is.na(stage) & stage != "W"

  cm <- psg$channel_map
  pick <- function(type) cm$label[cm$type == type & !cm$bad][1]
  eeg_channel <- eeg_channel %||% pick("EEG")
  if (is.na(eeg_channel)) {
    cli::cli_abort("No EEG channel available. Check the `prepare_psg()` channel map.")
  }
  emg_channel <- emg_channel %||% pick("EMG")
  has_emg <- !is.na(emg_channel)

  sr <- cm$sample_rate[cm$label == eeg_channel]
  top <- max(unlist(fast_bands))
  if (length(sr) != 1L || !(top < sr / 2)) {
    cli::cli_abort("The EEG sampling rate ({sr} Hz) is too low for the arousal bands (up to {top} Hz).")
  }
  step_s <- window_s / 2

  # window features on the continuous signals
  sig   <- .psg_signal(psg, eeg_channel)
  power <- .window_apply(sig, sr, window_s, step_s, .band_power_fn(sr, window_s, fast_bands))
  ratio <- .rel_to_median(power, baseline_s / step_s)
  flag  <- !is.na(ratio) & ratio >= ratio_threshold

  # runs of flagged windows, joined across short gaps
  runs <- .true_runs(flag)
  if (length(runs$first)) {
    gap_win <- floor(merge_gap_s / step_s + 1e-9)
    keep_first <- runs$first[1L]; keep_last <- runs$last[1L]
    first <- integer(0); last <- integer(0)
    for (k in seq_along(runs$first)[-1L]) {
      if (runs$first[k] - keep_last - 1L <= gap_win) {
        keep_last <- runs$last[k]
      } else {
        first <- c(first, keep_first); last <- c(last, keep_last)
        keep_first <- runs$first[k]; keep_last <- runs$last[k]
      }
    }
    first <- c(first, keep_first); last <- c(last, keep_last)
  } else {
    first <- integer(0); last <- integer(0)
  }
  onset <- (first - 1L) * step_s + window_s / 2     # centres of the first and last flagged window
  end   <- (last  - 1L) * step_s + window_s / 2
  ok    <- (end - onset) >= min_duration_s
  onset <- onset[ok]; end <- end[ok]

  # a second arousal needs preceding_sleep_s of sleep between: closer events are one event
  if (length(onset) > 1L) {
    o <- onset[1L]; e <- end[1L]; on <- numeric(0); en <- numeric(0)
    for (k in seq_along(onset)[-1L]) {
      if (onset[k] - e < preceding_sleep_s) {
        e <- end[k]
      } else {
        on <- c(on, o); en <- c(en, e); o <- onset[k]; e <- end[k]
      }
    }
    onset <- c(on, o); end <- c(en, e)
  }

  epoch_at <- function(t) pmin(pmax(floor(t / epoch_s) + 1L, 1L), n_epochs)
  sleeps_before <- function(t0) {
    if (t0 < preceding_sleep_s) return(FALSE)
    all(asleep[epoch_at(t0 - preceding_sleep_s):epoch_at(t0 - 1e-6)])
  }
  keep <- vapply(seq_along(onset), function(i) {
    asleep[epoch_at(onset[i])] && sleeps_before(onset[i]) && (end[i] - onset[i]) <= max_duration_s
  }, logical(1))
  onset <- onset[keep]; end <- end[keep]

  # REM: a concurrent increase of submental EMG is required
  if (length(onset) && any(stage[epoch_at(onset)] == "REM", na.rm = TRUE) && rem_requires_emg) {
    if (!has_emg) {
      cli::cli_alert_warning("No EMG channel: arousals that start in REM are not scored.")
      keep <- !(stage[epoch_at(onset)] %in% "REM")
    } else {
      emg    <- .psg_signal(psg, emg_channel)
      emg_sr <- cm$sample_rate[cm$label == emg_channel]
      ew     <- min(window_s, emg_min_s / 2)
      estep  <- ew / 2
      rms    <- .window_apply(emg, emg_sr, ew, estep, function(M) sqrt(colMeans(M^2)))
      eratio <- .rel_to_median(rms, baseline_s / estep)
      centre <- (seq_along(eratio) - 1L) * estep + ew / 2
      keep <- vapply(seq_along(onset), function(i) {
        if (!identical(stage[epoch_at(onset[i])], "REM")) return(TRUE)
        inside <- centre >= onset[i] & centre <= end[i]
        sum(!is.na(eratio) & eratio >= emg_ratio_threshold & inside) * estep >= emg_min_s
      }, logical(1))
    }
    onset <- onset[keep]; end <- end[keep]
  }

  events <- tibble::tibble(
    epoch      = if (length(onset)) as.integer(epoch_at(onset)) else integer(0),
    start_s    = as.numeric(onset),
    end_s      = as.numeric(end),
    duration_s = as.numeric(end - onset),
    stage      = if (length(onset)) stage[epoch_at(onset)] else character(0)
  )

  stages <- c("N1", "N2", "N3", "REM")
  hours  <- vapply(stages, function(s) sum(stage == s, na.rm = TRUE) * epoch_s / 3600, numeric(1))
  n_by   <- vapply(stages, function(s) sum(events$stage == s), numeric(1))
  idx    <- function(n, h) if (h > 0) n / h else NA_real_
  by_stage <- tibble::tibble(
    stage = stages, n_arousals = as.integer(n_by), sleep_hours = unname(hours),
    arousal_index = unname(mapply(idx, n_by, hours))
  )
  tot_h <- sum(hours)
  summary <- tibble::tibble(
    n_arousals = nrow(events), sleep_hours = tot_h, arousal_index = idx(nrow(events), tot_h)
  )

  rlang::inform(
    "`detect_arousals()` is experimental: its agreement with expert scoring has not been measured.",
    .frequency = "once", .frequency_id = "mrpheus_detect_arousals_unvalidated"
  )
  cli::cli_alert_success(
    "Detected {nrow(events)} arousal{?s} ({signif(summary$arousal_index, 3)} per hour of sleep)."
  )
  list(events = events, summary = summary, by_stage = by_stage)
}

# Band power of each window (Hann taper, mean removed), in the given bands (Hz).
.band_power_fn <- function(sr, window_s, bands) {
  wl    <- as.integer(round(window_s * sr))
  half  <- seq_len(wl %/% 2L + 1L)
  freqs <- (half - 1L) * sr / wl
  mask  <- Reduce(`|`, lapply(bands, function(b) freqs >= b[1L] & freqs < b[2L]))
  taper <- if (wl > 1L) 0.5 - 0.5 * cos(2 * pi * (seq_len(wl) - 1L) / (wl - 1L)) else 1
  function(M) {
    P <- Mod(stats::mvfft(M * taper)[half, , drop = FALSE])^2
    colSums(P[mask, , drop = FALSE])
  }
}

# Apply `fn` to the demeaned windows of a signal, in chunks. `fn` takes a matrix with one
# window per column and returns one value per window; a window with a missing sample is NA.
.window_apply <- function(sig, sr, window_s, step_s, fn, chunk = 4000L) {
  wl <- as.integer(round(window_s * sr))
  st <- max(1L, as.integer(round(step_s * sr)))
  n_win <- (length(sig) - wl) %/% st + 1L
  if (n_win < 1L) return(numeric(0))
  out <- numeric(n_win)
  for (s in seq(1L, n_win, by = chunk)) {
    idx <- s:min(n_win, s + chunk - 1L)
    M   <- matrix(sig[outer(seq_len(wl), (idx - 1L) * st, `+`)], nrow = wl)
    bad <- colSums(is.na(M)) > 0L
    M[is.na(M)] <- 0
    M   <- M - rep(colMeans(M), each = wl)
    v   <- fn(M)
    v[bad] <- NA_real_
    out[idx] <- v
  }
  out
}

# x divided by its centred running median over about `k` values (missing values take the
# overall median first); NA stays NA.
.rel_to_median <- function(x, k) {
  if (!length(x)) return(numeric(0))
  na <- is.na(x)
  y  <- x
  y[na] <- stats::median(x, na.rm = TRUE)
  if (is.na(y[1L])) return(rep(NA_real_, length(x)))
  k <- as.integer(k); if (k %% 2L == 0L) k <- k + 1L
  k <- min(k, if (length(y) %% 2L == 1L) length(y) else length(y) - 1L)
  base <- if (k >= 3L) stats::runmed(y, k, endrule = "median") else y
  r <- x / pmax(base, 1e-12)
  r[na] <- NA_real_
  r
}

# First and last index of each run of TRUE in a logical vector.
.true_runs <- function(x) {
  if (!length(x)) return(list(first = integer(0), last = integer(0)))
  r <- rle(x)
  ends <- cumsum(r$lengths)
  list(first = (ends - r$lengths + 1L)[r$values], last = ends[r$values])
}

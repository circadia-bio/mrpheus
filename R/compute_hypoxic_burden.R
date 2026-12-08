#' Sleep apnea-specific hypoxic burden
#'
#' Computes the hypoxic burden of Azarbarzin and colleagues: the area under the SpO2
#' curve, between the pre-event baseline and the curve, accumulated over the respiratory
#' events, divided by sleep time (percentage points times minutes per hour).
#'
#' **Experimental.** The respiratory events it needs come from [mrpheus::detect_apneas()],
#' which is not validated against expert scoring, and the calculation here follows the
#' published description without a reference implementation to compare against.
#'
#' @details
#' For each event the baseline is the highest SpO2 in the `baseline_s` seconds before
#' the end of the event (100 s in the original method). The SpO2 curves of all events are
#' aligned at the end of the event and averaged; the search window is the time between the
#' two maxima of that average curve on either side of its minimum, so it is specific to the
#' recording. The area of an event is the sum, over the seconds of the search window, of
#' the baseline minus SpO2 where that is positive (percentage points times seconds, reported
#' in minutes). Events with fewer than `min_valid` of their window's seconds valid are left
#' out. The hypoxic burden is the sum of the areas divided by `tst_hours`.
#'
#' SpO2 samples outside `range` are dropouts. SpO2 is reduced to one value per second (the
#' median of the valid samples). With fewer than `min_events` usable events the search window
#' cannot be derived and `default_window_s` is used, with a note. A window can also be given
#' as `search_window`.
#'
#' @param psg An `mrpheus_psg` object from [mrpheus::prepare_psg()].
#' @param events Output of [mrpheus::detect_apneas()] (the list or its events table).
#' @param tst_hours Numeric. Total sleep time in hours.
#' @param spo2_channel Character or `NULL`. SpO2 channel label. If `NULL` (default), the
#'   first non-bad SPO2 channel.
#' @param baseline_s Numeric. Length of the pre-event baseline window. Default `100`.
#' @param search_window Numeric vector of length 2 or `NULL`. Seconds relative to the end of
#'   an event over which the area is taken. If `NULL` (default), derived from the ensemble
#'   average.
#' @param ensemble_s Numeric vector of length 2. Seconds relative to the end of an event
#'   covered by the ensemble average. Default `c(-20, 100)`.
#' @param default_window_s Numeric vector of length 2. Window used when it cannot be derived.
#'   Default `c(-10, 60)`.
#' @param range Numeric vector of length 2. Valid SpO2 range in percent. Default
#'   `c(50, 100)`.
#' @param min_events Integer. Fewest events for deriving the window. Default `10`.
#' @param min_valid Numeric. Share of the window's seconds that must be valid. Default `0.5`.
#'
#' @return A list with:
#' \describe{
#'   \item{hypoxic_burden}{Numeric. Percentage points times minutes per hour of sleep.}
#'   \item{events}{Tibble. One row per event: `start_s`, `end_s`, `baseline`, `nadir`,
#'     `valid_share`, `area_pct_min` (`NA` when not used).}
#'   \item{search_window_s}{Numeric vector of length 2, relative to the end of an event.}
#'   \item{ensemble}{Tibble. `t_s` and `spo2`, the ensemble-average curve (empty when the
#'     window was given or could not be derived).}
#' }
#'
#' @references
#' Azarbarzin A, Sands SA, Stone KL, et al. The hypoxic burden of sleep apnoea predicts
#' cardiovascular disease-related mortality. *Eur Heart J*. 2019;40(14):1149-1157.
#'
#' @seealso [mrpheus::detect_apneas()], [mrpheus::compute_odi()]
#'
#' @export
compute_hypoxic_burden <- function(psg,
                                   events,
                                   tst_hours,
                                   spo2_channel     = NULL,
                                   baseline_s       = 100,
                                   search_window    = NULL,
                                   ensemble_s       = c(-20, 100),
                                   default_window_s = c(-10, 60),
                                   range            = c(50, 100),
                                   min_events       = 10L,
                                   min_valid        = 0.5) {
  stopifnot(inherits(psg, "mrpheus_psg"))
  cm <- psg$channel_map
  spo2_channel <- spo2_channel %||% cm$label[cm$type == "SPO2" & !cm$bad][1L]
  if (is.na(spo2_channel)) {
    cli::cli_abort("No SPO2 channel available. Check the `prepare_psg()` channel map.")
  }
  ev <- .events_table(events, "events", "detect_apneas")
  if (!all(c("type", "start_s", "end_s") %in% names(ev))) {
    cli::cli_abort("{.arg events} must be the output of {.fn detect_apneas} or its events table.")
  }
  ev <- ev[ev$type %in% c("apnea", "hypopnea"), , drop = FALSE]

  sr <- cm$sample_rate[cm$label == spo2_channel]
  x  <- .psg_signal(psg, spo2_channel)
  x[!(x >= range[1L] & x <= range[2L])] <- NA_real_
  sec <- floor((seq_along(x) - 1L) / sr)
  x1  <- as.numeric(tapply(x, sec, function(v) if (all(is.na(v))) NA_real_ else stats::median(v, na.rm = TRUE)))
  at  <- function(i) ifelse(i >= 1 & i <= length(x1), x1[pmin(pmax(i, 1L), length(x1))], NA_real_)

  i_end <- floor(ev$end_s) + 1L
  base  <- vapply(i_end, function(i) {
    v <- at(seq.int(max(1L, i - baseline_s), i)); v <- v[!is.na(v)]
    if (length(v)) max(v) else NA_real_
  }, numeric(1))

  ens <- tibble::tibble(t_s = numeric(), spo2 = numeric())
  window <- search_window
  if (is.null(window)) {
    rel <- seq.int(ensemble_s[1L], ensemble_s[2L])
    M <- if (length(i_end)) t(vapply(i_end, function(i) at(i + rel), numeric(length(rel)))) else
      matrix(NA_real_, 0, length(rel))
    usable <- rowSums(!is.na(M)) > length(rel) / 2
    if (sum(usable) >= min_events) {
      avg <- colMeans(M[usable, , drop = FALSE], na.rm = TRUE)
      ens <- tibble::tibble(t_s = rel, spo2 = avg)
      imin <- which.min(avg)
      left  <- which.max(avg[seq_len(imin)])
      right <- imin - 1L + which.max(avg[imin:length(avg)])
      window <- c(rel[left], rel[right])
    } else {
      window <- default_window_s
      cli::cli_alert_info("Fewer than {min_events} usable events: using the default search window {window[1]} to {window[2]} s.")
    }
  }
  rel_w <- seq.int(window[1L], window[2L])
  rows <- lapply(seq_along(i_end), function(k) {
    v <- at(i_end[k] + rel_w)
    valid <- mean(!is.na(v))
    used <- !is.na(base[k]) && valid >= min_valid
    area <- if (used) sum(pmax(0, base[k] - v), na.rm = TRUE) / 60 else NA_real_
    tibble::tibble(start_s = ev$start_s[k], end_s = ev$end_s[k], baseline = base[k],
                   nadir = if (any(!is.na(v))) min(v, na.rm = TRUE) else NA_real_,
                   valid_share = valid, area_pct_min = area)
  })
  out <- if (length(rows)) do.call(rbind, rows) else
    tibble::tibble(start_s = numeric(), end_s = numeric(), baseline = numeric(), nadir = numeric(),
                   valid_share = numeric(), area_pct_min = numeric())
  hb <- sum(out$area_pct_min, na.rm = TRUE) / tst_hours

  rlang::inform(
    "`compute_hypoxic_burden()` is experimental: it depends on events that are not validated.",
    .frequency = "once", .frequency_id = "mrpheus_compute_hypoxic_burden_unvalidated"
  )
  list(hypoxic_burden = hb, events = out, search_window_s = window, ensemble = ens)
}

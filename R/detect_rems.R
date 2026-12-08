#' Detect rapid eye movements and REM density
#'
#' Finds rapid eye movements (REMs) in the EOG during REM sleep: sharp deflections that
#' rise by at least `min_amplitude_uv` within `max_rise_s`. It returns the movements, the
#' REM density (movements per minute of REM sleep), and the share of 3-second mini-epochs
#' of REM sleep that contain a movement (phasic REM, the rest being tonic).
#'
#' **Experimental.** The detector is a simple amplitude-and-rise-time rule written
#' without access to expert-scored recordings; its thresholds are untested defaults and
#' its agreement with human scoring has not been measured.
#'
#' @details
#' With two EOG channels the signal is their difference (left minus right), which doubles
#' conjugate eye movements and cancels EEG and artefact that reach both channels equally;
#' with one channel it is that channel. The signal is band-passed (`highpass_hz` to
#' `lowpass_hz`) and block-averaged to about `target_rate_hz`. A window of `max_rise_s` that
#' contains a swing of at least `min_amplitude_uv` marks a candidate; each run of such
#' windows is one movement, placed midway between its highest and lowest points, and it is
#' kept if those two points are no more than `max_rise_s` apart. Movements closer than
#' `min_interval_s` are reduced to the larger. Only movements in REM epochs are kept. Two
#' saccades inside one run count as one movement, and blinks and other artefacts are not
#' separated from eye movements.
#'
#' @param psg An `mrpheus_psg` object from [mrpheus::prepare_psg()].
#' @param staging Tibble from [mrpheus::stage_epochs()], one row per epoch.
#' @param loc_channel,roc_channel Character or `NULL`. EOG channel labels. If `NULL`
#'   (default), the first and second non-bad EOG channels; with only one, that one alone.
#' @param min_amplitude_uv Numeric. Smallest swing in microvolts. Default `50`.
#' @param max_rise_s Numeric. Longest time for the swing. Default `0.5`.
#' @param highpass_hz,lowpass_hz Numeric. Band-pass limits in Hz. Defaults `0.3` and `10`.
#' @param min_interval_s Numeric. Movements closer than this are one. Default `0.5`.
#' @param mini_epoch_s Numeric. Mini-epoch length for phasic REM. Default `3`.
#' @param target_rate_hz Numeric. Rate the signal is reduced to. Default `25`.
#'
#' @return A list with:
#' \describe{
#'   \item{events}{Tibble. `epoch`, `time_s`, `amplitude_uv`, `rise_s`.}
#'   \item{by_epoch}{Tibble. One row per REM epoch: `epoch`, `n_rems`, `n_phasic_mini`.}
#'   \item{summary}{Tibble with one row: `rem_minutes`, `n_rems`, `rem_density_per_min`,
#'     `n_mini`, `n_phasic_mini`, `pct_phasic_mini`.}
#' }
#'
#' @seealso [mrpheus::compute_rswa()], [mrpheus::stage_epochs()]
#'
#' @export
detect_rems <- function(psg,
                        staging,
                        loc_channel      = NULL,
                        roc_channel      = NULL,
                        min_amplitude_uv = 50,
                        max_rise_s       = 0.5,
                        highpass_hz      = 0.3,
                        lowpass_hz       = 10,
                        min_interval_s   = 0.5,
                        mini_epoch_s     = 3,
                        target_rate_hz   = 25) {
  stopifnot(inherits(psg, "mrpheus_psg"))
  n_epochs <- length(psg$epochs)
  epoch_s  <- psg$epoch_s
  stage    <- .check_staging(staging, n_epochs)
  cm  <- psg$channel_map
  eog <- cm$label[cm$type == "EOG" & !cm$bad]
  loc_channel <- loc_channel %||% eog[1L]
  roc_channel <- roc_channel %||% if (length(eog) >= 2L) eog[2L] else NA_character_
  if (is.na(loc_channel)) {
    cli::cli_abort("No EOG channel available. Check the `prepare_psg()` channel map.")
  }
  sr <- cm$sample_rate[cm$label == loc_channel]
  x  <- .psg_signal(psg, loc_channel)
  if (!is.na(roc_channel)) {
    if (cm$sample_rate[cm$label == roc_channel] != sr) {
      cli::cli_abort("The two EOG channels must have the same sampling rate.")
    }
    x <- x - .psg_signal(psg, roc_channel)
  }
  x[is.na(x)] <- 0
  x <- as.numeric(bandpass_filter(x, sr, highpass_hz, min(lowpass_hz, sr / 2 - 1)))

  f  <- max(1L, as.integer(floor(sr / target_rate_hz)))
  n  <- length(x) %/% f
  y  <- colMeans(matrix(x[seq_len(n * f)], nrow = f))
  fs <- sr / f
  k  <- max(2L, as.integer(round(max_rise_s * fs)))
  empty <- tibble::tibble(epoch = integer(), time_s = numeric(), amplitude_uv = numeric(), rise_s = numeric())

  ev <- empty
  if (length(y) > k) {
    m  <- length(y) - k + 1L
    wmax <- y[seq_len(m)]; wmin <- wmax
    for (j in seq_len(k - 1L)) {
      nxt <- y[seq_len(m) + j]
      wmax <- pmax(wmax, nxt); wmin <- pmin(wmin, nxt)
    }
    runs <- .true_runs((wmax - wmin) >= min_amplitude_uv)
    time <- numeric(0); amp <- numeric(0); rise <- numeric(0)
    for (i in seq_along(runs$first)) {
      span <- runs$first[i]:(runs$last[i] + k - 1L)
      imax <- span[which.max(y[span])]; imin <- span[which.min(y[span])]
      r <- abs(imax - imin) / fs
      if (r <= max_rise_s) {
        time <- c(time, ((imax + imin) / 2 - 0.5) / fs)
        amp  <- c(amp, y[imax] - y[imin])
        rise <- c(rise, r)
      }
    }
    if (length(time)) {
      o <- order(time); time <- time[o]; amp <- amp[o]; rise <- rise[o]
      keep <- rep(TRUE, length(time)); last <- 1L
      for (i in seq_along(time)[-1L]) {
        if (time[i] - time[last] < min_interval_s) {
          if (abs(amp[i]) > abs(amp[last])) { keep[last] <- FALSE; last <- i } else keep[i] <- FALSE
        } else last <- i
      }
      ep <- pmin(pmax(floor(time / epoch_s) + 1L, 1L), n_epochs)
      sel <- keep & stage[ep] %in% "REM"
      ev <- tibble::tibble(epoch = as.integer(ep[sel]), time_s = time[sel],
                           amplitude_uv = abs(amp[sel]), rise_s = rise[sel])
    }
  }

  rem_ep <- which(stage %in% "REM")
  per_mini <- epoch_s / mini_epoch_s
  mini <- if (nrow(ev)) floor((ev$time_s - (ev$epoch - 1) * epoch_s) / mini_epoch_s) else integer(0)
  by_epoch <- tibble::tibble(
    epoch = as.integer(rem_ep),
    n_rems = vapply(rem_ep, function(e) sum(ev$epoch == e), numeric(1)),
    n_phasic_mini = vapply(rem_ep, function(e) length(unique(mini[ev$epoch == e])), numeric(1))
  )
  by_epoch$n_rems <- as.integer(by_epoch$n_rems); by_epoch$n_phasic_mini <- as.integer(by_epoch$n_phasic_mini)
  rem_min <- length(rem_ep) * epoch_s / 60
  n_mini  <- length(rem_ep) * per_mini
  summary <- tibble::tibble(
    rem_minutes = rem_min, n_rems = nrow(ev),
    rem_density_per_min = if (rem_min > 0) nrow(ev) / rem_min else NA_real_,
    n_mini = as.integer(n_mini), n_phasic_mini = sum(by_epoch$n_phasic_mini),
    pct_phasic_mini = if (n_mini > 0) 100 * sum(by_epoch$n_phasic_mini) / n_mini else NA_real_
  )
  rlang::inform(
    "`detect_rems()` is experimental: its agreement with expert scoring has not been measured.",
    .frequency = "once", .frequency_id = "mrpheus_detect_rems_unvalidated"
  )
  cli::cli_alert_success("Detected {nrow(ev)} rapid eye movement{?s} in {signif(rem_min, 3)} min of REM sleep.")
  list(events = ev, by_epoch = by_epoch, summary = summary)
}

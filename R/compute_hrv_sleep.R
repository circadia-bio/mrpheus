#' Compute HRV metrics across sleep stages
#'
#' Extracts R-peak positions from the ECG channel with [mrpheus::detect_qrs()],
#' computes the standard time- and frequency-domain heart rate variability (HRV)
#' metrics of the Task Force (1996), and stratifies the results by sleep stage.
#'
#' **Experimental.** The beat detector, the ectopic-beat filter and the segment
#' rules are untested defaults and the result has not been compared with other
#' HRV software. Treat the numbers as a screening summary.
#'
#' @details
#' Beat times come from `detect_qrs()`; RR intervals are the differences between
#' consecutive beats. An interval is rejected when it is outside
#' `min_rr_ms`-`max_rr_ms` or differs from the median of the five intervals around
#' it by more than `max_rr_change` (a simple ectopic-beat filter). Time-domain
#' metrics use the accepted intervals of the stage: mean RR, mean heart rate, SDNN,
#' RMSSD (over successive accepted pairs) and pNN50, the percentage of successive
#' differences above 50 ms.
#'
#' Frequency-domain metrics are computed on stretches of one stage that last at
#' least `min_segment_s`, because LF needs a few minutes of data. In each stretch
#' the accepted intervals are interpolated to 4 Hz with a cubic spline, the linear trend removed, a
#' Hann-tapered periodogram taken, and the power integrated over the LF
#' (0.04 to 0.15 Hz) and HF (0.15 to 0.4 Hz) bands, in ms^2. The values for a stage
#' are the means over its stretches weighted by their number of accepted intervals;
#' a stage with no stretch long enough gets `NA`. A stretch is used only if at least
#' 70% of the beats expected in it were accepted.
#'
#' The stage of a beat is the stage of the epoch it falls in. The ECG must be a raw
#' or lightly filtered signal; `detect_qrs()` does its own band-pass.
#'
#' @param psg An `mrpheus_psg` object from [mrpheus::prepare_psg()].
#' @param staging Tibble from [mrpheus::stage_epochs()] or `NULL`. If `NULL`,
#'   HRV is computed across all epochs without stage stratification.
#' @param ecg_channel Character or `NULL`. ECG channel label. If `NULL`
#'   (default), the first non-bad ECG channel is used.
#' @param min_rr_ms Numeric. Minimum physiologically plausible RR interval (ms).
#'   Default `300` (200 bpm ceiling).
#' @param max_rr_ms Numeric. Maximum physiologically plausible RR interval (ms).
#'   Default `2000` (30 bpm floor).
#' @param max_rr_change Numeric. Largest relative difference from the local median
#'   interval. Default `0.2`.
#' @param min_segment_s Numeric. Shortest stretch of one stage used for the
#'   frequency-domain metrics. Default `120`.
#'
#' @return A tibble with one row per sleep stage present (`W`, `N1`, `N2`, `N3`,
#'   `REM`), or one row if `staging` is `NULL`:
#' \describe{
#'   \item{stage}{Character. AASM stage or `"ALL"`.}
#'   \item{n_epochs}{Integer. Number of epochs in this stage.}
#'   \item{n_beats}{Integer. Accepted RR intervals.}
#'   \item{mean_rr_ms}{Numeric. Mean RR interval (ms).}
#'   \item{mean_hr_bpm}{Numeric. 60000 / mean RR.}
#'   \item{sdnn_ms}{Numeric. SDNN, the SD of the accepted intervals.}
#'   \item{rmssd_ms}{Numeric. RMSSD, root mean square of successive differences.}
#'   \item{pnn50_pct}{Numeric. Percentage of successive differences above 50 ms.}
#'   \item{lf_power}{Numeric. LF band power (0.04-0.15 Hz, ms^2).}
#'   \item{hf_power}{Numeric. HF band power (0.15-0.4 Hz, ms^2).}
#'   \item{lf_hf_ratio}{Numeric. LF/HF ratio.}
#' }
#'
#' @references
#' Task Force of the European Society of Cardiology and the North American Society
#' of Pacing and Electrophysiology. Heart rate variability: standards of
#' measurement, physiological interpretation and clinical use. *Circulation*.
#' 1996;93(5):1043-1065.
#'
#' @seealso [mrpheus::detect_qrs()], [mrpheus::compute_hrv_freq()]
#'
#' @export
compute_hrv_sleep <- function(psg,
                              staging       = NULL,
                              ecg_channel   = NULL,
                              min_rr_ms     = 300,
                              max_rr_ms     = 2000,
                              max_rr_change = 0.2,
                              min_segment_s = 120) {
  stopifnot(inherits(psg, "mrpheus_psg"))
  cm <- psg$channel_map
  n_epochs <- length(psg$epochs)
  epoch_s  <- psg$epoch_s

  ecg_channel <- ecg_channel %||%
    cm$label[cm$type == "ECG" & !cm$bad][1]
  if (is.na(ecg_channel)) {
    cli::cli_abort("No ECG channel available. Check `prepare_psg()` channel map.")
  }
  stage <- if (!is.null(staging)) .check_staging(staging, n_epochs) else NULL

  fs  <- cm$sample_rate[cm$label == ecg_channel]
  ecg <- .psg_signal(psg, ecg_channel)
  ecg[is.na(ecg)] <- 0
  qrs <- detect_qrs(as.double(ecg), fs)
  beat_t <- sort(qrs$qrs_i) / fs                 # seconds; intervals do not depend on the filter delay
  if (length(beat_t) < 3L) {
    cli::cli_abort("Fewer than three beats were found in {.val {ecg_channel}}.")
  }
  rr    <- diff(beat_t) * 1000
  rr_t  <- beat_t[-1L]                           # the interval is stamped at its closing beat
  valid <- rr >= min_rr_ms & rr <= max_rr_ms
  if (length(rr) >= 5L) {
    loc <- stats::runmed(rr, 5L, endrule = "median")
    valid <- valid & abs(rr - loc) / loc <= max_rr_change
  }

  epoch_of <- pmin(pmax(floor(rr_t / epoch_s) + 1L, 1L), n_epochs)
  stage_of <- if (is.null(stage)) rep("ALL", length(rr)) else stage[epoch_of]
  stages <- if (is.null(stage)) "ALL" else intersect(c("W", "N1", "N2", "N3", "REM"), unique(stage))
  n_ep   <- vapply(stages, function(s) if (is.null(stage)) n_epochs else sum(stage == s, na.rm = TRUE), numeric(1))

  # stretches of one stage, for the frequency domain
  seg_stage <- if (is.null(stage)) rep("ALL", n_epochs) else stage
  seg_stage[is.na(seg_stage)] <- "NA"
  r <- rle(seg_stage)
  ends <- cumsum(r$lengths); starts <- ends - r$lengths + 1L
  seg <- tibble::tibble(stage = r$values, t0 = (starts - 1L) * epoch_s, t1 = ends * epoch_s)
  seg <- seg[(seg$t1 - seg$t0) >= min_segment_s & seg$stage %in% stages, , drop = FALSE]

  rows <- lapply(seq_along(stages), function(k) {
    s  <- stages[k]
    ix <- which(valid & stage_of == s)
    x  <- rr[ix]
    # successive differences between accepted neighbours
    pair <- which(valid[-length(valid)] & valid[-1L] & stage_of[-length(valid)] == s & stage_of[-1L] == s)
    d    <- rr[pair + 1L] - rr[pair]
    bands <- .hrv_stage_bands(seg[seg$stage == s, , drop = FALSE], rr_t, rr, valid, min_rr_ms)
    tibble::tibble(
      stage       = s,
      n_epochs    = as.integer(n_ep[k]),
      n_beats     = length(x),
      mean_rr_ms  = if (length(x)) mean(x) else NA_real_,
      mean_hr_bpm = if (length(x)) 60000 / mean(x) else NA_real_,
      sdnn_ms     = if (length(x) > 1L) stats::sd(x) else NA_real_,
      rmssd_ms    = if (length(d)) sqrt(mean(d^2)) else NA_real_,
      pnn50_pct   = if (length(d)) 100 * mean(abs(d) > 50) else NA_real_,
      lf_power    = bands[["lf"]],
      hf_power    = bands[["hf"]],
      lf_hf_ratio = if (!is.na(bands[["hf"]]) && bands[["hf"]] > 0) bands[["lf"]] / bands[["hf"]] else NA_real_
    )
  })
  out <- do.call(rbind, rows)

  rlang::inform(
    "`compute_hrv_sleep()` is experimental: the result has not been compared with other HRV software.",
    .frequency = "once", .frequency_id = "mrpheus_compute_hrv_sleep_unvalidated"
  )
  cli::cli_alert_success("HRV computed from {length(beat_t)} beats in {.val {ecg_channel}}.")
  out
}

# Mean LF and HF power (ms^2) over the stretches in `seg`, weighted by accepted intervals.
.hrv_stage_bands <- function(seg, rr_t, rr, valid, min_rr_ms, fs = 4) {
  if (!nrow(seg)) return(c(lf = NA_real_, hf = NA_real_))
  lf <- numeric(0); hf <- numeric(0); w <- numeric(0)
  for (i in seq_len(nrow(seg))) {
    in_seg <- rr_t >= seg$t0[i] & rr_t < seg$t1[i] & valid
    n_ok <- sum(in_seg)
    expected <- (seg$t1[i] - seg$t0[i]) / (stats::median(rr[in_seg]) / 1000)
    if (n_ok < 16L || n_ok < 0.7 * expected) next
    p <- .rr_band_power(rr_t[in_seg], rr[in_seg], fs)
    if (anyNA(p)) next
    lf <- c(lf, p[1L]); hf <- c(hf, p[2L]); w <- c(w, n_ok)
  }
  if (!length(w)) return(c(lf = NA_real_, hf = NA_real_))
  c(lf = sum(lf * w) / sum(w), hf = sum(hf * w) / sum(w))
}

# LF (0.04-0.15 Hz) and HF (0.15-0.4 Hz) power in ms^2 of an RR series, from a Hann periodogram
# of the series interpolated to `fs` Hz with its linear trend removed.
.rr_band_power <- function(t_s, rr_ms, fs = 4) {
  tt <- seq(t_s[1L], t_s[length(t_s)], by = 1 / fs)
  n  <- length(tt)
  if (n < 64L) return(c(NA_real_, NA_real_))
  y  <- stats::spline(t_s, rr_ms, xout = tt, method = "natural")$y
  y  <- stats::lm.fit(cbind(1, seq_len(n)), y)$residuals
  w  <- 0.5 - 0.5 * cos(2 * pi * (seq_len(n) - 1L) / (n - 1L))
  P  <- Mod(stats::fft(y * w))^2 / (fs * sum(w^2))
  k  <- seq_len(n %/% 2L + 1L)
  f  <- (k - 1L) * fs / n
  p1 <- P[k]; p1[f > 0 & f < fs / 2] <- 2 * p1[f > 0 & f < fs / 2]      # one-sided
  df <- fs / n
  band <- function(lo, hi) sum(p1[f >= lo & f < hi]) * df
  c(band(0.04, 0.15), band(0.15, 0.4))
}

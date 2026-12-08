#' Slow oscillation and spindle coupling
#'
#' Measures how spindles are timed relative to slow oscillations: for each spindle, the
#' phase of the slow oscillation at the spindle's peak, and whether the peak falls inside
#' a detected slow oscillation; and, per stage, the preferred phase, how tightly the
#' phases cluster, and how many slow oscillations carry a spindle.
#'
#' **Experimental.** The coupling measures follow common practice but have not been
#' checked against another implementation.
#'
#' @details
#' The EEG is band-passed to the slow-oscillation band (`freq_so`) with the same FIR
#' filter as [mrpheus::compute_slow_oscillations()], and the phase of its analytic signal
#' (Hilbert transform) is read at each spindle peak (`peak_s` of
#' [mrpheus::compute_spindles()]). Phase 0 is the positive peak of the slow oscillation
#' (the up state), and plus or minus 180 degrees is its negative peak. A spindle is
#' `in_so` when its peak lies between the start and the end of a detected slow oscillation.
#'
#' Per stage (the stage of the spindle's epoch, or `"ALL"` without `staging`), the phase
#' summary uses the spindles inside a slow oscillation when `in_so_only` is `TRUE`
#' (default) and all spindles otherwise: `mean_phase_deg` is the circular mean,
#' `mvl` the mean vector length (0 for no preferred phase, 1 for the same phase every
#' time), and `rayleigh_p` the Rayleigh test of uniformity (Zar's approximation; `NA`
#' below two spindles). `pct_so_with_spindle` is the share of the stage's slow oscillations
#' that contain at least one spindle peak.
#'
#' @param psg An `mrpheus_psg` object from [mrpheus::prepare_psg()].
#' @param spindles Tibble from [mrpheus::compute_spindles()].
#' @param so Tibble from [mrpheus::compute_slow_oscillations()].
#' @param staging Tibble from [mrpheus::stage_epochs()] or `NULL`.
#' @param channel Character or `NULL`. EEG channel whose signal gives the phase. If
#'   `NULL` (default), the channel of `spindles`.
#' @param freq_so Numeric vector of length 2. Slow-oscillation band in Hz. Default
#'   `c(0.3, 1.5)`.
#' @param transition_hz Numeric. Filter transition width in Hz. Default `0.2`.
#' @param in_so_only Logical. Phase statistics over spindles inside a slow oscillation
#'   only. Default `TRUE`.
#'
#' @return A list with:
#' \describe{
#'   \item{spindles}{Tibble. One row per spindle: `peak_s`, `epoch`, `stage`, `phase_deg`
#'     (from -180 to 180) and `in_so`.}
#'   \item{summary}{Tibble. Per stage: `stage`, `n_spindles`, `n_in_so`, `pct_in_so`,
#'     `n_phase` (spindles in the phase statistics), `mean_phase_deg`, `mvl`,
#'     `rayleigh_p`, `n_so` and `pct_so_with_spindle`.}
#' }
#'
#' @seealso [mrpheus::compute_spindles()], [mrpheus::compute_slow_oscillations()],
#'   [mrpheus::compute_spindle_density()]
#'
#' @export
compute_so_spindle_coupling <- function(psg,
                                        spindles,
                                        so,
                                        staging       = NULL,
                                        channel       = NULL,
                                        freq_so       = c(0.3, 1.5),
                                        transition_hz = 0.2,
                                        in_so_only    = TRUE) {
  stopifnot(inherits(psg, "mrpheus_psg"))
  if (!is.data.frame(spindles) || !"peak_s" %in% names(spindles)) {
    cli::cli_abort("{.arg spindles} must be the tibble from {.fn compute_spindles}.")
  }
  if (!is.data.frame(so) || !all(c("epoch", "start_s", "end_s") %in% names(so))) {
    cli::cli_abort("{.arg so} must be the tibble from {.fn compute_slow_oscillations}.")
  }
  n_epochs <- length(psg$epochs)
  epoch_s  <- psg$epoch_s
  stage <- if (!is.null(staging)) .check_staging(staging, n_epochs) else NULL
  if (is.null(channel)) {
    channel <- if ("channel" %in% names(spindles) && nrow(spindles)) spindles$channel[1L] else
      psg$channel_map$label[psg$channel_map$type == "EEG" & !psg$channel_map$bad][1L]
  }
  if (is.na(channel)) cli::cli_abort("No EEG channel available.")
  sr <- psg$channel_map$sample_rate[psg$channel_map$label == channel]
  x  <- .psg_signal(psg, channel)
  x[is.na(x)] <- 0

  h  <- .mne_fir_bandpass_design(sr, freq_so[1L], freq_so[2L], transition_hz, transition_hz)
  xf <- .mne_fir_apply(x, h)
  ph <- Arg(gsignal::hilbert(xf))

  so_start <- (so$epoch - 1) * epoch_s + so$start_s
  so_end   <- (so$epoch - 1) * epoch_s + so$end_s
  idx   <- pmin(pmax(round(spindles$peak_s * sr) + 1L, 1L), length(ph))
  phase <- ph[idx] * 180 / pi
  in_so <- vapply(spindles$peak_s, function(p) any(p >= so_start & p <= so_end), logical(1))
  ep    <- pmin(pmax(floor(spindles$peak_s / epoch_s) + 1L, 1L), n_epochs)
  st    <- if (is.null(stage)) rep("ALL", length(ep)) else stage[ep]
  sp    <- tibble::tibble(peak_s = spindles$peak_s, epoch = as.integer(ep), stage = st,
                          phase_deg = phase, in_so = in_so)

  so_ep    <- pmin(pmax(so$epoch, 1L), n_epochs)
  so_stage <- if (is.null(stage)) rep("ALL", nrow(so)) else stage[so_ep]
  so_has   <- vapply(seq_len(nrow(so)), function(i) {
    any(spindles$peak_s >= so_start[i] & spindles$peak_s <= so_end[i])
  }, logical(1))

  stages <- if (is.null(stage)) "ALL" else intersect(c("N1", "N2", "N3", "REM", "W"), unique(c(st, so_stage)))
  rows <- lapply(stages, function(s) {
    m  <- sp$stage %in% s
    mp <- m & (if (in_so_only) sp$in_so else TRUE)
    p  <- sp$phase_deg[mp] * pi / 180
    n  <- length(p)
    C  <- if (n) mean(cos(p)) else NA_real_
    S  <- if (n) mean(sin(p)) else NA_real_
    R  <- if (n) sqrt(C^2 + S^2) else NA_real_
    rp <- if (n >= 2L) {
      min(1, exp(sqrt(1 + 4 * n + 4 * (n^2 - (n * R)^2)) - (1 + 2 * n)))
    } else NA_real_
    ms <- so_stage %in% s
    tibble::tibble(
      stage = s, n_spindles = sum(m), n_in_so = sum(m & sp$in_so),
      pct_in_so = if (sum(m)) 100 * sum(m & sp$in_so) / sum(m) else NA_real_,
      n_phase = n, mean_phase_deg = if (n) atan2(S, C) * 180 / pi else NA_real_,
      mvl = R, rayleigh_p = rp, n_so = sum(ms),
      pct_so_with_spindle = if (sum(ms)) 100 * sum(so_has[ms]) / sum(ms) else NA_real_
    )
  })
  rlang::inform(
    "`compute_so_spindle_coupling()` is experimental: it has not been checked against another implementation.",
    .frequency = "once", .frequency_id = "mrpheus_compute_so_spindle_coupling_unvalidated"
  )
  list(spindles = sp, summary = do.call(rbind, rows))
}

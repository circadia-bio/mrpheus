#' Slow-wave activity per stage, per hour and its decay across the night
#'
#' Slow-wave activity (SWA) is the EEG power in the slow-wave band, by default 0.5
#' to 4 Hz. This function takes the absolute band power of each epoch from
#' [mrpheus::compute_band_power()] and summarises it by sleep stage, by hour of sleep,
#' and as a decay across the night.
#'
#' **Experimental.** The decay model is a simple log-linear fit and the result has not
#' been validated against other tools.
#'
#' @details
#' The power is the absolute power of `band` in each epoch, in the units of
#' `compute_band_power(relative = FALSE)`. Time is measured from the start of the first
#' epoch that is not wake (sleep onset), at the middle of each epoch.
#'
#' The decay is the straight-line fit of `log(swa)` against hours since sleep onset over
#' the epochs in `nrem_stages` that have a positive, finite power: `slope_per_h` is the
#' change in the natural log of SWA per hour (negative when SWA falls), `half_life_h` is
#' `log(2) / -slope_per_h` when the slope is negative (and `NA` otherwise), and `r2` is the
#' proportion of variance explained. This is a one-number summary of the fall of SWA
#' across the night, not a fit of the two-process model, which uses the decay across NREM
#' episodes. At least `min_epochs` epochs are needed.
#'
#' @param psg An `mrpheus_psg` object from [mrpheus::prepare_psg()].
#' @param staging Tibble from [mrpheus::stage_epochs()], one row per epoch.
#' @param channel Character or `NULL`. EEG channel label. If `NULL` (default), the first
#'   non-bad EEG channel is used.
#' @param band Numeric vector of length 2. Slow-wave band in Hz. Default `c(0.5, 4)`.
#' @param nrem_stages Character. Stages that count as NREM for the hourly summary and the
#'   decay. Default `c("N2", "N3")`.
#' @param win_sec Numeric. Welch window length in seconds, passed to
#'   [mrpheus::compute_band_power()]. Default `4`.
#' @param min_epochs Integer. Fewest NREM epochs for a decay fit. Default `10`.
#'
#' @return A list with:
#' \describe{
#'   \item{epochs}{Tibble. `epoch`, `stage`, `time_h` (hours since sleep onset, `NA` before
#'     it) and `swa`.}
#'   \item{by_stage}{Tibble. `stage` (each stage present, and `"NREM"`), `minutes`,
#'     `mean_swa` and `median_swa`.}
#'   \item{by_hour}{Tibble. `hour` (1 is the first hour since sleep onset), `nrem_minutes`,
#'     `mean_swa` and `relative_to_first` (the mean over the mean of the first hour that
#'     has NREM).}
#'   \item{decay}{Tibble with one row: `slope_per_h`, `half_life_h`, `r2`, `n_epochs`.}
#' }
#'
#' @seealso [mrpheus::compute_band_power()], [mrpheus::stage_epochs()]
#'
#' @export
compute_swa <- function(psg,
                        staging,
                        channel     = NULL,
                        band        = c(0.5, 4),
                        nrem_stages = c("N2", "N3"),
                        win_sec     = 4,
                        min_epochs  = 10L) {
  stopifnot(inherits(psg, "mrpheus_psg"))
  n_epochs <- length(psg$epochs)
  epoch_s  <- psg$epoch_s
  stage    <- .check_staging(staging, n_epochs)
  cm       <- psg$channel_map
  channel  <- channel %||% cm$label[cm$type == "EEG" & !cm$bad][1]
  if (is.na(channel)) {
    cli::cli_abort("No EEG channel available. Check the `prepare_psg()` channel map.")
  }
  bp  <- compute_band_power(psg, channels = channel, bands = list(swa = band),
                            relative = FALSE, win_sec = win_sec)
  swa <- as.numeric(bp$swa[match(seq_len(n_epochs), bp$epoch)])

  first_sleep <- which(!is.na(stage) & stage != "W")[1L]
  time_h <- if (is.na(first_sleep)) rep(NA_real_, n_epochs) else
    ((seq_len(n_epochs) - 1L - (first_sleep - 1L)) * epoch_s + epoch_s / 2) / 3600
  time_h[!is.na(first_sleep) & seq_len(n_epochs) < first_sleep] <- NA_real_
  epochs <- tibble::tibble(epoch = seq_len(n_epochs), stage = stage, time_h = time_h, swa = swa)

  ok   <- is.finite(swa)
  nrem <- ok & stage %in% nrem_stages
  stat_row <- function(name, mask) {
    tibble::tibble(stage = name, minutes = sum(mask) * epoch_s / 60,
                   mean_swa   = if (any(mask)) mean(swa[mask]) else NA_real_,
                   median_swa = if (any(mask)) stats::median(swa[mask]) else NA_real_)
  }
  present <- intersect(c("W", "N1", "N2", "N3", "REM"), unique(stage))
  by_stage <- do.call(rbind, c(lapply(present, function(s) stat_row(s, ok & stage %in% s)),
                               list(stat_row("NREM", nrem))))

  hr_of <- floor(time_h) + 1
  hrs   <- sort(unique(hr_of[nrem & !is.na(hr_of)]))
  by_hour <- tibble::tibble(
    hour         = as.integer(hrs),
    nrem_minutes = vapply(hrs, function(h) sum(nrem & hr_of %in% h, na.rm = TRUE) * epoch_s / 60, numeric(1)),
    mean_swa     = vapply(hrs, function(h) mean(swa[nrem & hr_of %in% h], na.rm = TRUE), numeric(1))
  )
  by_hour$relative_to_first <- if (nrow(by_hour)) by_hour$mean_swa / by_hour$mean_swa[1L] else numeric(0)

  fit <- nrem & !is.na(time_h) & swa > 0
  decay <- tibble::tibble(slope_per_h = NA_real_, half_life_h = NA_real_, r2 = NA_real_, n_epochs = sum(fit))
  if (sum(fit) >= min_epochs && length(unique(time_h[fit])) > 1L) {
    m  <- stats::lm(log(swa[fit]) ~ time_h[fit])
    sl <- unname(stats::coef(m)[2L])
    decay$slope_per_h <- sl
    decay$half_life_h <- if (sl < 0) log(2) / -sl else NA_real_
    decay$r2          <- summary(m)$r.squared
  }

  rlang::inform(
    "`compute_swa()` is experimental: the decay is a simple log-linear fit and has not been validated.",
    .frequency = "once", .frequency_id = "mrpheus_compute_swa_unvalidated"
  )
  list(epochs = epochs, by_stage = by_stage, by_hour = by_hour, decay = decay)
}

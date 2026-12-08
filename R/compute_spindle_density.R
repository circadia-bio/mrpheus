#' Spindle density by sleep stage, with a fast and slow split
#'
#' Counts the spindles found by [mrpheus::compute_spindles()] in each sleep stage, as a
#' density per minute of that stage, and splits them into slow and fast spindles by
#' their frequency.
#'
#' The stage of a spindle is the stage of the epoch of its peak. The minutes of a stage
#' come from the staging. A spindle is slow when its `peak_freq_hz` is below `split_hz` and
#' fast otherwise. `compute_spindles()` looks for spindles between 12 and 15 Hz by default,
#' so the default split is the midpoint of that band, 13.5 Hz; when the detection band is
#' wider (9 to 16 Hz, say), a split near 12 Hz is more usual. The split is a modelling
#' choice, not a fact about the data, so it is an argument.
#'
#' **Experimental.** The split frequency is untested against other definitions.
#'
#' @param spindles Tibble from [mrpheus::compute_spindles()].
#' @param staging Tibble from [mrpheus::stage_epochs()], one row per epoch.
#' @param epoch_s Numeric. Epoch length in seconds. Default `30`.
#' @param split_hz Numeric. Frequency below which a spindle is slow. Default `13.5`.
#'
#' @return A tibble with one row per stage present in the staging and one for `"NREM"`
#'   (N1, N2 and N3): `stage`, `minutes`, `n_spindles`, `density_per_min`, `n_slow`,
#'   `n_fast`, `density_slow`, `density_fast`, `mean_freq_hz`, `mean_duration_s` and
#'   `mean_amplitude_uv`. Densities are `NA` for a stage with no minutes.
#'
#' @seealso [mrpheus::compute_spindles()], [mrpheus::compute_so_spindle_coupling()]
#'
#' @export
compute_spindle_density <- function(spindles, staging, epoch_s = 30, split_hz = 13.5) {
  if (!is.data.frame(spindles) || !all(c("peak_freq_hz", "duration_s") %in% names(spindles)) ||
      !any(c("peak_s", "epoch") %in% names(spindles))) {
    cli::cli_abort("{.arg spindles} must be the tibble from {.fn compute_spindles}.")
  }
  if (!is.data.frame(staging) || !all(c("epoch", "stage") %in% names(staging))) {
    cli::cli_abort("{.arg staging} must be the tibble from {.fn stage_epochs}.")
  }
  n <- nrow(staging)
  stage <- as.character(staging$stage[order(staging$epoch)])
  ep <- if ("peak_s" %in% names(spindles)) floor(spindles$peak_s / epoch_s) + 1 else spindles$epoch
  inside <- !is.na(ep) & ep >= 1 & ep <= n
  sp <- spindles[inside, , drop = FALSE]
  sp_stage <- stage[ep[inside]]
  amp <- if ("amplitude_uv" %in% names(sp)) sp$amplitude_uv else rep(NA_real_, nrow(sp))

  row <- function(name, st_mask, sp_mask) {
    minutes <- sum(st_mask, na.rm = TRUE) * epoch_s / 60
    k    <- sum(sp_mask, na.rm = TRUE)
    slow <- sum(sp_mask & sp$peak_freq_hz < split_hz, na.rm = TRUE)
    dens <- function(x) if (minutes > 0) x / minutes else NA_real_
    tibble::tibble(
      stage = name, minutes = minutes, n_spindles = as.integer(k),
      density_per_min = dens(k), n_slow = as.integer(slow), n_fast = as.integer(k - slow),
      density_slow = dens(slow), density_fast = dens(k - slow),
      mean_freq_hz      = if (k) mean(sp$peak_freq_hz[sp_mask]) else NA_real_,
      mean_duration_s   = if (k) mean(sp$duration_s[sp_mask]) else NA_real_,
      mean_amplitude_uv = if (k) mean(amp[sp_mask]) else NA_real_
    )
  }
  present <- intersect(c("W", "N1", "N2", "N3", "REM"), unique(stage))
  rows <- lapply(present, function(s) row(s, stage %in% s, sp_stage %in% s))
  rows <- c(rows, list(row("NREM", stage %in% c("N1", "N2", "N3"), sp_stage %in% c("N1", "N2", "N3"))))
  rlang::inform(
    "`compute_spindle_density()` is experimental: the fast and slow split is a modelling choice.",
    .frequency = "once", .frequency_id = "mrpheus_compute_spindle_density_unvalidated"
  )
  do.call(rbind, rows)
}

#' REM sleep without atonia (RSWA) from the chin EMG
#'
#' Scores tonic and phasic chin EMG activity in REM sleep, in 3-second mini-epochs, and
#' summarises it as the share of REM sleep that has it, by the AASM epoch rules and by
#' the SINBAR mini-epoch percentages.
#'
#' **Experimental.** This is an automated approximation of visual scoring rules, with
#' a background level taken from the data; its thresholds are untested defaults and its
#' agreement with human scoring has not been measured. Artefacts and arousal-related
#' EMG should be excluded through `exclude_events`.
#'
#' @details
#' The EMG amplitude is the root mean square of the demeaned signal in windows of
#' `burst_window_s`; the level of a 3-second mini-epoch is the median of its windows, so a
#' brief burst does not make a mini-epoch look tonic. The background level is the `background_quantile` quantile (default the 5th
#' percentile, as in the STREAM method) of that amplitude over the mini-epochs of
#' `nrem_stages`; it stands in for the AASM wording "the minimum amplitude in NREM
#' sleep". It can be given directly in microvolts as `background_uv`.
#'
#' A mini-epoch in REM is **phasic** when it holds a burst: a stretch of the amplitude (in
#' windows of `burst_window_s`) of at least `phasic_ratio` times the background that lasts
#' `burst_s[1]` to `burst_s[2]` seconds. It is **tonic** when its amplitude is at least
#' `tonic_ratio` times the background; the default of 2 is the SINBAR value, and 1 is the
#' literal AASM wording, which is very sensitive to noise. A 30 s REM epoch is a tonic
#' epoch when at least `tonic_fraction` of its mini-epochs are tonic, a phasic epoch when at
#' least `phasic_epoch_fraction` of them are phasic (5 of 10, the AASM rule), and an RSWA
#' epoch when it is either. Mini-epochs that overlap an event of `exclude_events` are left
#' out of the counts and of the shares.
#'
#' @param psg An `mrpheus_psg` object from [mrpheus::prepare_psg()].
#' @param staging Tibble from [mrpheus::stage_epochs()], one row per epoch.
#' @param emg_channel Character or `NULL`. Chin EMG channel label. If `NULL` (default), the
#'   first non-bad EMG channel.
#' @param exclude_events Tibble with `start_s` and `end_s` (for example the arousals from
#'   [mrpheus::detect_arousals()]) or `NULL`. Mini-epochs overlapping them are excluded.
#' @param background_uv Numeric or `NULL`. Background EMG amplitude (uV). If `NULL`
#'   (default), taken from the NREM mini-epochs.
#' @param nrem_stages Character. Stages the background is taken from. Default
#'   `c("N1", "N2", "N3")`.
#' @param mini_epoch_s Numeric. Mini-epoch length in seconds. Default `3`.
#' @param background_quantile Numeric. Quantile of the NREM amplitude used as background.
#'   Default `0.05`.
#' @param phasic_ratio,tonic_ratio Numeric. Amplitude relative to the background that marks
#'   a burst and tonic activity. Defaults `4` and `2`.
#' @param burst_s Numeric vector of length 2. Burst duration limits in seconds. Default
#'   `c(0.1, 5)`.
#' @param burst_window_s Numeric. Window for the burst amplitude. Default `0.1`.
#' @param tonic_fraction,phasic_epoch_fraction Numeric. Share of an epoch's mini-epochs
#'   that makes it tonic and phasic. Defaults `0.5` and `0.5`.
#'
#' @return A list with:
#' \describe{
#'   \item{epochs}{Tibble. One row per REM epoch: `epoch`, `n_mini` (not excluded),
#'     `n_phasic`, `n_tonic`, `tonic_epoch`, `phasic_epoch`, `rswa_epoch`.}
#'   \item{summary}{Tibble with one row: `background_uv`, `rem_epochs`, `rem_minutes`,
#'     `n_mini`, `pct_phasic_mini`, `pct_tonic_mini`, `pct_any_mini` (phasic or tonic),
#'     `pct_tonic_epochs`, `pct_phasic_epochs`, `pct_rswa_epochs`.}
#' }
#'
#' @seealso [mrpheus::detect_rems()], [mrpheus::detect_arousals()]
#'
#' @export
compute_rswa <- function(psg,
                         staging,
                         emg_channel           = NULL,
                         exclude_events        = NULL,
                         background_uv         = NULL,
                         nrem_stages           = c("N1", "N2", "N3"),
                         mini_epoch_s          = 3,
                         background_quantile   = 0.05,
                         phasic_ratio          = 4,
                         tonic_ratio           = 2,
                         burst_s               = c(0.1, 5),
                         burst_window_s        = 0.1,
                         tonic_fraction        = 0.5,
                         phasic_epoch_fraction = 0.5) {
  stopifnot(inherits(psg, "mrpheus_psg"))
  n_epochs <- length(psg$epochs)
  epoch_s  <- psg$epoch_s
  stage    <- .check_staging(staging, n_epochs)
  cm <- psg$channel_map
  emg_channel <- emg_channel %||% cm$label[cm$type == "EMG" & !cm$bad][1L]
  if (is.na(emg_channel)) {
    cli::cli_abort("No EMG channel available. Check the `prepare_psg()` channel map.")
  }
  ex <- if (is.null(exclude_events)) NULL else .events_table(exclude_events, "exclude_events", "detect_arousals")
  sr  <- cm$sample_rate[cm$label == emg_channel]
  emg <- .psg_signal(psg, emg_channel)
  rms <- function(M) sqrt(colMeans(M^2))

  # amplitude in short windows; a mini-epoch's level is the median of its windows, so that a brief
  # burst does not make it look tonic
  hop <- burst_window_s / 2
  amp <- .window_apply(emg, sr, burst_window_s, hop, rms)
  n_mini <- floor(length(emg) / sr / mini_epoch_s)
  win_mini <- floor(((seq_along(amp) - 1L) * hop + burst_window_s / 2) / mini_epoch_s) + 1L
  by_mini <- split(amp, factor(win_mini, levels = seq_len(n_mini)))
  mini <- vapply(by_mini, function(v) if (!length(v) || mean(is.na(v)) > 0.5) NA_real_ else stats::median(v, na.rm = TRUE), numeric(1))
  names(mini) <- NULL
  mini_start <- (seq_len(n_mini) - 1L) * mini_epoch_s
  mini_ep <- pmin(floor(mini_start / epoch_s) + 1L, n_epochs)
  mini_stage <- stage[mini_ep]
  excluded <- rep(FALSE, n_mini)
  if (!is.null(ex) && nrow(ex)) {
    excluded <- vapply(seq_len(n_mini), function(i) {
      any(ex$start_s < mini_start[i] + mini_epoch_s & ex$end_s > mini_start[i])
    }, logical(1))
  }

  if (is.null(background_uv)) {
    nr <- mini_stage %in% nrem_stages & !is.na(mini) & !excluded
    if (!any(nr)) {
      cli::cli_abort("No NREM mini-epochs to estimate the background EMG from; give {.arg background_uv}.")
    }
    background_uv <- stats::quantile(mini[nr], background_quantile, names = FALSE)
  }

  # bursts: stretches of the short-window amplitude at phasic_ratio times the background
  runs <- .true_runs(!is.na(amp) & amp >= phasic_ratio * background_uv)
  dur  <- (runs$last - runs$first) * hop + burst_window_s
  ok   <- dur >= burst_s[1L] & dur <= burst_s[2L]
  centre <- ((runs$first[ok] + runs$last[ok]) / 2 - 1) * hop + burst_window_s / 2
  burst_mini <- unique(pmin(floor(centre / mini_epoch_s) + 1L, n_mini))
  phasic <- seq_len(n_mini) %in% burst_mini
  tonic  <- !is.na(mini) & mini >= tonic_ratio * background_uv

  valid <- mini_stage %in% "REM" & !excluded & !is.na(mini)
  rem_ep <- which(stage %in% "REM")
  rows <- lapply(rem_ep, function(e) {
    m <- valid & mini_ep == e
    nm <- sum(m); np <- sum(m & phasic); nt <- sum(m & tonic)
    tibble::tibble(epoch = as.integer(e), n_mini = nm, n_phasic = np, n_tonic = nt,
                   tonic_epoch  = nm > 0 && nt / nm >= tonic_fraction,
                   phasic_epoch = nm > 0 && np / nm >= phasic_epoch_fraction)
  })
  epochs <- if (length(rows)) do.call(rbind, rows) else
    tibble::tibble(epoch = integer(), n_mini = integer(), n_phasic = integer(), n_tonic = integer(),
                   tonic_epoch = logical(), phasic_epoch = logical())
  epochs$rswa_epoch <- epochs$tonic_epoch | epochs$phasic_epoch

  tot <- sum(valid)
  pct <- function(k, n) if (n > 0) 100 * k / n else NA_real_
  ne <- sum(epochs$n_mini > 0)
  summary <- tibble::tibble(
    background_uv = background_uv, rem_epochs = length(rem_ep), rem_minutes = length(rem_ep) * epoch_s / 60,
    n_mini = as.integer(tot),
    pct_phasic_mini = pct(sum(valid & phasic), tot),
    pct_tonic_mini  = pct(sum(valid & tonic), tot),
    pct_any_mini    = pct(sum(valid & (phasic | tonic)), tot),
    pct_tonic_epochs  = pct(sum(epochs$tonic_epoch), ne),
    pct_phasic_epochs = pct(sum(epochs$phasic_epoch), ne),
    pct_rswa_epochs   = pct(sum(epochs$rswa_epoch), ne)
  )
  rlang::inform(
    "`compute_rswa()` is experimental: its agreement with visual scoring has not been measured.",
    .frequency = "once", .frequency_id = "mrpheus_compute_rswa_unvalidated"
  )
  cli::cli_alert_success("RSWA in {signif(summary$pct_rswa_epochs, 3)}% of {ne} REM epoch{?s}.")
  list(epochs = epochs, summary = summary)
}

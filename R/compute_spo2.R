#' Per-epoch SpO2 statistics, with dropouts left out
#'
#' Summarises an oximetry channel epoch by epoch: how many samples are valid,
#' and their mean, minimum and maximum and the number below a threshold. The
#' result is computed once and then summarised over any window and hypnogram
#' with [mrpheus::summarise_spo2()].
#'
#' A sample is a dropout when it is `NA` or outside `range`. An epoch has valid
#' SpO2 when more than `valid_share` of its samples are not dropouts; its
#' statistics are over its non-dropout samples, and an epoch without any has
#' `NA`. Flat runs are not treated as dropouts, because SpO2 legitimately sits
#' at one value for minutes. A device that holds its last reading during a
#' dropout is therefore not detected. The default range of 50 to 100 percent
#' and the "more than half" rule are choices, not a standard.
#'
#' Values are expected in percent. A signal in fractions (0 to 1) is not
#' rescaled and every sample would be a dropout. Epochs are taken from
#' `psg$epochs`, as `prepare_psg()` made them.
#'
#' @param psg An `mrpheus_psg` object from [mrpheus::prepare_psg()].
#' @param spo2_channel Character. SpO2 channel label.
#' @param range Numeric vector of length 2. Valid range in percent. Default
#'   `c(50, 100)`. Narrow it to the channel's physical range when the header
#'   gives a narrower one.
#' @param valid_share Numeric. An epoch is valid when more than this share of
#'   its samples are valid. Default `0.5`.
#' @param below Numeric. Samples strictly below this value are counted in
#'   `n_below`. Default `90`.
#'
#' @return A tibble with one row per epoch: `epoch`, `n_samples` (samples in
#'   the epoch), `n_valid`, `valid` (logical), `mean`, `min`, `max` (over the
#'   valid samples) and `n_below`. The attributes `epoch_s`, `spo2_channel` and
#'   `range` are set.
#'
#' @seealso [mrpheus::summarise_spo2()]
#'
#' @examples
#' \dontrun{
#' psg <- prepare_psg(read_edf("data/psg_001.edf"))
#' sp  <- compute_spo2(psg, "SpO2")
#' summarise_spo2(sp, stage = stages$stage)
#' }
#'
#' @export
compute_spo2 <- function(psg,
                         spo2_channel,
                         range       = c(50, 100),
                         valid_share = 0.5,
                         below       = 90) {
  stopifnot(
    inherits(psg, "mrpheus_psg"),
    is.character(spo2_channel), length(spo2_channel) == 1L,
    is.numeric(range), length(range) == 2L,
    is.numeric(valid_share), length(valid_share) == 1L,
    is.numeric(below), length(below) == 1L
  )
  if (!spo2_channel %in% psg$channel_map$label) {
    cli::cli_abort("Channel {.val {spo2_channel}} is not in the channel map of {.arg psg}.")
  }
  n <- psg$n_epochs
  if (is.null(psg$epochs) || n < 1L || length(psg$epochs) != n) {
    cli::cli_abort("{.arg psg} has no epochs. Use {.fn prepare_psg} to make them.")
  }
  spe <- length(psg$epochs[[1L]][[spo2_channel]])
  if (spe < 1L) {
    cli::cli_abort("Channel {.val {spo2_channel}} has no samples in the epochs of {.arg psg}.")
  }

  M  <- matrix(unlist(lapply(psg$epochs, function(e) e[[spo2_channel]]), use.names = FALSE),
               nrow = spe)
  ok <- !is.na(M) & M >= range[1L] & M <= range[2L]
  M[!ok] <- NA_real_
  n_ok <- colSums(ok)

  by_epoch <- function(f) {
    apply(M, 2L, function(x) if (all(is.na(x))) NA_real_ else f(x, na.rm = TRUE))
  }
  out <- tibble::tibble(
    epoch     = seq_len(n),
    n_samples = spe,
    n_valid   = as.integer(n_ok),
    valid     = n_ok / spe > valid_share,
    mean      = ifelse(n_ok > 0, colSums(M, na.rm = TRUE) / n_ok, NA_real_),
    min       = by_epoch(min),
    max       = by_epoch(max),
    n_below   = as.integer(colSums(M < below, na.rm = TRUE))   # strictly below
  )
  attr(out, "epoch_s")      <- psg$epoch_s
  attr(out, "spo2_channel") <- spo2_channel
  attr(out, "range")        <- range
  out
}

#' Summarise SpO2 over the staged sleep of a window
#'
#' Mean, minimum, maximum and time below a threshold of the SpO2 in the sleep
#' epochs of a window, from the per-epoch result of
#' [mrpheus::compute_spo2()].
#'
#' Only epochs staged as sleep (`sleep_stages`) with valid SpO2 count. Wake
#' epochs and epochs with no stage are left out of the four numbers, and so are
#' sleep epochs without valid SpO2; those are reported in `invalid_min`. The
#' mean is weighted by the number of valid samples. Time below is the number of
#' valid samples below the threshold, divided by the sampling rate, so a
#' partial dropout inside a valid epoch undercounts it slightly. A number with
#' no valid SpO2 behind it is `NA`, never 0; time below is 0 only when there is
#' valid SpO2 and none of it is below the threshold. The device's averaging
#' time changes the minimum and the time below and is not corrected.
#'
#' @param x Output of [mrpheus::compute_spo2()].
#' @param stage A vector of stages, one per epoch in `epochs`.
#' @param epochs Integer vector. The epoch numbers of the window, in the order of
#'   `stage`. Default `NULL`, all epochs of `x`.
#' @param sleep_stages The values of `stage` that are sleep. Default
#'   `c("N1", "N2", "N3", "REM")`; `NA` is never sleep.
#' @param epoch_s Numeric. Epoch length in seconds. Default: the `epoch_s`
#'   attribute of `x`.
#'
#' @return A one-row tibble: `spo2_mean`, `spo2_min`, `spo2_max` (percent),
#'   `t90_min` (minutes below the `below` threshold of
#'   [mrpheus::compute_spo2()], 90 by default) and `invalid_min` (minutes of
#'   sleep without valid SpO2).
#'
#' @seealso [mrpheus::compute_spo2()]
#'
#' @export
summarise_spo2 <- function(x,
                           stage,
                           epochs       = NULL,
                           sleep_stages = c("N1", "N2", "N3", "REM"),
                           epoch_s      = attr(x, "epoch_s")) {
  stopifnot(
    is.data.frame(x),
    all(c("n_samples", "n_valid", "valid", "mean", "min", "max", "n_below") %in% names(x))
  )
  if (is.null(epoch_s)) {
    cli::cli_abort("{.arg epoch_s} is needed: {.arg x} has no {.field epoch_s} attribute.")
  }
  if (is.null(epochs)) epochs <- seq_len(nrow(x))
  if (length(stage) != length(epochs)) {
    cli::cli_abort("{.arg stage} must have one value per epoch in {.arg epochs}.")
  }
  if (anyNA(epochs) || any(epochs < 1L | epochs > nrow(x))) {
    cli::cli_abort("{.arg epochs} must be epoch numbers between 1 and {nrow(x)}.")
  }

  xs     <- x[epochs, ]
  asleep <- stage %in% sleep_stages
  use    <- asleep & xs$valid
  n      <- sum(xs$n_valid[use])

  tibble::tibble(
    spo2_mean   = if (n > 0) sum(xs$mean[use] * xs$n_valid[use]) / n else NA_real_,
    spo2_min    = if (any(use)) min(xs$min[use]) else NA_real_,
    spo2_max    = if (any(use)) max(xs$max[use]) else NA_real_,
    t90_min     = if (any(use)) sum(xs$n_below[use] / xs$n_samples[use]) * epoch_s / 60 else NA_real_,
    invalid_min = sum(asleep & !xs$valid) * epoch_s / 60
  )
}

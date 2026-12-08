# tests/testthat/helper-resp-fixtures.R
#
# Synthetic recordings shared by the tests of detect_apneas(), summarise_ahi(),
# compute_odi(), detect_plms() and compute_hrv_sleep(). Known events in signals
# built here; no real data.

# attach a sampling rate to a signal
.sr <- function(x, s) { attr(x, "sr") <- s; x }

# An mrpheus_psg from named signals (each carries its rate in attr "sr").
.psg_from <- function(sigs, types, n_epochs, epoch_s = 30) {
  epochs <- lapply(seq_len(n_epochs), function(e) {
    lapply(sigs, function(x) {
      p <- epoch_s * attr(x, "sr")
      as.numeric(x[((e - 1) * p + 1):(e * p)])
    })
  })
  cm <- tibble::tibble(
    label = names(sigs), type = types,
    sample_rate = vapply(sigs, function(x) attr(x, "sr"), numeric(1)), bad = FALSE
  )
  structure(list(epochs = epochs, n_epochs = n_epochs, epoch_s = epoch_s, channel_map = cm),
            class = "mrpheus_psg")
}

# a staging tibble with one stage per epoch (recycled)
.stage_tbl <- function(x, n) tibble::tibble(epoch = seq_len(n), stage = rep_len(x, n))

# Breathing at 0.25 Hz, amplitude `base`, with amplitude steps `steps`: a list of
# c(start_s, duration_s, amplitude). Noise sd 0.01.
.breathing <- function(n_epochs, steps = list(), sr = 10, phase = 0, base = 1, seed = 1) {
  set.seed(seed)
  n <- n_epochs * 30 * sr
  t <- (seq_len(n) - 1) / sr
  amp <- rep(base, n)
  for (s in steps) amp[t >= s[1] & t < s[1] + s[2]] <- s[3]
  .sr(amp * sin(2 * pi * 0.25 * t + phase) + stats::rnorm(n, sd = 0.01), sr)
}

# SpO2 at `base` percent with square dips: a list of c(start_s, duration_s, depth).
.spo2 <- function(n_epochs, dips = list(), sr = 1, base = 96) {
  n <- n_epochs * 30 * sr
  t <- (seq_len(n) - 1) / sr
  x <- rep(base, n)
  for (d in dips) x[t >= d[1] & t < d[1] + d[2]] <- base - d[3]
  .sr(x, sr)
}

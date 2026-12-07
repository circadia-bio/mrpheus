#' Prepare a PSG recording for analysis
#'
#' Takes an `mrpheus_edf` object and segments it into standard epochs,
#' performs a channel inventory (classifying signals by type), and flags
#' channels that appear flat or likely bad. This is the standard entry point
#' before any downstream analyses (spectral, event detection, staging).
#'
#' @param edf An `mrpheus_edf` object from [mrpheus::read_edf()].
#' @param epoch_s Numeric. Epoch length in seconds. Default `30` (standard
#'   AASM epoch).
#' @param eeg_pattern Character. Regex pattern to identify EEG channels (the label
#'   `"EEG"` or a 10-20 electrode name; reference electrodes such as `A1` and `A2`
#'   are not matched). Default `"EEG|C3|C4|F3|F4|O1|O2|Fpz|Pz|Fp1|Fp2|Fz|Cz|P3|P4|F7|F8|T3|T4|T5|T6|T7|T8|P7|P8"`.
#' @param eog_pattern Character. Regex pattern to identify EOG channels (the
#'   label `"EOG"`, `"ROC"` or `"LOC"`, or the AASM names `E1` and `E2` as whole
#'   words, so `"E1:M2"` matches and `"AE1"` does not). Default
#'   `"EOG|ROC|LOC|(^|[^A-Za-z0-9])E[12]($|[^A-Za-z0-9])"`.
#' @param emg_pattern Character. Regex pattern to identify EMG channels.
#'   Default `"EMG|chin|Chin"`.
#' @param ecg_pattern Character. Regex pattern to identify ECG/EKG channels.
#'   Default `"ECG|EKG"`.
#' @param resp_pattern Character. Regex pattern to identify respiratory channels.
#'   Default `"Thor|Abdo|Flow|SpO2|airflow"`.
#' @param flat_threshold Numeric. Variance below this value flags a channel as
#'   flat/bad. Default `1e-6`.
#' @param airflow_pattern Character. Regex pattern to identify airflow channels
#'   (nasal pressure, thermistor, flow). Default
#'   `"Flow|flow|FLOW|Nasal|nasal|NASAL|nas_pres|Therm|Cannula|New ?Air|NEW ?AIR|New A/F"`.
#' @param spo2_pattern Character. Regex pattern to identify oxygen saturation
#'   channels. Default `"SpO2|SPO2|SaO2|SAO2|spo2|sao2"`.
#' @param effort_pattern Character. Regex pattern to identify respiratory effort
#'   channels (thoracic and abdominal belts, and signals derived from them).
#'   Default `"Thor|THOR|thor|Abdo|ABDO|Chest|Effort|Belt|RIP|SUM|sum"`.
#' @param leg_emg_pattern Character. Regex pattern to identify leg (tibialis)
#'   EMG channels. Default `"Leg|LEG|leg|Tib|PLM"`.
#' @param position_pattern Character. Regex pattern to identify body position
#'   channels. Default `"Pos|POS|pos"`.
#' @param snore_pattern Character. Regex pattern to identify snore and sound
#'   (microphone) channels. Default `"Snor|SNOR|snor|Sound|SOUND"`.
#' @param pulse_pattern Character. Regex pattern to identify pulse, heart rate
#'   or plethysmography channels. Default
#'   `"Pulse|PULSE|Pleth|PLETH|H\\.R|(^|[^A-Za-z])D?HR($|[^A-Za-z])"`. The last
#'   alternative matches `HR` and `DHR` as whole words only.
#'
#' @details
#' A channel gets the first type whose pattern matches its label (matching is
#' case sensitive), in this order: `SPO2`, `EEG`, `EOG`, `LEG_EMG`, `EMG`, `ECG`,
#' `AIRFLOW`, `EFFORT`, `POSITION`, `SNORE`, `PULSE`, `RESP`, and `OTHER` when
#' none matches.
#'
#' `SPO2` comes first because `eeg_pattern` contains `"O2"`, which every
#' common oximetry label (`"SpO2"`, `"SaO2"`) contains too; tested after `EEG`
#' those labels would be typed `EEG`. `LEG_EMG` comes before `EMG` so that a leg
#' EMG label that also contains `"EMG"` (for example `"EMG Leg"`) is typed
#' `LEG_EMG`; [mrpheus::stage_epochs()] takes the first non-bad `EMG` channel as
#' the chin EMG, so it then no longer picks a leg channel. A chin EMG label that
#' contains `"Leg"`, `"LEG"`, `"Tib"` or `"PLM"` needs a changed
#' `leg_emg_pattern`.
#'
#' `RESP` is the fallback: a label that matches `resp_pattern` but none of the
#' patterns above. With the default patterns every label that `resp_pattern`
#' matches is matched by one of them first, so `RESP` is reached only when
#' `resp_pattern` is changed.
#'
#' Channel labels differ between laboratories and datasets, so check
#' `psg$channel_map` after preparing a recording, and pass a changed pattern
#' for any channel that is missing or mistyped. The defaults cover the spellings
#' of several public datasets, for example the SHHS labels `"New Air"`,
#' `"NEW AIR"`, `"NEWAIR"` and `"New A/F"` (airflow), `"H.R."` (heart rate, typed
#' `PULSE`) and `"SaO2"`, and the lower-case labels of the Wisconsin Sleep Cohort
#' (`"spo2"`, `"thorax"`, `"position"`, `"snore"`); the oximeter status channel
#' `"OX STAT"` stays `OTHER`. Matching is case sensitive, so a spelling that is not
#' listed needs to be added to the pattern.
#' A pattern is a regular expression matched anywhere in the label, so a short
#' alternative such as `"Pos"` also matches labels that only contain it; anchor
#' it, for example `"^Position$"`, when that matters.
#'
#' @return A list of class `mrpheus_psg` with components:
#' \describe{
#'   \item{edf}{The original `mrpheus_edf` object.}
#'   \item{epochs}{List. Each element is one epoch (30 s by default), itself a
#'     named list of channel vectors.}
#'   \item{n_epochs}{Integer. Total number of complete epochs.}
#'   \item{epoch_s}{Numeric. Epoch duration in seconds.}
#'   \item{channel_map}{Data frame. Channel label, detected type
#'     (EEG/EOG/EMG/ECG/AIRFLOW/SPO2/EFFORT/LEG_EMG/POSITION/SNORE/PULSE/RESP/OTHER),
#'     sample rate, and `bad` flag.}
#' }
#'
#' @export
#'
#' @examples
#' \dontrun{
#' rec  <- read_edf("data/psg_001.edf")
#' psg  <- prepare_psg(rec)
#' psg$channel_map
#' }
prepare_psg <- function(edf,
                        epoch_s        = 30,
                        eeg_pattern    = "EEG|C3|C4|F3|F4|O1|O2|Fpz|Pz|Fp1|Fp2|Fz|Cz|P3|P4|F7|F8|T3|T4|T5|T6|T7|T8|P7|P8",
                        eog_pattern    = "EOG|ROC|LOC|(^|[^A-Za-z0-9])E[12]($|[^A-Za-z0-9])",
                        emg_pattern    = "EMG|chin|Chin",
                        ecg_pattern    = "ECG|EKG",
                        resp_pattern   = "Thor|Abdo|Flow|SpO2|airflow",
                        flat_threshold = 1e-6,
                        airflow_pattern  = "Flow|flow|FLOW|Nasal|nasal|NASAL|nas_pres|Therm|Cannula|New ?Air|NEW ?AIR|New A/F",
                        spo2_pattern     = "SpO2|SPO2|SaO2|SAO2|spo2|sao2",
                        effort_pattern   = "Thor|THOR|thor|Abdo|ABDO|Chest|Effort|Belt|RIP|SUM|sum",
                        leg_emg_pattern  = "Leg|LEG|leg|Tib|PLM",
                        position_pattern = "Pos|POS|pos",
                        snore_pattern    = "Snor|SNOR|snor|Sound|SOUND",
                        pulse_pattern    = "Pulse|PULSE|Pleth|PLETH|H\\.R|(^|[^A-Za-z])D?HR($|[^A-Za-z])") {
  stopifnot(inherits(edf, "mrpheus_edf"))

  labels <- edf$channels$label
  type <- dplyr::case_when(
    # first: "O2" in eeg_pattern also matches "SpO2", "SaO2" and the like
    grepl(spo2_pattern,     labels, ignore.case = FALSE) ~ "SPO2",
    grepl(eeg_pattern,      labels, ignore.case = FALSE) ~ "EEG",
    grepl(eog_pattern,      labels, ignore.case = FALSE) ~ "EOG",
    grepl(leg_emg_pattern,  labels, ignore.case = FALSE) ~ "LEG_EMG",   # before EMG: "EMG Leg"
    grepl(emg_pattern,      labels, ignore.case = FALSE) ~ "EMG",
    grepl(ecg_pattern,      labels, ignore.case = FALSE) ~ "ECG",
    grepl(airflow_pattern,  labels, ignore.case = FALSE) ~ "AIRFLOW",
    grepl(effort_pattern,   labels, ignore.case = FALSE) ~ "EFFORT",
    grepl(position_pattern, labels, ignore.case = FALSE) ~ "POSITION",
    grepl(snore_pattern,    labels, ignore.case = FALSE) ~ "SNORE",
    grepl(pulse_pattern,    labels, ignore.case = FALSE) ~ "PULSE",
    grepl(resp_pattern,     labels, ignore.case = FALSE) ~ "RESP",
    TRUE                                                 ~ "OTHER"
  )

  bad <- vapply(labels, function(lbl) {
    sig <- edf$signals[[lbl]]$signal
    if (is.null(sig) || length(sig) < 2) return(TRUE)
    var(sig, na.rm = TRUE) < flat_threshold
  }, logical(1))

  if (any(bad)) {
    cli::cli_alert_warning(
      "Flat/bad channels detected: {.val {labels[bad]}}"
    )
  }

  channel_map <- tibble::tibble(
    label       = labels,
    type        = type,
    sample_rate = edf$channels$sample_rate,
    bad         = bad
  )

  ref_label <- labels[type == "EEG" & !bad][1]
  if (is.na(ref_label)) {
    cli::cli_abort("No valid EEG channel found for epoch segmentation.")
  }

  ref_sig           <- edf$signals[[ref_label]]$signal
  ref_sr            <- channel_map$sample_rate[channel_map$label == ref_label]
  samples_per_epoch <- as.integer(round(epoch_s * ref_sr))
  n_epochs          <- floor(length(ref_sig) / samples_per_epoch)

  cli::cli_alert_info(
    "Segmenting into {n_epochs} epochs of {epoch_s} s each."
  )

  epochs <- lapply(seq_len(n_epochs), function(i) {
    lapply(stats::setNames(labels, labels), function(lbl) {
      sig        <- edf$signals[[lbl]]$signal
      sr         <- channel_map$sample_rate[channel_map$label == lbl]
      ep_samples <- as.integer(round(epoch_s * sr))   # whole samples, as the detectors use
      sig[(i - 1L) * ep_samples + seq_len(ep_samples)]
    })
  })

  structure(
    list(
      edf         = edf,
      epochs      = epochs,
      n_epochs    = n_epochs,
      epoch_s     = epoch_s,
      channel_map = channel_map
    ),
    class = "mrpheus_psg"
  )
}

#' @export
print.mrpheus_psg <- function(x, ...) {
  cli::cli_h1("mrpheus PSG")
  cli::cli_inform(c(
    "i" = "Epochs: {x$n_epochs} x {x$epoch_s} s",
    "i" = "Recording: {round(x$n_epochs * x$epoch_s / 3600, 2)} h"
  ))
  print(x$channel_map, ...)
  invisible(x)
}

# The continuous signal of one channel, rebuilt by joining its epochs in order
# (the inverse of the segmentation in prepare_psg()). Stops when the channel is
# missing from an epoch or the epochs do not hold a whole number of samples.
.psg_signal <- function(psg, channel) {
  if (!channel %in% psg$channel_map$label)
    cli::cli_abort("Channel {.val {channel}} is not in the channel map of this recording.")
  sr  <- psg$channel_map$sample_rate[psg$channel_map$label == channel]
  spe <- as.integer(round(psg$epoch_s * sr))
  sig <- unlist(lapply(psg$epochs, function(e) e[[channel]]), use.names = FALSE)
  if (length(sig) != length(psg$epochs) * spe)
    cli::cli_abort("Channel {.val {channel}} is not present, with {spe} samples, in every epoch.")
  sig
}

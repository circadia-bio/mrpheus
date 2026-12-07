# tests/testthat/test-prepare_psg-types.R
#
# Channel typing in prepare_psg(), the airflow default of detect_apneas(), the
# internal signal-rebuild helper, and the behaviour of the three experimental
# stubs. Synthetic recordings only.

# An mrpheus_edf with the given labels: 60 s at 10 Hz, the first label noise
.fake_edf <- function(labels, sr = 10, secs = 60) {
  set.seed(1)
  sigs <- stats::setNames(lapply(labels, function(l) list(signal = stats::rnorm(sr * secs))), labels)
  structure(
    list(signals = sigs,
         channels = tibble::tibble(label = labels, sample_rate = sr),
         duration_s = secs),
    class = "mrpheus_edf"
  )
}
.types <- function(labels, ...) {
  m <- suppressMessages(prepare_psg(.fake_edf(c("EEG C3", labels)), ...))$channel_map
  stats::setNames(m$type, m$label)[labels]
}

# ── the old rules, as they were, for labels that match no new pattern ─────

.old_type <- function(labels, eeg = "EEG|C3|C4|F3|F4|O1|O2|Fpz|Pz", eog = "EOG|ROC|LOC",
                      emg = "EMG|chin|Chin", ecg = "ECG|EKG", resp = "Thor|Abdo|Flow|SpO2|airflow") {
  dplyr::case_when(
    grepl(eeg, labels) ~ "EEG", grepl(eog, labels) ~ "EOG", grepl(emg, labels) ~ "EMG",
    grepl(ecg, labels) ~ "ECG", grepl(resp, labels) ~ "RESP", TRUE ~ "OTHER")
}

test_that("labels that match no new pattern are typed as before", {
  labels <- c("EEG Fpz-Cz", "C4-A1", "EOG horizontal", "ROC", "LOC", "EMG submental", "Chin1",
              "ECG", "EKG II", "Respiration", "Temp rectal", "Marker", "Event marker", "Lights")
  expect_equal(unname(.types(labels)), .old_type(labels))
  # also with the old patterns changed
  expect_equal(unname(.types(labels, resp_pattern = "Respiration", eeg_pattern = "EEG|C4")),
               .old_type(labels, resp = "Respiration", eeg = "EEG|C4"))
})

test_that("the whole result is unchanged for a recording with only old types", {
  edf <- .fake_edf(c("EEG C3", "EOG L", "EMG chin", "ECG"))
  a <- suppressMessages(prepare_psg(edf))
  expect_equal(a$channel_map$type, c("EEG", "EOG", "EMG", "ECG"))
  expect_equal(a$n_epochs, 2L)
  expect_equal(names(a), c("edf", "epochs", "n_epochs", "epoch_s", "channel_map"))
  expect_equal(names(a$channel_map), c("label", "type", "sample_rate", "bad"))
})

test_that("existing positional calls keep their meaning", {
  edf <- .fake_edf(c("EEG C3", "Aux"))
  edf$signals[["EEG C3"]]$signal <- 3 * edf$signals[["EEG C3"]]$signal     # variance about 9; Aux about 1
  # the 8th positional argument is still flat_threshold: 4 flags Aux and not the EEG channel
  expect_message(m <- prepare_psg(edf, 30, "EEG", "EOG", "EMG", "ECG", "Resp", 4)$channel_map, "Aux")
  expect_equal(unname(m$bad), c(FALSE, TRUE))
})

# ── each new type ─────────────────────────────────────────────────────────

test_that("AIRFLOW, SPO2, EFFORT, LEG_EMG, POSITION, SNORE and PULSE are typed", {
  t <- .types(c("Flow", "Airflow", "Nasal Pressure", "Therm", "SpO2", "SaO2", "SAO2",
                "Thorax", "THOR RES", "Abdomen", "ABDO RES", "Leg/L", "LEG 2", "Tib Ant", "Position",
                "POS", "Snore", "SNORE", "Pulse", "Pleth"))
  expect_equal(unname(t), c(rep("AIRFLOW", 4), rep("SPO2", 3), rep("EFFORT", 4), rep("LEG_EMG", 3),
                            rep("POSITION", 2), rep("SNORE", 2), rep("PULSE", 2)))
})

test_that("SHHS channel spellings are typed", {
  t <- .types(c("New Air", "NEW AIR", "NEWAIR", "New A/F", "AIRFLOW", "SaO2", "H.R.", "Thor RES",
                "Abdo RES", "Position", "Light", "OX STAT", "LEG/L", "LEG/R", "EEG(sec)", "EOG(L)"))
  expect_equal(unname(t), c(rep("AIRFLOW", 5), "SPO2", "PULSE", "EFFORT", "EFFORT", "POSITION",
                            "OTHER", "OTHER", "LEG_EMG", "LEG_EMG", "EEG", "EOG"))
})

test_that("labels from the public NSRR montage tables are typed", {
  tbl <- c(
    # SHHS
    "SaO2" = "SPO2", "H.R." = "PULSE", "Thor RES" = "EFFORT", "Abdo RES" = "EFFORT",
    "Position" = "POSITION", "Light" = "OTHER", "OX STAT" = "OTHER", "New Air" = "AIRFLOW",
    "LEG/L" = "LEG_EMG", "EEG(sec)" = "EEG", "EOG(L)" = "EOG", "EMG" = "EMG", "ECG" = "ECG",
    # MESA
    "Therm" = "AIRFLOW", "Pos" = "POSITION", "Pleth" = "PULSE", "OxStatus" = "OTHER", "SpO2" = "SPO2",
    "HR" = "PULSE", "DHR" = "PULSE",
    # CHAT
    "SUM" = "EFFORT", "ECG1" = "ECG", "Lchin" = "EMG", "Cchin" = "EMG", "E1" = "EOG", "E2" = "EOG",
    # Wisconsin Sleep Cohort (lower case)
    "spo2" = "SPO2", "thorax" = "EFFORT", "position" = "POSITION", "snore" = "SNORE", "flow" = "AIRFLOW",
    "nas_pres" = "AIRFLOW", "lleg_r" = "LEG_EMG", "cchin_l" = "EMG", "sum" = "EFFORT",
    "F3_M2" = "EEG", "Fz_M2" = "EEG"
  )
  expect_equal(.types(names(tbl)), tbl)
})

test_that("heart rate matches HR and DHR as whole words, not inside other labels", {
  expect_equal(unname(.types(c("HR", "DHR", "Pulse HR", "THR", "CHRONO", "Abdo RES"))),
               c("PULSE", "PULSE", "PULSE", "OTHER", "OTHER", "EFFORT"))
})

test_that("sound (microphone) channels are SNORE", {
  expect_equal(unname(.types(c("Sound", "SOUND", "Snore", "snore"))), rep("SNORE", 4))
})

test_that("the dot in the heart rate pattern is literal", {
  expect_equal(unname(.types(c("H.R.", "HXR"))), c("PULSE", "OTHER"))
})

test_that("signals derived from the respiratory belts are EFFORT", {
  expect_equal(unname(.types(c("RIP sum", "RIP total", "RIP Thorax"))), rep("EFFORT", 3))
  expect_equal(unname(.types("RIP Flow")), "AIRFLOW")           # flow wins over effort
})

test_that("SpO2 labels are SPO2, not EEG, although eeg_pattern contains 'O2'", {
  expect_true(grepl("EEG|C3|C4|F3|F4|O1|O2|Fpz|Pz", "SpO2"))        # the trap
  expect_equal(unname(.types(c("SpO2", "SaO2", "SPO2"))), rep("SPO2", 3))
  # an EEG label with O2 is still EEG
  expect_equal(unname(.types(c("O2-A1", "EEG O2"))), c("EEG", "EEG"))
})

test_that("a leg EMG label that also contains EMG is LEG_EMG, a chin EMG stays EMG", {
  expect_equal(unname(.types(c("EMG Leg", "Leg EMG", "EMG Tib", "EMG chin", "EMG submental", "EMG"))),
               c("LEG_EMG", "LEG_EMG", "LEG_EMG", "EMG", "EMG", "EMG"))
  # a chin label that contains a leg word needs a narrower leg pattern
  expect_equal(unname(.types("PLM chin EMG")), "LEG_EMG")
  expect_equal(unname(.types("PLM chin EMG", leg_emg_pattern = "Leg")), "EMG")
})

test_that("the older types keep their place ahead of AIRFLOW and the other new ones", {
  expect_equal(unname(.types("ECG Pulse")), "ECG")
  expect_equal(unname(.types("EEG Flow")), "EEG")
})

test_that("the AASM EOG names E1 and E2 are EOG as whole words only", {
  expect_equal(unname(.types(c("E1", "E2", "E1:M2", "E2-M1", "E1_M2", "EOG1", "ROC", "LOC"))), rep("EOG", 8))
  expect_equal(unname(.types(c("AE1", "E10", "E12", "SE2", "E1x"))), rep("OTHER", 5))
  expect_equal(unname(.types("EEG E1")), "EEG")                  # EEG is tested first
})

test_that("10-20 electrode names are EEG, reference electrodes are not", {
  e <- c("Fp1", "Fp2", "Fz", "Cz", "P3", "P4", "F7", "F8", "T3", "T4", "T5", "T6", "T7", "T8", "P7", "P8")
  expect_equal(unname(.types(e)), rep("EEG", length(e)))
  expect_equal(unname(.types(c("A1", "A2", "M1", "M2"))), rep("OTHER", 4))
  expect_equal(unname(.types(c("Fp1:A2", "T3-A1"))), c("EEG", "EEG"))
})

test_that("nasal and oro-nasal flow labels are AIRFLOW", {
  expect_equal(unname(.types(c("Resp oro-nasal", "nasal pressure", "NASAL", "Nasal Pressure"))), rep("AIRFLOW", 4))
})

test_that("RESP is the fallback for a label only resp_pattern matches", {
  expect_equal(unname(.types("Respiration", resp_pattern = "Resp")), "RESP")
  expect_equal(unname(.types(c("Respiration", "Flow"), resp_pattern = "Resp|Flow")), c("RESP", "AIRFLOW"))
  expect_equal(unname(.types("Respiration")), "OTHER")                  # default pattern does not match it
})

test_that("the new pattern arguments change what is matched", {
  expect_equal(unname(.types("Sensor1", airflow_pattern = "Sensor")), "AIRFLOW")
  expect_equal(unname(.types("Sensor1", spo2_pattern = "Sensor")), "SPO2")
  expect_equal(unname(.types("Sensor1", effort_pattern = "Sensor")), "EFFORT")
  expect_equal(unname(.types("Sensor1", leg_emg_pattern = "Sensor")), "LEG_EMG")
  expect_equal(unname(.types("Sensor1", position_pattern = "Sensor")), "POSITION")
  expect_equal(unname(.types("Sensor1", snore_pattern = "Sensor")), "SNORE")
  expect_equal(unname(.types("Sensor1", pulse_pattern = "Sensor")), "PULSE")
  expect_equal(unname(.types("Flow", airflow_pattern = "^$")), "RESP")   # falls to resp_pattern
})

test_that("a hypnos-style call with exact-match patterns types the other channels", {
  edf <- .fake_edf(c("EEG C3", "SpO2", "EOG L"))
  m <- suppressMessages(prepare_psg(edf, eeg_pattern = "^EEG C3$", eog_pattern = "^EOG L$",
                                    emg_pattern = "^$"))$channel_map
  expect_equal(m$type, c("EEG", "SPO2", "EOG"))
})

test_that("compute_spo2() does not depend on the channel type", {
  psg <- suppressMessages(prepare_psg(.fake_edf(c("EEG C3", "SpO2")), epoch_s = 30))
  psg$edf$signals$SpO2$signal[] <- 95
  psg$epochs <- lapply(psg$epochs, function(e) { e$SpO2[] <- 95; e })
  a <- compute_spo2(psg, "SpO2")
  for (ty in c("RESP", "EEG", "OTHER", "SPO2")) {
    psg$channel_map$type[psg$channel_map$label == "SpO2"] <- ty
    expect_equal(compute_spo2(psg, "SpO2"), a)
  }
})

# ── detect_apneas(): default airflow channel ──────────────────────────────

.cm <- function(label, type, bad = FALSE) {
  tibble::tibble(label = label, type = type, sample_rate = 10, bad = bad)
}

test_that("the default airflow channel is AIRFLOW first, then RESP, never SPO2 or EFFORT", {
  d <- mrpheus:::.default_airflow_channel
  expect_equal(d(.cm(c("r", "a", "s"), c("RESP", "AIRFLOW", "SPO2"))), "a")
  expect_equal(d(.cm(c("s", "r"), c("SPO2", "RESP"))), "r")
  expect_equal(d(.cm(c("e", "s"), c("EFFORT", "SPO2"))), NA_character_)
  expect_equal(d(.cm(c("a1", "a2"), c("AIRFLOW", "AIRFLOW"), bad = c(TRUE, FALSE))), "a2")
  expect_equal(d(.cm(c("a", "r"), c("AIRFLOW", "RESP"), bad = c(TRUE, FALSE))), "r")
})

.apnea_psg <- function(cm) {
  structure(list(channel_map = cm, epochs = list(), n_epochs = 0L, epoch_s = 30), class = "mrpheus_psg")
}

test_that("detect_apneas() stops without an AIRFLOW or RESP channel, and stays a stub", {
  expect_error(detect_apneas(.apnea_psg(.cm(c("e", "s"), c("EFFORT", "SPO2")))), "No AIRFLOW or RESP")
  r <- NULL
  expect_message(r <- detect_apneas(.apnea_psg(.cm(c("f", "s"), c("AIRFLOW", "SPO2")))), "stub")
  expect_equal(nrow(r$events), 0L)
  expect_equal(r$summary$n_events, 0L)
  expect_message(detect_apneas(.apnea_psg(.cm("r", "RESP"))), "stub")
  # an explicit channel is used as given
  expect_message(detect_apneas(.apnea_psg(.cm("e", "EFFORT")), airflow_channel = "e"), "stub")
})

# ── the three experimental functions are still stubs ──────────────────────

test_that("compute_odi() and compute_hrv_sleep() still warn and return NA", {
  psg <- .apnea_psg(.cm(c("ECG", "SpO2"), c("ECG", "SPO2")))
  expect_message(o <- compute_odi(psg, "SpO2", tst_hours = 7), "stub")
  expect_true(is.na(o))
  expect_message(h <- compute_hrv_sleep(psg), "stub")
  expect_equal(nrow(h), 1L)
  expect_true(all(is.na(h[c("mean_rr_ms", "sdnn_ms", "rmssd_ms", "lf_power", "hf_power", "lf_hf_ratio")])))
})

# ── .psg_signal() ─────────────────────────────────────────────────────────

test_that(".psg_signal() joins a channel's epochs in order, whatever the other channels", {
  psg <- suppressMessages(prepare_psg(.fake_edf(c("EEG C3", "SpO2")), epoch_s = 30))
  expect_equal(mrpheus:::.psg_signal(psg, "EEG C3"), psg$edf$signals[["EEG C3"]]$signal)
  psg2 <- psg
  psg2$channel_map$sample_rate <- c(10, 1)
  psg2$epochs <- lapply(1:2, function(i) list(`EEG C3` = (i - 1) * 300 + 1:300, SpO2 = c(i, NA, rep(99, 28))))
  expect_equal(mrpheus:::.psg_signal(psg2, "EEG C3"), as.numeric(1:600))
  s <- mrpheus:::.psg_signal(psg2, "SpO2")
  expect_length(s, 60L)
  expect_equal(s[c(1, 2, 31, 32)], c(1, NA, 2, NA))
})

test_that(".psg_signal() stops when the channel is not in every epoch", {
  psg <- suppressMessages(prepare_psg(.fake_edf(c("EEG C3", "SpO2")), epoch_s = 30))
  psg$epochs[[2]]$`EEG C3` <- NULL
  expect_error(mrpheus:::.psg_signal(psg, "EEG C3"), "not present, with 300 samples, in every epoch")
  psg <- suppressMessages(prepare_psg(.fake_edf(c("EEG C3", "SpO2")), epoch_s = 30))
  psg$epochs[[2]]$`EEG C3` <- psg$epochs[[2]]$`EEG C3`[1:299]
  expect_error(mrpheus:::.psg_signal(psg, "EEG C3"), "not present")
})

test_that("compute_spindles() and compute_slow_oscillations() stop with the helper's message", {
  psg <- suppressMessages(prepare_psg(.fake_edf(c("EEG C3")), epoch_s = 30))
  psg$epochs[[2]]$`EEG C3` <- NULL
  expect_error(compute_spindles(psg, channel = "EEG C3"), "not present, with 300 samples")
  expect_error(compute_slow_oscillations(psg, channel = "EEG C3", freq_so = c(0.3, 1.5), transition_hz = 0.2),
               "not present, with 300 samples")
})

# ── epoch segmentation: whole samples per epoch ───────────────────────────

test_that("an epoch holds round(epoch_s * rate) samples, whatever the rounding error in the rate", {
  edf <- .fake_edf(c("EEG C3", "Aux"))
  sr  <- 9.999999999999998                       # 10 Hz with a rounding error
  expect_lt(30 * sr, 300)                         # so 30 * sr is just under 300
  edf$channels$sample_rate <- c(sr, sr)
  psg <- suppressMessages(prepare_psg(edf))
  expect_equal(psg$n_epochs, 2L)
  expect_equal(unique(lengths(lapply(psg$epochs, `[[`, "EEG C3"))), 300L)
  expect_equal(mrpheus:::.psg_signal(psg, "EEG C3"), edf$signals[["EEG C3"]]$signal)
})

test_that("the number of epochs uses the rounded samples per epoch of the EEG channel too", {
  edf <- .fake_edf(c("EEG C3"), sr = 10)
  edf$signals[["EEG C3"]]$signal <- stats::rnorm(1200)
  edf$channels$sample_rate <- 300.4 / 30          # 300.4 samples per 30 s: 300 when rounded
  psg <- suppressMessages(prepare_psg(edf))
  expect_equal(psg$n_epochs, 4L)                  # 1200 / 300, not floor(1200 / 300.4) = 3
  expect_equal(unique(lengths(lapply(psg$epochs, `[[`, "EEG C3"))), 300L)
})

test_that("a rate that gives a fractional number of samples per epoch is rounded, as the detectors do", {
  edf <- .fake_edf(c("EEG C3", "Aux"))
  edf$signals$Aux$signal <- edf$signals$Aux$signal[1:10]
  edf$channels$sample_rate <- c(10, 4.6 / 30)     # 4.6 samples per 30 s epoch: 5 when rounded
  psg <- suppressMessages(prepare_psg(edf))
  expect_equal(unique(lengths(lapply(psg$epochs, `[[`, "Aux"))), 5L)
  expect_equal(mrpheus:::.psg_signal(psg, "Aux"), edf$signals$Aux$signal[1:10])
})

# ── a channel that is not in the channel map ──────────────────────────────

test_that("a channel that is not in the channel map is named in the error, in the helper and both detectors", {
  psg <- suppressMessages(prepare_psg(.fake_edf(c("EEG C3")), epoch_s = 30))
  expect_error(mrpheus:::.psg_signal(psg, "nope"), "not in the channel map")
  expect_error(compute_spindles(psg, channel = "nope"), "not in the channel map")
  expect_error(compute_slow_oscillations(psg, channel = "nope"), "not in the channel map")
})

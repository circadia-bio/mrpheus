# Changelog

## mrpheus 0.3.0 (2026-12)

**Development release.** This version adds many experimental functions
(respiratory events, arousals, limb movements, REM sleep and REM sleep
without atonia, research metrics, HRV by sleep stage). They have been
tested only on synthetic signals and short excerpts of two public
recordings, and have not been validated against expert scoring or other
software. The package needs extensive testing before its output is used
for clinical decisions or published results, and interfaces may change
between versions.

### 📚 Website: use cases on real data

- Six new articles run every function on small excerpts of two open
  PhysioNet recordings (CAP Sleep Database `plm5`; St. Vincent’s / UCD
  Sleep Apnea Database `ucddb002`; both Open Data Commons Attribution
  License), with outputs and figures: ingesting and cleaning a
  recording, staging and spectral analysis, spindles and slow
  oscillations, arousals, REM and limb movements, respiratory events and
  oximetry, and heart rate variability. The excerpts, their attribution
  and the script that builds them (`data-raw/make_sample_data.py`) are
  in `vignettes/articles/data/`, which is not part of the built package.
- Fix:
  [`correct_eog_ica()`](https://mrpheus.circadia-lab.uk/reference/correct_eog_ica.md)
  removed the blink components with the mixing matrix the wrong way
  round (fastICA’s model is `X = S %*% A`, with `A` components by
  channels), so a blink was only partly removed and sometimes from the
  wrong channels. It now removes the components’ own contribution; a
  test on a known blink mixture requires the blink to be gone from every
  channel.

### 🔬 Phase 2 of the PSG metrics roadmap: the research layer (experimental)

Six new functions. All are **experimental and not validated**: they were
written without expert-scored or reference data, their defaults are
untested, and each says so once per session. They are tested on
synthetic signals with known structure (`test-compute_swa.R`,
`test-compute_spindle_density.R`, `test-compute_so_spindle_coupling.R`,
`test-detect_rems.R`, `test-compute_rswa.R` and
`test-compute_hypoxic_burden.R`, with shared builders in
`helper-resp-fixtures.R`), where each rule put back out one at a time
makes a test fail; that checks the code does what it says, not that it
agrees with other tools or with human scoring. The parity-tested
[`compute_spindles()`](https://mrpheus.circadia-lab.uk/reference/compute_spindles.md)
and
[`compute_slow_oscillations()`](https://mrpheus.circadia-lab.uk/reference/compute_slow_oscillations.md)
are unchanged.

- [`compute_swa()`](https://mrpheus.circadia-lab.uk/reference/compute_swa.md):
  slow-wave activity (0.5 to 4 Hz absolute power per epoch, from
  [`compute_band_power()`](https://mrpheus.circadia-lab.uk/reference/compute_band_power.md))
  by stage, by hour since sleep onset, and as a decay across the night:
  the log-linear fit of SWA against time over NREM epochs, as a slope, a
  half-life and an R squared. It is a one-number summary, not a fit of
  the two-process model.
- [`compute_spindle_density()`](https://mrpheus.circadia-lab.uk/reference/compute_spindle_density.md):
  spindles per minute of each stage from the tibble of
  [`compute_spindles()`](https://mrpheus.circadia-lab.uk/reference/compute_spindles.md),
  with a slow and fast split at `split_hz` (default 13.5 Hz, the
  midpoint of that function’s 12 to 15 Hz band; use about 12 Hz with a
  wider detection band).
- [`compute_so_spindle_coupling()`](https://mrpheus.circadia-lab.uk/reference/compute_so_spindle_coupling.md):
  the phase of the slow oscillation (the same FIR band-pass as
  [`compute_slow_oscillations()`](https://mrpheus.circadia-lab.uk/reference/compute_slow_oscillations.md),
  then the Hilbert transform) at each spindle peak, whether the peak is
  inside a detected slow oscillation, and per stage the preferred phase,
  the mean vector length, a Rayleigh test and the share of slow
  oscillations that carry a spindle. Phase 0 is the up state.
- [`detect_rems()`](https://mrpheus.circadia-lab.uk/reference/detect_rems.md):
  rapid eye movements in REM epochs from the EOG (the difference of two
  channels, or one), as swings of at least 50 uV within 0.5 s; the REM
  density per minute and the share of 3 s mini-epochs with a movement
  (phasic REM). Two saccades inside one swing count as one, and blinks
  are not separated.
- [`compute_rswa()`](https://mrpheus.circadia-lab.uk/reference/compute_rswa.md):
  REM sleep without atonia from the chin EMG, in 3 s mini-epochs: phasic
  bursts (0.1 to 5 s at 4 times the background), tonic activity (2 times
  the background, the SINBAR value; 1 is the literal AASM wording), the
  AASM epoch rules (at least 50% of an epoch tonic, at least 5 of 10
  mini-epochs phasic) and the SINBAR percentages. The background is the
  5th percentile of the NREM EMG (as in the STREAM method) or is given.
  Events to exclude, such as arousals, are an argument. Sustained
  activity can also register as phasic when its fluctuations pass the
  phasic level.
- [`compute_hypoxic_burden()`](https://mrpheus.circadia-lab.uk/reference/compute_hypoxic_burden.md):
  the hypoxic burden of Azarbarzin and colleagues (2019) from the events
  of
  [`detect_apneas()`](https://mrpheus.circadia-lab.uk/reference/detect_apneas.md)
  and the SpO2 signal: the area under the pre-event baseline (the
  highest SpO2 in the 100 s before the end of the event) within a search
  window taken from the ensemble average of the SpO2 curves aligned at
  the event end, summed and divided by sleep time. It depends on events
  that are not validated.
- The README, `DESCRIPTION` and the pkgdown reference list them as
  experimental.
- Fix found while writing the tests: the hourly summary of
  [`compute_swa()`](https://mrpheus.circadia-lab.uk/reference/compute_swa.md)
  gave every hour the same minutes and mean, because a column named
  `hour` inside the table call hid the vector of hours; each hour is now
  counted on its own.

### 🫁 Phase 1 of the PSG metrics roadmap, steps 2 to 4: respiratory events, limb movements, HRV (experimental)

All of these are **experimental and not validated**: they were written
without expert-scored recordings, their defaults are untested against
human scoring, and each says so once per session. They are tested on
synthetic signals with known events (`test-detect_apneas.R`,
`test-summarise_ahi.R`, `test-compute_odi.R`, `test-detect_plms.R`,
`test-compute_hrv_sleep.R`, with shared fixtures in
`helper-resp-fixtures.R`), where each rule put back out one at a time
makes a test fail; that checks the code does what it says, not that it
agrees with human scoring. Apart from the tests that pinned the old
stubs (removed), the existing suite is unchanged.

- [`detect_apneas()`](https://mrpheus.circadia-lab.uk/reference/detect_apneas.md)
  is real. It finds apneas (airflow amplitude down at least 90% from
  baseline for at least 10 s) and hypopneas (down at least 30% for at
  least 10 s, with a desaturation or an arousal) on the continuous
  airflow signal. The hypopnea rule is an argument: `"aasm_recommended"`
  (default; 3% desaturation or an arousal) or `"aasm_acceptable"` (4%
  desaturation). With an effort channel, apneas are typed obstructive,
  central or mixed. It takes `arousals` (from
  [`detect_arousals()`](https://mrpheus.circadia-lab.uk/reference/detect_arousals.md)),
  `staging` (wake events are dropped) and an SpO2 channel (the first
  `SPO2` channel by default); every threshold is an argument.
  `desaturation_threshold` now defaults to `NULL`, meaning 3 for the
  recommended rule and 4 for the acceptable one, and the events table
  gains `subtype`, `arousal` and `stage`. An unplugged or saturated
  sensor reads as an apnea.
- New
  [`summarise_ahi()`](https://mrpheus.circadia-lab.uk/reference/summarise_ahi.md)
  gives the AHI for all sleep, NREM and REM, and, with a body position
  channel, by position (supine, non-supine, left, right, prone; the
  position coding is an argument, default the SHHS coding).
  [`compute_ahi()`](https://mrpheus.circadia-lab.uk/reference/compute_ahi.md)
  is unchanged.
- [`compute_odi()`](https://mrpheus.circadia-lab.uk/reference/compute_odi.md)
  is real, from the SpO2 signal (not from the per-epoch output of
  [`compute_spo2()`](https://mrpheus.circadia-lab.uk/reference/compute_spo2.md),
  which is too coarse for desaturations of a few seconds): seconds at
  least `threshold` points below a rolling baseline, joined and limited
  to 10 to 180 s. The AASM manual does not define the ODI, so this is
  the common clinical definition. It returns the ODI with the
  desaturations as the attribute `"events"`, and takes `staging` to
  count sleep only.
- New
  [`detect_plms()`](https://mrpheus.circadia-lab.uk/reference/detect_plms.md)
  finds leg movements on the tibialis EMG (8 uV above rest to start,
  under 2 uV for 0.5 s to end, 0.5 to 10 s long, movements in two legs
  less than 5 s apart counted once) and scores periodic series (at least
  four movements, 5 to 90 s between onsets). Movements near respiratory
  events (`respiratory_events`) and in wake (`staging`) are dropped; the
  PLM index and the PLM-arousal index (with `arousals`) are per hour of
  sleep. The criteria are the AASM ones, as arguments.
- [`compute_hrv_sleep()`](https://mrpheus.circadia-lab.uk/reference/compute_hrv_sleep.md)
  is real. It takes RR intervals from
  [`detect_qrs()`](https://mrpheus.circadia-lab.uk/reference/detect_qrs.md),
  rejects implausible and ectopic-looking intervals, and returns, per
  sleep stage, mean RR and heart rate, SDNN, RMSSD, pNN50 and LF and HF
  power with their ratio (Task Force 1996 definitions; frequency-domain
  values from stretches of one stage of at least 2 minutes, with a
  cubic-spline interpolation to 4 Hz). New columns `n_beats`,
  `mean_hr_bpm` and `pnn50_pct`; new arguments `max_rr_change` and
  `min_segment_s`.
- The README, `DESCRIPTION` and the pkgdown reference say these are
  implemented and experimental.
- Fixes made while writing the tests:
  [`summarise_ahi()`](https://mrpheus.circadia-lab.uk/reference/summarise_ahi.md),
  [`detect_plms()`](https://mrpheus.circadia-lab.uk/reference/detect_plms.md)
  and
  [`detect_apneas()`](https://mrpheus.circadia-lab.uk/reference/detect_apneas.md)
  give a clear message when `events`, `respiratory_events` or `arousals`
  is not the output of the matching function or its events table (it was
  R’s “\$ operator is invalid for atomic vectors”), and the internal
  `.running_median()` no longer returns a stray `k` attribute.

### ⏰ Phase 1 of the PSG metrics roadmap, step 1: `detect_arousals()` (experimental)

- New
  [`detect_arousals()`](https://mrpheus.circadia-lab.uk/reference/detect_arousals.md)
  finds EEG arousals on the continuous signal, after the AASM rule: an
  abrupt shift of EEG frequency in the alpha, theta and/or above-16 Hz
  range but not spindles, lasting at least 3 s, after at least 10 s of
  stable sleep; in REM, with a concurrent rise of submental EMG lasting
  at least 1 s. It returns an events table, the arousal index per hour
  of sleep, and the index by stage. Every threshold is an argument
  (`min_duration_s`, `max_duration_s`, `preceding_sleep_s`,
  `ratio_threshold`, `fast_bands`, `emg_ratio_threshold`, `emg_min_s`
  and the others), and a call with the default `fast_bands` leaves out
  the spindle range (11 to 16 Hz).
- **Experimental, not validated.** It was written without expert-scored
  recordings, so its defaults are untested against human scoring and its
  agreement with them has not been measured; the help page says so and
  the function says so once per session. Not implemented: the AASM
  version 3 recommendation to score arousals just before a transition to
  wake, and the exclusion of artefacts, K-complexes and delta waves.
  Event boundaries are accurate to about half a second.
- Tests: `test-detect_arousals.R` uses synthetic recordings with bursts
  of known length, spindle bursts that must not count, and EMG bursts
  for the REM rule; each rule put back out one at a time makes a test
  fail.

### 🧭 Phase 0 of the PSG metrics roadmap: channel types, event annotations, experimental labels

Groundwork for respiratory, arousal and limb-movement metrics. No
detector is added.

- [`prepare_psg()`](https://mrpheus.circadia-lab.uk/reference/prepare_psg.md)
  types seven more kinds of channel: `AIRFLOW`, `SPO2`, `EFFORT`,
  `LEG_EMG`, `POSITION`, `SNORE` and `PULSE`, each with a pattern
  argument (`airflow_pattern`, `spo2_pattern`, `effort_pattern`,
  `leg_emg_pattern`, `position_pattern`, `snore_pattern`,
  `pulse_pattern`; they follow `flat_threshold`, so positional calls are
  unaffected). The defaults also match spellings from public datasets
  (checked against the montage tables of SHHS, MESA, CHAT and WSC, not
  against real files): `"New Air"`, `"NEW AIR"`, `"NEWAIR"`, `"New A/F"`
  and `"nas_pres"` (airflow); `"H.R."`, `"HR"` and `"DHR"` (heart rate,
  `PULSE`; `HR` only as a whole word); `"RIP"`, `"SUM"` and `"sum"` in a
  label (signals derived from the respiratory belts, `EFFORT`); the
  lower-case `"spo2"`, `"thorax"`, `"position"`, `"snore"` and
  `"lleg_r"`; and `"Sound"` or `"SOUND"` (microphone channels, `SNORE`).
  `RESP` stays as the fallback for a label that only `resp_pattern`
  matches; with the default patterns that cannot happen, because every
  label the default `resp_pattern` matches now has a more specific type.
- **`SpO2` was typed EEG, not RESP.** `eeg_pattern` contains `"O2"`,
  which `"SpO2"`, `"SaO2"` and `"SPO2"` contain too, and EEG was tested
  first. `SPO2` is now tested first, so these labels are typed `SPO2`. A
  recording with an oximetry channel no longer has it in the default EEG
  channels of
  [`compute_band_power()`](https://mrpheus.circadia-lab.uk/reference/compute_band_power.md),
  [`detect_artifacts()`](https://mrpheus.circadia-lab.uk/reference/detect_artifacts.md),
  `correct_eog_*()`,
  [`preprocess_psg()`](https://mrpheus.circadia-lab.uk/reference/preprocess_psg.md)
  and
  [`stage_epochs()`](https://mrpheus.circadia-lab.uk/reference/stage_epochs.md).
- Four more changes to existing types, all in
  [`prepare_psg()`](https://mrpheus.circadia-lab.uk/reference/prepare_psg.md):
  - `LEG_EMG` is tested before `EMG`, so a leg EMG label that also
    contains `"EMG"` (for example `"EMG Leg"`) is typed `LEG_EMG`.
    [`stage_epochs()`](https://mrpheus.circadia-lab.uk/reference/stage_epochs.md)
    takes the first non-bad `EMG` channel as the chin EMG, so it no
    longer picks a leg channel listed before the chin channel. A chin
    EMG label containing `"Leg"`, `"LEG"`, `"Tib"` or `"PLM"` needs a
    changed `leg_emg_pattern`.
  - `eeg_pattern` also matches `Fp1`, `Fp2`, `Fz`, `Cz`, `P3`, `P4`,
    `F7`, `F8`, `T3` to `T8`, `P7` and `P8`, which were typed `OTHER`.
    These channels now join the default EEG channels of the functions
    above,
    [`preprocess_psg()`](https://mrpheus.circadia-lab.uk/reference/preprocess_psg.md)
    band-passes them as EEG, and
    [`stage_epochs()`](https://mrpheus.circadia-lab.uk/reference/stage_epochs.md)
    takes the first EEG channel in the file, which can now be one of
    them. Reference electrodes such as `A1` and `A2` stay `OTHER`.
  - `airflow_pattern` also matches `nasal` and `NASAL`, so a label such
    as Sleep-EDF’s `"Resp oro-nasal"` is `AIRFLOW`; it was `OTHER`.
  - `eog_pattern` also matches the AASM names `E1` and `E2` as whole
    words (`"E1:M2"`, `"E2"`; not `"AE1"` or `"E10"`), which were
    `OTHER`. Recordings that name their EOG channels this way (the CHAT
    and WSC montages do) now have an EOG channel, so
    [`stage_epochs()`](https://mrpheus.circadia-lab.uk/reference/stage_epochs.md)
    uses the EEG and EOG model for them by default, and
    [`preprocess_psg()`](https://mrpheus.circadia-lab.uk/reference/preprocess_psg.md)
    band-passes those channels as EOG.

  Apart from these and the `SPO2` change, a label that matches none of
  the new patterns is typed exactly as before. Calls that pass their own
  `eeg_pattern`, `eog_pattern` and `emg_pattern` (as hypnos does) are
  unaffected by the wider default.
- [`detect_apneas()`](https://mrpheus.circadia-lab.uk/reference/detect_apneas.md)
  takes its default airflow channel from the first non-bad `AIRFLOW`
  channel, else the first non-bad `RESP` channel, and never an `SPO2` or
  `EFFORT` channel. It used to take the first `RESP` channel, which
  could be oximetry or an effort belt.
  [`compute_spo2()`](https://mrpheus.circadia-lab.uk/reference/compute_spo2.md)
  takes its channel explicitly and is unchanged.
- New
  [`read_annotations()`](https://mrpheus.circadia-lab.uk/reference/read_annotations.md):
  scored events from an NSRR annotation XML file or from the annotations
  of an EDF+ file, as a tibble with `onset_s`, `duration_s` and `type`.
  Text is returned as the file gives it; NSRR sleep stage events are
  rows like any other. XML is read with base R, so there is no new
  dependency.
- [`detect_apneas()`](https://mrpheus.circadia-lab.uk/reference/detect_apneas.md),
  [`compute_odi()`](https://mrpheus.circadia-lab.uk/reference/compute_odi.md)
  and
  [`compute_hrv_sleep()`](https://mrpheus.circadia-lab.uk/reference/compute_hrv_sleep.md)
  were marked experimental in the README, `DESCRIPTION`, the pkgdown
  reference and home pages, and their help pages, while they were still
  stubs; they are now implemented (see Phase 1, steps 2 to 4) and stay
  marked experimental because they are not validated.
- Fix:
  [`read_edf()`](https://mrpheus.circadia-lab.uk/reference/read_edf.md)
  asked edfReader for `physicalMinimum`, `physicalMaximum` and
  `prefiltering`, which are named `physicalMin`, `physicalMax` and
  `preFilter`, so `$channels` silently lacked `phys_min`, `phys_max` and
  `prefilter`; they are there now. `$duration_s` was `numeric(0)`
  because it used `hdr$nrOfRecords`, which does not exist; it is now
  `hdr$nRecords * hdr$recordDuration`. The `$channels` documentation
  lists the columns it has (it also named digital min and max, which
  were never there).
- [`read_annotations()`](https://mrpheus.circadia-lab.uk/reference/read_annotations.md)
  and
  [`read_edf()`](https://mrpheus.circadia-lab.uk/reference/read_edf.md)
  say so when a file is empty or has an EDF header they cannot read (and
  [`read_annotations()`](https://mrpheus.circadia-lab.uk/reference/read_annotations.md)
  when an XML file is not XML), instead of failing inside edfReader with
  a message such as “missing value where TRUE/FALSE needed”.
- Fix:
  [`prepare_psg()`](https://mrpheus.circadia-lab.uk/reference/prepare_psg.md)
  cut each epoch with `epoch_s * rate` samples unrounded, which keeps
  `floor(epoch_s * rate)` of them: a rate with a rounding error such as
  9.999999999999998 Hz lost a sample per epoch (299 instead of 300), and
  a rate giving 4.6 samples per epoch gave 4 where the detectors
  expect 5. It now uses `round(epoch_s * rate)` samples, as the
  detectors do, for the epoch count and for every channel. Recordings
  whose epochs hold a whole number of samples are unchanged.
- Fix:
  [`compute_spindles()`](https://mrpheus.circadia-lab.uk/reference/compute_spindles.md),
  [`compute_slow_oscillations()`](https://mrpheus.circadia-lab.uk/reference/compute_slow_oscillations.md)
  and the signal helper say that a channel is not in the channel map,
  instead of failing with “argument is of length zero” or “missing value
  where TRUE/FALSE needed”. The detection code is untouched.
- Fix:
  [`compute_ahi()`](https://mrpheus.circadia-lab.uk/reference/compute_ahi.md)
  counts only events of type `"apnea"` or `"hypopnea"` (every row if the
  table has no `type` column).
- Internal: `.psg_signal()` rebuilds the continuous signal of a channel
  from `psg$epochs`.
  [`compute_spindles()`](https://mrpheus.circadia-lab.uk/reference/compute_spindles.md)
  and
  [`compute_slow_oscillations()`](https://mrpheus.circadia-lab.uk/reference/compute_slow_oscillations.md)
  each had the same lines and now call it; their output and their parity
  tests are unchanged.
- Documentation:
  [`?prepare_psg`](https://mrpheus.circadia-lab.uk/reference/prepare_psg.md)
  describes the order of the rules and how to check and override the
  types; the getting-started vignette lists the types and shows the new
  patterns; the printed channel table in the sleep-staging vignette
  showed `Resp oro-nasal` as `RESP`, which no default gave; it now shows
  `AIRFLOW`, which the new default does.
- Tests: `test-prepare_psg-types.R` (old labels typed as before, each
  new type, the order of the rules, the pattern arguments, the airflow
  default, the three stubs, `.psg_signal()`), `test-read_annotations.R`
  (synthetic NSRR XML in both layouts, a synthetic EDF+ file, and the
  error messages), `test-read_edf.R` (channel table, duration and error
  messages) and `test-compute_ahi.R`; a shared writer for tiny EDF+
  files is in `helper-edfplus.R`. Putting each new rule back out one at
  a time makes a test fail. All fixtures are synthetic.

### 🫁 New functions: `compute_spo2()` and `summarise_spo2()`

SpO2 statistics from an oximetry channel, written for hypnos and usable
on their own.

- `compute_spo2(psg, spo2_channel)` returns one row per epoch: the
  number of valid samples, whether the epoch is valid, the mean, minimum
  and maximum of the valid samples, and the number of samples below 90.
  A sample is a dropout when it is `NA` or outside `range` (default 50
  to 100 percent; narrow it to the header’s physical range if that is
  narrower). An epoch is valid when more than half of its samples are
  not dropouts (`valid_share`). Flat runs are not dropouts, because SpO2
  legitimately stays at one value.
- `summarise_spo2(x, stage, epochs)` summarises that result over a
  window: mean (weighted by valid samples), minimum, maximum, time below
  90 (`t90_min`, strictly below, in minutes from the sampling rate) and
  `invalid_min`, the minutes of sleep without valid SpO2. Only epochs
  staged as sleep (`sleep_stages`) with valid SpO2 count; a number with
  no valid SpO2 behind it is `NA`, not 0.
- The 50 percent floor and the “more than half” rule are choices, not a
  standard. The oximeter’s averaging time is not corrected for.
- `tests/testthat/test-compute_spo2.R`: hand-worked numbers for the
  dropout rules, the boundary at 90, the “more than half” rule, sampling
  rates of 1 and 25 Hz, smaller windows, stage codes and the error
  messages. Putting each of six rules back one at a time makes the tests
  fail.

## mrpheus 0.2.0 (2026-11)

### 🛏️ `stage_epochs()`: now reproduces YASA (results change)

[`stage_epochs()`](https://mrpheus.circadia-lab.uk/reference/stage_epochs.md)
is checked against `yasa.SleepStaging` (YASA 0.8.1, scipy 1.18.1)
feature by feature and probability by probability. Three errors in the
feature code, a missing model selection and a missing precision step are
fixed; on the public night used to check this, the stage is now the same
as YASA’s in every epoch.

- **Channel-specific classifiers.** YASA picks one of eight classifiers
  from the channels given (EEG, EEG + EOG, EEG + EMG, EEG + EOG + EMG,
  each with or without demographics). mrpheus shipped only the EEG +
  EOG + EMG model and filled missing channels with NA. With EOG absent
  that gave 50% accuracy against manual scoring on the test night (YASA:
  83%); with EMG absent it differed from YASA’s EEG + EOG model in 91 of
  780 epochs. All eight are now bundled as
  `inst/models/yasa_<channels>[_demo].txt.gz` (about 3.3 MB each) and
  chosen automatically. New arguments `age` and `male` select the
  `+demo` classifiers; `model_path` now defaults to `NULL` (automatic)
  and accepts `.gz` files. The result carries the classifier as
  `attr(, "classifier")`. Run `data-raw/fetch_yasa_models.py` to create
  the model files; the old `inst/models/yasa_staging.txt` is
  byte-identical to `yasa_eeg_eog_emg` and can be deleted.
- **Single precision.** YASA rounds all features to float32 before
  predicting; mrpheus now does too.
- **Simpson integration for an even number of points.**
  `.scipy_simpson()` used a 3/8-rule variant; scipy (1.13.1 to 1.18.1
  checked, see Caveats) uses Cartwright’s correction on the last
  interval. This changed the 0.4-1 Hz and 1-4 Hz band powers (even point
  counts at 0.2 Hz resolution) and the delta ratios built from them, by
  up to half a standard deviation, and also affects
  [`compute_band_power()`](https://mrpheus.circadia-lab.uk/reference/compute_band_power.md)
  and
  [`compute_temporal_bandpower()`](https://mrpheus.circadia-lab.uk/reference/compute_temporal_bandpower.md)
  wherever a band holds an even number of frequency bins. The old tests
  used linear data, which every Simpson variant integrates exactly, so
  they could not see it.
- **Skewness and kurtosis** standardised with the sample (n - 1)
  standard deviation; YASA uses population central moments. The
  normalised variants cancel the difference, the raw ones (which the
  classifiers also use) did not. A flat epoch now gives `NaN` skew and
  kurtosis, as in YASA.
- **Zero crossings** now follow `antropy.num_zerocross` (`np.signbit`):
  an exact zero is no longer counted as two crossings.

*Measured agreement.* On Sleep-EDF `SC4001E0` (6.5 h, 780 epochs), 100
Hz and 256 Hz inputs, all 16 classifier configurations give the same
stage in every epoch as YASA, with probabilities equal to about 1e-16 in
99.9% of epochs. The exception is the recording’s first and last sample:
the zero-phase FIR filter’s output there is zero by construction and its
sign is floating-point noise (+6e-15 in MNE, -4e-14 here), so one
zero-crossing count can differ by one. Because `robust_scale` uses
whole-column quantiles this shifts every epoch’s normalised value
slightly; the largest probability difference seen was 1e-3, in one epoch
of 12,480. Taking only the zero-crossing features from YASA makes the
probabilities exactly identical (difference 0.0).
`tests/testthat/test-yasa-parity.R` checks all eight classifiers against
a stored YASA reference. The earlier “validated” parity script compared
at MAE 0.01 and skipped 15 edge epochs; that was not parity to float
precision.

*Caveats.* YASA 0.8.1 requires scipy \>= 1.15 (its PyPI metadata).
Measured with YASA 0.8.1 on a synthetic 2 h recording (240 epochs) under
scipy 1.13.1, 1.14.1, 1.15.0, 1.16.3, 1.17.1 and 1.18.1 (numpy 2.5,
pandas 2.3.3; 1.13.1 and 1.14.1 are below YASA’s own requirement and
were run anyway): features and class probabilities are identical on
1.13.1 to 1.17.1; 1.18.1 differs in one zero crossing count in the first
epoch (EMG channel: 577 against 578; the EOG channel also changes),
which moves one probability by up to 1.1e-3 and no stage; band power
agrees to 1e-13 and the events of `sw_detect` and `spindles_detect` to
6e-14. Versions before 1.13 were not tested (YASA 0.8.1 needs numpy \>=
2.2.2, which scipy 1.12 and older do not support), so nothing is claimed
for them. Preprocessing with
[`preprocess_psg()`](https://mrpheus.circadia-lab.uk/reference/preprocess_psg.md)
before staging is not what YASA does and changes the result (84 of 780
epochs on the test night, mostly through the EOG band-pass); stage from
unpreprocessed signals to reproduce YASA.

### 📊 `compute_band_power()`: now follows `yasa.bandpower()` (results change)

The defaults did not match YASA’s, although the help page said they did.
On Sleep-EDF `SC4001E0` (780 epochs, two channels, at 100 and 256 Hz;
YASA 0.8.1) the old defaults differed from `yasa.bandpower()` by a
median of 6 to 12% per band and epoch in absolute power (and in relative
power), with a few epochs far larger. The defaults are now YASA’s, and
the result agrees with `yasa.bandpower()` to about 1e-14 relative in
absolute power and about 1e-12 in relative power (maximum over all
epochs, channels and both sampling rates; also checked against
`yasa.bandpower()` itself on ten epochs).

- **Segment averaging:** the bias-corrected median of scipy
  (`average = "median"`), not the mean. This is the largest single
  difference, about 10% of band power at the median and more than 200%
  at the 99th percentile of epochs.
- **Window:** Hamming, not Hann (about 2%), and the periodic form that
  `scipy.signal.welch` uses. mrpheus built the symmetric form, which
  alone gave up to 0.8% in absolute band power with every other setting
  matched. New argument `window` (`"hamming"` or `"hann"`).
- **`nfft` and `noverlap`** default to `NULL`: the window length
  (YASA’s, scipy’s) and half a window. The old defaults of 1024 and 200
  samples differed from that by about 3% (nfft, at 100 Hz) and 7%
  (overlap, at 256 Hz); 200 samples is half a window only at 100 Hz.
- **Gamma** is 30-40 Hz (YASA’s default bands), not 30-45 Hz.
- **Relative power** is a band’s Simpson integral divided by the PSD
  integral between the lowest and highest band edge, as in YASA, and no
  longer divided by the sum of the band powers. The two are equal when
  the bands tile that range and their edges fall on FFT bins (the new
  defaults), but differed by a median of 0.7% and up to 5.7% at 100 Hz
  with `nfft = 1024`. `total_power` is now that integral (YASA’s
  `TotalAbsPow`), not the sum of the band powers.
- `relative` now defaults to `TRUE`, as YASA’s does (it was `FALSE`);
  use `relative = FALSE` for absolute power.
- The old estimate can be requested with
  `window = "hann", average = "mean", noverlap = 200L, nfft = 1024L` and
  `bands` with gamma `c(30, 45)`, except that the window is now the
  periodic form.

[`compute_temporal_bandpower()`](https://mrpheus.circadia-lab.uk/reference/compute_temporal_bandpower.md)
is unchanged (its output is identical to before): it has no YASA
counterpart, it keeps its own settings (symmetric Hann window, mean,
gamma 30-45 Hz) and agrees with an independent scipy implementation of
the same method to about 1e-13. Its help page no longer says that its
default bands match
[`compute_band_power()`](https://mrpheus.circadia-lab.uk/reference/compute_band_power.md).

`tests/testthat/test-yasa-bandpower-parity.R` compares
[`compute_band_power()`](https://mrpheus.circadia-lab.uk/reference/compute_band_power.md)
with a stored `yasa.bandpower()` reference
(`data-raw/generate_yasa_bandpower_parity_fixture.py`); each of the old
settings above makes it fail, apart from the relative-power definition,
which `test-compute_band_power.R` checks with bands that leave a gap.

The “Parity with YASA” section of the spectral-analysis vignette and the
README wording are rewritten. They described the old settings as
validated, and put the ~0.75% relative-power gap down to floating-point
accumulation; it was the relative-power definition. The vignette now
reports the measured agreement on SC4001E0 (2,650 epochs): at most 8e-15
relative in absolute power and 1e-12 in relative power. The old
validation scripts `data-raw/validate_band_power_parity.R` and
`data-raw/generate_bandpower_reference.py`, which used the old settings,
and their reference and report files (`yasa_reference_bandpower.csv`,
`parity_report_bandpower.csv`, `parity_bandpower.png`) are removed.

### 🌊 `compute_slow_oscillations()`: now reproduces `yasa.sw_detect()` (results change)

The detector is a port of `yasa.sw_detect()` (YASA 0.8.1). On the
Sleep-EDF night `SC4001E0` (Fpz-Cz; 8.8 h at 100 Hz, and a 6.5 h version
at 256 Hz), with a stage mask that cuts through events, it finds the
same events as YASA: the same numbers (2,236 and 1,000), event times
identical to the sample, and amplitudes within about 1e-12 uV. The
previous version, which paired zero crossings, found about 20% fewer
events than YASA on one night (4.7 against 5.9 per NREM minute, from a
Python mirror of it).

- **Filter.** An FIR band-pass equivalent to `mne.filter.filter_data()`
  (Hamming window, zero phase, 0.3-1.5 Hz with 0.2 Hz transition bands)
  is applied to the whole continuous signal, not epoch by epoch, instead
  of a Butterworth cascade. The design equals `mne.filter.create_filter`
  to about 1e-16 (checked at 100, 125, 128, 200, 250, 256, 500 and 512
  Hz) and the filtered signal equals `filter_data` to about 5e-13 uV.
  This also removes the old failure at 256 Hz (“system is
  computationally singular”) and the sample-rate limit of the cascade.
- **Detection.** Peaks of the filtered signal are found as
  `scipy.signal.find_peaks` does (negative peaks with a trough of 40-200
  uV, positive peaks of 10-150 uV) and kept if they lie in the accepted
  epochs. Each negative peak is paired with the closest following
  positive peak, the peak-to-peak amplitude must be 75-350 uV, and the
  durations of the two phases, taken from the zero crossings around the
  peaks, must be 0.3-1.5 s and 0.1-1.0 s. Events that share their start,
  and then their end, with another event are dropped, as in YASA (so two
  negative peaks paired with the same positive peak are both lost). The
  zero-crossing pairing of the old version, and its polarity bug (an
  epoch whose filtered signal started negative returned no events), are
  gone; `detect_so_candidates_cpp()` and its tests are removed.
- **`stages`** are the epochs in which the peaks must lie. As in YASA,
  an event can start or end outside them.
- **Output.** `epoch` is the epoch of the negative peak, and `start_s`
  and `end_s`, relative to it, can lie outside 0-30 s for an event that
  crosses an epoch boundary. New columns: `neg_peak_s`,
  `mid_crossing_s`, `pos_peak_s` (seconds from the start of the first
  epoch) and `slope_uv_s`.
- **Arguments.** `transition_hz` is now the width of both transition
  bands of the FIR filter (default 0.2, as YASA); zero is rejected, so
  the old behaviour can no longer be requested through it. The other
  defaults are YASA’s, as before.
- A channel whose trimmed standard deviation (central 90% of samples) is
  outside 0.1-1000 uV is skipped with a warning, as in YASA.
- Not implemented: YASA’s slow oscillation - spindle coupling and
  `remove_outliers`.
- **Tests.** `tests/testthat/test-yasa-slow-oscillation-parity.R`
  compares the result with stored `yasa.sw_detect()` output on a
  synthetic EEG at 100 and 256 Hz, the filter taps with
  `mne.filter.create_filter`, and the detection with YASA’s own code on
  a crafted signal that reaches its edge cases (plateaus, double-humped
  waves, limits exactly on the boundary, exact zeros)
  (`data-raw/generate_yasa_slow_oscillation_parity_fixture.py`). Putting
  each deviation back one at a time, 11 of 13 make the tests fail; the
  other two change nothing (removing only the shared-end check, and the
  wrap-around of the previous zero crossing before the first one).

### 💤 `compute_spindles()`: now reproduces `yasa.spindles_detect()` (results change)

The detector is a port of `yasa.spindles_detect()` (YASA 0.8.1). On the
Sleep-EDF night `SC4001E0` (Fpz-Cz; 8.8 h at 100 Hz, and a 6.5 h version
at 256 Hz), with a stage mask that cuts through events, it finds the
same spindles as YASA: the same numbers (73 and 78), start and end times
identical to the sample, and every property within about 1e-11. The
previous version (a 11-16 Hz Butterworth band-pass and an RMS threshold
of 1.5 standard deviations, both per epoch, and a Welch peak frequency)
was a different method and had not been compared with YASA.

- **Algorithm.** Two MNE-equivalent FIR filters are applied to the whole
  continuous signal: a broadband (1-30 Hz) and a sigma (12-15 Hz, 1.5 Hz
  transition bands). Three criteria are evaluated at every sample: the
  relative sigma power of a short-time Fourier transform (2 s windows
  every 0.2 s), the moving correlation between the sigma and the
  broadband signal (0.3 s windows) and the moving RMS of the sigma
  signal (threshold: mean plus 1.5 trimmed standard deviations within
  the accepted epochs, at most 10 uV). The number of criteria met is
  smoothed over 0.1 s, events where all are met are kept, events closer
  than 500 ms are merged, and durations of 0.5-2 s are accepted.
- **Arguments.** `freq_spindle` now defaults to `c(12, 15)` (was
  `c(11, 16)`). New: `freq_broad`, `duration_s` (replaces
  `min_duration_s` and `max_duration_s`; the maximum is 2 s, was 3 s),
  `min_distance_ms`, `thresh_rel_pow`, `thresh_corr` and `thresh_rms`
  (replaces `threshold_sd`; `NULL` switches a criterion off).
  `rms_window_s` is removed: the window is fixed at 0.3 s, as in YASA.
- **Output.** `epoch` is the epoch of the first sample and `start_s` /
  `end_s` are relative to it (`end_s` can exceed 30 s). `peak_freq_hz`
  is now the median instantaneous frequency (was the Welch peak) and
  `rms_uv` the RMS of the detrended broadband signal (was the mean RMS
  envelope). New columns: `peak_s`, `amplitude_uv`, `amp_filtered_uv`,
  `abs_power`, `rel_power`, `oscillations`, `symmetry`.
- A channel whose trimmed standard deviation (central 90% of samples) is
  outside 0.1-1000 uV is skipped with a warning, as in YASA.
- Not implemented: YASA’s `multi_only`, `remove_outliers` and spindle -
  slow oscillation coupling. `roll_rms_cpp()` and its tests are removed.
- **FIR filter length.** `.mne_fir_bandpass_design()` rounds the filter
  length up to whole samples, as `mne.filter` does; it had rounded to
  nearest, which gives the same length except at rates where the length
  is not a whole number (for example 125 Hz, 2063 against 2062 taps for
  the slow oscillation filter). Checked against
  `mne.filter.create_filter` for the slow oscillation, spindle broadband
  and sigma filters at 100, 125, 128, 200, 250, 256, 500 and 512 Hz.
- **Tests.** `tests/testthat/test-yasa-spindle-parity.R` compares the
  result with stored `yasa.spindles_detect()` output on a synthetic EEG
  with spindles at 100 and 256 Hz, and at 100 Hz on two variants (strong
  sigma activity in an excluded epoch; the signal times 4), plus YASA’s
  intermediate features (STFT relative power, moving correlation and
  RMS) (`data-raw/generate_yasa_spindle_parity_fixture.py`);
  `test-compute_spindles.R` tests the helpers against scipy and YASA
  values. Putting each of 19 deviations back one at a time makes the
  tests fail in every case; the cap of 10 uV on the RMS threshold is
  caught only by its direct unit test.

### 🔧 Resampler and spectrogram fixes

- **`.mne_fft_resample()` now downsamples.** Staging resamples every
  channel to 100 Hz, so 256 Hz input (a common PSG rate) stopped with
  `only 0's may be mixed with negative subscripts`: the function only
  implemented the upsampling path, and the Sleep-EDF data used so far is
  already at 100 Hz. For a shorter output it now truncates the spectrum
  as MNE’s `_fft_resample` does (Nyquist bin doubled for an even new
  length, bins scaled by `new_len / orig_len`). A Python mirror of the
  new logic differs from `mne.filter.resample` (MNE 1.13.2) by about
  5e-14 on four lengths (7,680 to 460,800 samples). The upsampling code
  is unchanged. Tests: `tests/testthat/test-mne-fft-resample.R`.
- **[`compute_spectrogram()`](https://mrpheus.circadia-lab.uk/reference/compute_spectrogram.md)
  overlap.** The function passed `noverlap` to
  [`gsignal::pwelch()`](https://rdrr.io/pkg/gsignal/man/pwelch.html),
  which has no such argument (it takes `overlap`, a fraction), so the
  call stopped with “unused argument”. It now passes its own `overlap`
  argument (default `0.5`) straight through. The function had no tests;
  `tests/testthat/test-compute_spectrogram.R` adds a synthetic 10 Hz
  check (it runs, returns one row per epoch, and peaks within 0.5 Hz of
  10 Hz).

### 🚀 Performance fixes in `detect_qrs()`

[`detect_qrs()`](https://mrpheus.circadia-lab.uk/reference/detect_qrs.md)
was hanging indefinitely on real recordings (unbounded on a
468,700-sample / ~15.7 min recording at ~500 Hz). Two separate O(n²)
bottlenecks were found and fixed:

- **Peak selection** (`.find_peaks_min_dist()`): was checking every
  candidate peak against every other accepted peak on each iteration —
  fine on toy data, unusable once candidate counts reach the hundreds of
  thousands. Replaced with a binary search
  ([`findInterval()`](https://rdrr.io/r/base/findInterval.html)) against
  a pre-allocated, sorted buffer of accepted peak locations. Note this
  is O(n_candidates log k
  - k²) where k is the final peak count (bounded by physiological heart
    rate, not by recording length), rather than a universal O(n log n) —
    fine here, but worth remembering if this helper is ever reused
    somewhere the output peak count could scale with input size.
- **Moving-average integration** (Stage 4): used
  [`stats::convolve()`](https://rdrr.io/r/stats/convolve.html) for a
  plain boxcar filter. R’s FFT-based convolution can degrade badly
  depending on how the padded length factors for
  [`stats::nextn()`](https://rdrr.io/r/stats/nextn.html), and this was
  the actual bottleneck once the peak-selection fix was in place.
  Replaced with a cumulative-sum boxcar implementation, mathematically
  equivalent to the FFT-based full convolution (verified numerically
  identical, differences on the order of 1e-15) and unconditionally
  O(n).

Combined effect:
[`detect_qrs()`](https://mrpheus.circadia-lab.uk/reference/detect_qrs.md)
on the 468,700-sample recording above now completes in 0.97 seconds
(1855 R-peaks detected, mean HR 118 bpm).

### ✨ New function: `compute_hrv_freq()`

- [`compute_hrv_freq()`](https://mrpheus.circadia-lab.uk/reference/compute_hrv_freq.md)
  — frequency-domain HRV (HF power) locked to each infant’s own
  respiratory rate, rather than the fixed adult-derived HF band
  (0.15–0.4 Hz) that doesn’t apply to neonatal breathing rates (~40–70
  breaths/min at rest). Detects the dominant respiratory frequency
  directly from the physlog’s `resp` channel, resamples the RR-interval
  series via cubic spline, and integrates Welch PSD power in a band
  centered on that detected frequency. Verified against synthetic data:
  exact frequency recovery and correct amplitude-scaling of integrated
  power.
- Fills the gap left by
  [`compute_hrv_sleep()`](https://mrpheus.circadia-lab.uk/reference/compute_hrv_sleep.md),
  which remains a stub expecting staged PSG input (wrong shape for
  physlog data) with its RR-to-HRV step never wired in —
  [`compute_hrv_freq()`](https://mrpheus.circadia-lab.uk/reference/compute_hrv_freq.md)
  is a separate, physlog-shaped path rather than a completion of that
  stub.

### 🧪 Tests

- `test-find-peaks-min-dist.R`: `.find_peaks_min_dist()` against a
  brute-force reference on random and periodic synthetic signals, the
  minimum-distance constraint, tallest-peak-wins tie-breaking (including
  the all-tied flat-signal edge case), and a timing regression guard on
  a large, realistically-smoothed candidate set.
- `test-boxcar-integration.R`: the cumulative-sum boxcar formula against
  `stats::convolve(type = "open")` across several window sizes and
  signal lengths, plus an end-to-end
  [`detect_qrs()`](https://mrpheus.circadia-lab.uk/reference/detect_qrs.md)
  timing smoke test on a synthetic two-minute ECG-like signal.
- `test-compute_hrv_freq.R`: synthetic QRS/respiration generators
  injecting a known respiratory frequency via RSA-modulated RR intervals
  — frequency recovery at two different frequencies, HF power scaling
  with RSA amplitude, band-bounds correctness, the too-few-beats `NA`
  path, and implausible-RR-interval filtering.

All fixtures are fully synthetic — no participant-derived data.

### 🔧 Other changes

- [`compute_hrv_freq_windowed()`](https://mrpheus.circadia-lab.uk/reference/compute_hrv_freq_windowed.md)
  is now exported and has a help page (sliding-window respiration-locked
  HF power; it was in the source without an export).
- `stats` and `utils` are declared in Imports, as `NAMESPACE` already
  imported from them.
- `%||%` is defined inside the package: base R has it only from 4.4.0,
  and the package declares R \>= 4.1.0.
- The package build ignores compiled objects in `src/`, `.zenodo.json`
  and `CITATION.cff`.
- README: the pipeline stages before preprocessing,
  [`compute_temporal_bandpower()`](https://mrpheus.circadia-lab.uk/reference/compute_temporal_bandpower.md)
  is shown with integer stage codes, and the unsourced staging accuracy
  figure is replaced by the measured agreement with YASA.

## mrpheus 0.1.4 (2026-07)

### 🚀 Rcpp hot-path optimisation (staging pipeline + event detection)

Complete C++ hot-path port across the staging and event detection
pipelines, replacing the remaining R-level bottlenecks. `zoo` removed
from Imports.

**Staging pipeline — per-epoch functions** (`src/staging_features.cpp`):

- `nzc_cpp`: zero-crossing count — single O(N) pass replacing
  `sum(diff(sign(x)) != 0)`
- `petrosian_fd_cpp`: local extrema count + log formula — replaces
  `diff` + logical sum
- `hjorth_cpp`: mobility and complexity — single O(N) pass accumulating
  all three variances (x, diff(x), diff(diff(x))) without materialising
  intermediate vectors
- `stat_features_cpp`: std, IQR (type-7 quantile), skewness, excess
  kurtosis — replaces [`sd()`](https://rdrr.io/r/stats/sd.html),
  [`IQR()`](https://rdrr.io/r/stats/IQR.html) (which sorts), and two
  [`mean()`](https://rdrr.io/r/base/mean.html) calls per epoch
- `rowmedian_cpp`: row-wise median of the Welch periodogram matrix —
  eliminates ~750 000 R
  [`median()`](https://rdrr.io/r/stats/median.html) dispatch calls per
  recording (251 freq bins x ~3 000 epochs)
- `roll_right_mean_cpp`: right-aligned partial rolling mean (k=4),
  replacing `zoo::rollapply` for the `_p2min_norm` normalisation step
  (49 calls/recording)
- `robust_scale_cpp`: `(x - median) / (q95 - q5)` with type-7 quantile
  and NA-awareness, replacing
  [`median()`](https://rdrr.io/r/stats/median.html) +
  [`quantile()`](https://rdrr.io/r/stats/quantile.html) for 49
  normalisation calls

**Event detection** (`src/event_detection.cpp`, new file):

- `roll_rms_cpp`: centered rolling RMS replacing `zoo::rollapply` in
  [`compute_spindles()`](https://mrpheus.circadia-lab.uk/reference/compute_spindles.md)
  — processes the full concatenated epoch signal per channel
- `detect_so_candidates_cpp`: zero-crossing scan + duration/amplitude
  filtering for slow oscillation detection, replacing the R
  [`which()`](https://rdrr.io/r/base/which.html) + `lapply` loop in
  [`compute_slow_oscillations()`](https://mrpheus.circadia-lab.uk/reference/compute_slow_oscillations.md)

### 🔧 Other changes

- Fixed a latent bug where the pure-R `vapply` definition of
  `.roll_triang_mean` in the normalisation section was shadowing
  `roll_triang_mean_cpp` on every `load_all()`. Now a single Rcpp-backed
  definition exists.
- Removed `zoo` from Imports — no remaining `zoo::` calls anywhere in
  the package.

### 🧪 Tests

All 371 tests pass. `0 errors | 0 warnings | 0 notes`.

## mrpheus 0.1.3 (2026-07)

### 🩺 PSG preprocessing pipeline

Full preprocessing pipeline from EDF to analysis-ready epochs, matching
the companion Python/MNE notebook workflow.

- [`preprocess_psg()`](https://mrpheus.circadia-lab.uk/reference/preprocess_psg.md)
  — continuous-signal preprocessing pipeline: channel renaming, DC
  removal, powerline notch filter (auto-detected 50/60 Hz + harmonics),
  and channel-type-specific bandpass filtering (EEG/EOG/EMG/ECG).
  Operates on the full continuous signal before re-epoching to avoid
  filter discontinuities at epoch boundaries.
- [`remove_dc()`](https://mrpheus.circadia-lab.uk/reference/remove_dc.md),
  [`detect_powerline()`](https://mrpheus.circadia-lab.uk/reference/detect_powerline.md),
  [`notch_filter()`](https://mrpheus.circadia-lab.uk/reference/notch_filter.md),
  [`bandpass_filter()`](https://mrpheus.circadia-lab.uk/reference/bandpass_filter.md)
  — exported signal-level functions; each operates on a plain numeric
  vector independently of the PSG pipeline.

# Package index

## Ingestion

Read and prepare PSG recordings.

- [`read_edf()`](https://mrpheus.circadia-lab.uk/reference/read_edf.md)
  : Read an EDF or EDF+ recording
- [`prepare_psg()`](https://mrpheus.circadia-lab.uk/reference/prepare_psg.md)
  : Prepare a PSG recording for analysis
- [`preprocess_psg()`](https://mrpheus.circadia-lab.uk/reference/preprocess_psg.md)
  : Preprocess a PSG recording
- [`read_annotations()`](https://mrpheus.circadia-lab.uk/reference/read_annotations.md)
  : Read scored events from NSRR XML or EDF+ annotations

## Signal filtering

Low-level filter functions for physiological signals.

- [`remove_dc()`](https://mrpheus.circadia-lab.uk/reference/remove_dc.md)
  : Remove DC offset from a signal
- [`detect_powerline()`](https://mrpheus.circadia-lab.uk/reference/detect_powerline.md)
  : Auto-detect powerline frequency
- [`notch_filter()`](https://mrpheus.circadia-lab.uk/reference/notch_filter.md)
  : Apply a notch (bandstop) filter to a signal
- [`bandpass_filter()`](https://mrpheus.circadia-lab.uk/reference/bandpass_filter.md)
  : Apply a bandpass filter to a signal

## EOG correction

Remove ocular artefacts from EEG channels.

- [`correct_eog_regression()`](https://mrpheus.circadia-lab.uk/reference/correct_eog_regression.md)
  : Remove EOG artefacts using linear regression
- [`correct_eog_ica()`](https://mrpheus.circadia-lab.uk/reference/correct_eog_ica.md)
  : Remove EOG artefacts using ICA

## Artefacts

Detect and flag artefact epochs.

- [`detect_artifacts()`](https://mrpheus.circadia-lab.uk/reference/detect_artifacts.md)
  : Detect artefact epochs in a PSG recording

## Spectral analysis

Power spectral density and time-frequency representations.

- [`compute_band_power()`](https://mrpheus.circadia-lab.uk/reference/compute_band_power.md)
  : Compute EEG band power per epoch
- [`compute_temporal_bandpower()`](https://mrpheus.circadia-lab.uk/reference/compute_temporal_bandpower.md)
  : Compute temporal band power across a PSG recording
- [`compute_spectrogram()`](https://mrpheus.circadia-lab.uk/reference/compute_spectrogram.md)
  : Compute a time-frequency spectrogram

## Event detection

Automatic detection of sleep microstructure events.

- [`compute_spindles()`](https://mrpheus.circadia-lab.uk/reference/compute_spindles.md)
  : Detect sleep spindles
- [`compute_slow_oscillations()`](https://mrpheus.circadia-lab.uk/reference/compute_slow_oscillations.md)
  : Detect slow oscillations
- [`detect_arousals()`](https://mrpheus.circadia-lab.uk/reference/detect_arousals.md)
  : Detect EEG arousals
- [`detect_plms()`](https://mrpheus.circadia-lab.uk/reference/detect_plms.md)
  : Detect leg movements and periodic limb movements in sleep

## Research metrics

Slow-wave activity and its decay, spindle density, slow oscillation and
spindle coupling, rapid eye movements, REM sleep without atonia and
hypoxic burden. Experimental: none of these is validated against expert
scoring.

- [`compute_swa()`](https://mrpheus.circadia-lab.uk/reference/compute_swa.md)
  : Slow-wave activity per stage, per hour and its decay across the
  night
- [`compute_spindle_density()`](https://mrpheus.circadia-lab.uk/reference/compute_spindle_density.md)
  : Spindle density by sleep stage, with a fast and slow split
- [`compute_so_spindle_coupling()`](https://mrpheus.circadia-lab.uk/reference/compute_so_spindle_coupling.md)
  : Slow oscillation and spindle coupling
- [`detect_rems()`](https://mrpheus.circadia-lab.uk/reference/detect_rems.md)
  : Detect rapid eye movements and REM density
- [`compute_rswa()`](https://mrpheus.circadia-lab.uk/reference/compute_rswa.md)
  : REM sleep without atonia (RSWA) from the chin EMG
- [`compute_hypoxic_burden()`](https://mrpheus.circadia-lab.uk/reference/compute_hypoxic_burden.md)
  : Sleep apnea-specific hypoxic burden

## Sleep staging

Automatic AASM epoch staging and hypnogram export.

- [`stage_epochs()`](https://mrpheus.circadia-lab.uk/reference/stage_epochs.md)
  : Automatic AASM sleep staging
- [`export_hypnogram()`](https://mrpheus.circadia-lab.uk/reference/export_hypnogram.md)
  : Export a staged hypnogram for use with hypnor

## Respiratory

Apnea/hypopnea detection and respiratory indices. Experimental:
detect_apneas() and compute_odi() are not yet validated against expert
scoring.

- [`detect_apneas()`](https://mrpheus.circadia-lab.uk/reference/detect_apneas.md)
  : Detect respiratory events (apneas and hypopneas)
- [`compute_ahi()`](https://mrpheus.circadia-lab.uk/reference/compute_ahi.md)
  : Compute Apnea-Hypopnea Index (AHI)
- [`compute_odi()`](https://mrpheus.circadia-lab.uk/reference/compute_odi.md)
  : Compute Oxygen Desaturation Index (ODI)
- [`summarise_ahi()`](https://mrpheus.circadia-lab.uk/reference/summarise_ahi.md)
  : AHI by sleep stage and body position

## Oximetry

SpO2 statistics per epoch and over the staged sleep of a window.

- [`compute_spo2()`](https://mrpheus.circadia-lab.uk/reference/compute_spo2.md)
  : Per-epoch SpO2 statistics, with dropouts left out
- [`summarise_spo2()`](https://mrpheus.circadia-lab.uk/reference/summarise_spo2.md)
  : Summarise SpO2 over the staged sleep of a window

## Cardiac

HRV metrics across sleep stages. Experimental: compute_hrv_sleep() is
not yet validated.

- [`compute_hrv_sleep()`](https://mrpheus.circadia-lab.uk/reference/compute_hrv_sleep.md)
  : Compute HRV metrics across sleep stages

## MRI physiology

Philips PMU physiological log processing and cardiac signal analysis.

- [`read_philips_physlog()`](https://mrpheus.circadia-lab.uk/reference/read_philips_physlog.md)
  : Read a Philips MRI Physiological Log File
- [`detect_qrs()`](https://mrpheus.circadia-lab.uk/reference/detect_qrs.md)
  : Detect QRS Complexes in an ECG Signal (Pan-Tompkins Algorithm)
- [`compute_hr_signal()`](https://mrpheus.circadia-lab.uk/reference/compute_hr_signal.md)
  : Compute Instantaneous Heart Rate from R-Peak Indices
- [`compute_hrv_freq()`](https://mrpheus.circadia-lab.uk/reference/compute_hrv_freq.md)
  : Frequency-domain HRV (HF power), locked to each infant's own
  respiratory rate, as a proxy for respiratory sinus arrhythmia (RSA).
- [`compute_hrv_freq_windowed()`](https://mrpheus.circadia-lab.uk/reference/compute_hrv_freq_windowed.md)
  : Time-resolved (sliding-window) respiration-locked HF power.

## Data

Bundled datasets and palettes.

- [`palette_orpheus`](https://mrpheus.circadia-lab.uk/reference/palette_orpheus.md)
  : Orpheus mosaic palette

## Package

Package-level documentation.

- [`mrpheus`](https://mrpheus.circadia-lab.uk/reference/mrpheus-package.md)
  [`mrpheus-package`](https://mrpheus.circadia-lab.uk/reference/mrpheus-package.md)
  : mrpheus: Raw Physiological Signal Analysis for Biological Rhythms
  Research

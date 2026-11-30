# Prepare a PSG recording for analysis

Takes an `mrpheus_edf` object and segments it into standard epochs,
performs a channel inventory (classifying signals by type), and flags
channels that appear flat or likely bad. This is the standard entry
point before any downstream analyses (spectral, event detection,
staging).

## Usage

``` r
prepare_psg(
  edf,
  epoch_s = 30,
  eeg_pattern = "EEG|C3|C4|F3|F4|O1|O2|Fpz|Pz",
  eog_pattern = "EOG|ROC|LOC",
  emg_pattern = "EMG|chin|Chin",
  ecg_pattern = "ECG|EKG",
  resp_pattern = "Thor|Abdo|Flow|SpO2|airflow",
  flat_threshold = 1e-06,
  airflow_pattern = "Flow|flow|FLOW|Nasal|Therm|Cannula",
  spo2_pattern = "SpO2|SPO2|SaO2|SAO2",
  effort_pattern = "Thor|THOR|Abdo|ABDO|Chest|Effort|Belt",
  leg_emg_pattern = "Leg|LEG|Tib|PLM",
  position_pattern = "Pos|POS",
  snore_pattern = "Snor|SNOR",
  pulse_pattern = "Pulse|PULSE|Pleth|PLETH"
)
```

## Arguments

- edf:

  An `mrpheus_edf` object from
  [`read_edf()`](https://mrpheus.circadia-lab.uk/reference/read_edf.md).

- epoch_s:

  Numeric. Epoch length in seconds. Default `30` (standard AASM epoch).

- eeg_pattern:

  Character. Regex pattern to identify EEG channels. Default
  `"EEG|C3|C4|F3|F4|O1|O2|Fpz|Pz"`.

- eog_pattern:

  Character. Regex pattern to identify EOG channels. Default
  `"EOG|ROC|LOC"`.

- emg_pattern:

  Character. Regex pattern to identify EMG channels. Default
  `"EMG|chin|Chin"`.

- ecg_pattern:

  Character. Regex pattern to identify ECG/EKG channels. Default
  `"ECG|EKG"`.

- resp_pattern:

  Character. Regex pattern to identify respiratory channels. Default
  `"Thor|Abdo|Flow|SpO2|airflow"`.

- flat_threshold:

  Numeric. Variance below this value flags a channel as flat/bad.
  Default `1e-6`.

- airflow_pattern:

  Character. Regex pattern to identify airflow channels (nasal pressure,
  thermistor, flow). Default `"Flow|flow|FLOW|Nasal|Therm|Cannula"`.

- spo2_pattern:

  Character. Regex pattern to identify oxygen saturation channels.
  Default `"SpO2|SPO2|SaO2|SAO2"`.

- effort_pattern:

  Character. Regex pattern to identify respiratory effort channels
  (thoracic and abdominal belts). Default
  `"Thor|THOR|Abdo|ABDO|Chest|Effort|Belt"`.

- leg_emg_pattern:

  Character. Regex pattern to identify leg (tibialis) EMG channels.
  Default `"Leg|LEG|Tib|PLM"`.

- position_pattern:

  Character. Regex pattern to identify body position channels. Default
  `"Pos|POS"`.

- snore_pattern:

  Character. Regex pattern to identify snore channels. Default
  `"Snor|SNOR"`.

- pulse_pattern:

  Character. Regex pattern to identify pulse or plethysmography
  channels. Default `"Pulse|PULSE|Pleth|PLETH"`.

## Value

A list of class `mrpheus_psg` with components:

- edf:

  The original `mrpheus_edf` object.

- epochs:

  List. Each element is one epoch (30 s by default), itself a named list
  of channel vectors.

- n_epochs:

  Integer. Total number of complete epochs.

- epoch_s:

  Numeric. Epoch duration in seconds.

- channel_map:

  Data frame. Channel label, detected type
  (EEG/EOG/EMG/ECG/AIRFLOW/SPO2/EFFORT/LEG_EMG/POSITION/SNORE/PULSE/RESP/OTHER),
  sample rate, and `bad` flag.

## Details

A channel gets the first type whose pattern matches its label (matching
is case sensitive), in this order: `SPO2`, `EEG`, `EOG`, `EMG`, `ECG`,
`AIRFLOW`, `EFFORT`, `LEG_EMG`, `POSITION`, `SNORE`, `PULSE`, `RESP`,
and `OTHER` when none matches.

`SPO2` comes first because `eeg_pattern` contains `"O2"`, which every
common oximetry label (`"SpO2"`, `"SaO2"`) contains too; tested after
`EEG` those labels would be typed `EEG`. The four older types keep their
place ahead of the new ones, so a label that matched `EEG`, `EOG`, `EMG`
or `ECG` before still does, with one exception: a label that matches
`spo2_pattern`. In particular a leg EMG label that also matches
`emg_pattern` (for example `"EMG Leg"`) stays `EMG`; give `emg_pattern`
a narrower value, for example `"chin|Chin"`, to have it typed `LEG_EMG`.

`RESP` is the fallback: a label that matches `resp_pattern` but none of
the patterns above. With the default patterns every label that
`resp_pattern` matches is matched by one of them first, so `RESP` is
reached only when `resp_pattern` is changed.

## Examples

``` r
if (FALSE) { # \dontrun{
rec  <- read_edf("data/psg_001.edf")
psg  <- prepare_psg(rec)
psg$channel_map
} # }
```

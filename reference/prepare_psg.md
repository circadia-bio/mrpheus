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
  eeg_pattern =
    "EEG|C3|C4|F3|F4|O1|O2|Fpz|Pz|Fp1|Fp2|Fz|Cz|P3|P4|F7|F8|T3|T4|T5|T6|T7|T8|P7|P8",
  eog_pattern = "EOG|ROC|LOC|(^|[^A-Za-z0-9])E[12]($|[^A-Za-z0-9])",
  emg_pattern = "EMG|chin|Chin",
  ecg_pattern = "ECG|EKG",
  resp_pattern = "Thor|Abdo|Flow|SpO2|airflow",
  flat_threshold = 1e-06,
  airflow_pattern =
    "Flow|flow|FLOW|Nasal|nasal|NASAL|nas_pres|Therm|Cannula|New ?Air|NEW ?AIR|New A/F",
  spo2_pattern = "SpO2|SPO2|SaO2|SAO2|spo2|sao2",
  effort_pattern = "Thor|THOR|thor|Abdo|ABDO|Chest|Effort|Belt|RIP|SUM|sum",
  leg_emg_pattern = "Leg|LEG|leg|Tib|PLM",
  position_pattern = "Pos|POS|pos",
  snore_pattern = "Snor|SNOR|snor|Sound|SOUND",
  pulse_pattern = "Pulse|PULSE|Pleth|PLETH|H\\.R|(^|[^A-Za-z])D?HR($|[^A-Za-z])"
)
```

## Arguments

- edf:

  An `mrpheus_edf` object from
  [`read_edf()`](https://mrpheus.circadia-lab.uk/reference/read_edf.md).

- epoch_s:

  Numeric. Epoch length in seconds. Default `30` (standard AASM epoch).

- eeg_pattern:

  Character. Regex pattern to identify EEG channels (the label `"EEG"`
  or a 10-20 electrode name; reference electrodes such as `A1` and `A2`
  are not matched). Default
  `"EEG|C3|C4|F3|F4|O1|O2|Fpz|Pz|Fp1|Fp2|Fz|Cz|P3|P4|F7|F8|T3|T4|T5|T6|T7|T8|P7|P8"`.

- eog_pattern:

  Character. Regex pattern to identify EOG channels (the label `"EOG"`,
  `"ROC"` or `"LOC"`, or the AASM names `E1` and `E2` as whole words, so
  `"E1:M2"` matches and `"AE1"` does not). Default
  `"EOG|ROC|LOC|(^|[^A-Za-z0-9])E[12]($|[^A-Za-z0-9])"`.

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
  thermistor, flow). Default
  `"Flow|flow|FLOW|Nasal|nasal|NASAL|nas_pres|Therm|Cannula|New ?Air|NEW ?AIR|New A/F"`.

- spo2_pattern:

  Character. Regex pattern to identify oxygen saturation channels.
  Default `"SpO2|SPO2|SaO2|SAO2|spo2|sao2"`.

- effort_pattern:

  Character. Regex pattern to identify respiratory effort channels
  (thoracic and abdominal belts, and signals derived from them). Default
  `"Thor|THOR|thor|Abdo|ABDO|Chest|Effort|Belt|RIP|SUM|sum"`.

- leg_emg_pattern:

  Character. Regex pattern to identify leg (tibialis) EMG channels.
  Default `"Leg|LEG|leg|Tib|PLM"`.

- position_pattern:

  Character. Regex pattern to identify body position channels. Default
  `"Pos|POS|pos"`.

- snore_pattern:

  Character. Regex pattern to identify snore and sound (microphone)
  channels. Default `"Snor|SNOR|snor|Sound|SOUND"`.

- pulse_pattern:

  Character. Regex pattern to identify pulse, heart rate or
  plethysmography channels. Default
  `"Pulse|PULSE|Pleth|PLETH|H\\.R|(^|[^A-Za-z])D?HR($|[^A-Za-z])"`. The
  last alternative matches `HR` and `DHR` as whole words only.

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
is case sensitive), in this order: `SPO2`, `EEG`, `EOG`, `LEG_EMG`,
`EMG`, `ECG`, `AIRFLOW`, `EFFORT`, `POSITION`, `SNORE`, `PULSE`, `RESP`,
and `OTHER` when none matches.

`SPO2` comes first because `eeg_pattern` contains `"O2"`, which every
common oximetry label (`"SpO2"`, `"SaO2"`) contains too; tested after
`EEG` those labels would be typed `EEG`. `LEG_EMG` comes before `EMG` so
that a leg EMG label that also contains `"EMG"` (for example
`"EMG Leg"`) is typed `LEG_EMG`;
[`stage_epochs()`](https://mrpheus.circadia-lab.uk/reference/stage_epochs.md)
takes the first non-bad `EMG` channel as the chin EMG, so it then no
longer picks a leg channel. A chin EMG label that contains `"Leg"`,
`"LEG"`, `"Tib"` or `"PLM"` needs a changed `leg_emg_pattern`.

`RESP` is the fallback: a label that matches `resp_pattern` but none of
the patterns above. With the default patterns every label that
`resp_pattern` matches is matched by one of them first, so `RESP` is
reached only when `resp_pattern` is changed.

Channel labels differ between laboratories and datasets, so check
`psg$channel_map` after preparing a recording, and pass a changed
pattern for any channel that is missing or mistyped. The defaults cover
the spellings of several public datasets, for example the SHHS labels
`"New Air"`, `"NEW AIR"`, `"NEWAIR"` and `"New A/F"` (airflow), `"H.R."`
(heart rate, typed `PULSE`) and `"SaO2"`, and the lower-case labels of
the Wisconsin Sleep Cohort (`"spo2"`, `"thorax"`, `"position"`,
`"snore"`); the oximeter status channel `"OX STAT"` stays `OTHER`.
Matching is case sensitive, so a spelling that is not listed needs to be
added to the pattern. A pattern is a regular expression matched anywhere
in the label, so a short alternative such as `"Pos"` also matches labels
that only contain it; anchor it, for example `"^Position$"`, when that
matters.

## Examples

``` r
if (FALSE) { # \dontrun{
rec  <- read_edf("data/psg_001.edf")
psg  <- prepare_psg(rec)
psg$channel_map
} # }
```

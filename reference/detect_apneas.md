# Detect respiratory events (apneas and hypopneas)

Detects apneas and hypopneas on the continuous airflow signal, following
the AASM scoring rules: an apnea is a drop of at least 90% in airflow
amplitude from the pre-event baseline lasting at least 10 s; a hypopnea
is a drop of at least 30% lasting at least 10 s that is accompanied by
an oxygen desaturation or an arousal. Where an effort channel exists,
apneas are typed obstructive, central or mixed.

## Usage

``` r
detect_apneas(
  psg,
  airflow_channel = NULL,
  spo2_channel = NULL,
  min_duration_s = 10,
  apnea_threshold = 0.9,
  hypopnea_threshold = 0.3,
  desaturation_threshold = NULL,
  effort_channel = NULL,
  arousals = NULL,
  staging = NULL,
  hypopnea_rule = c("aasm_recommended", "aasm_acceptable"),
  window_s = 4,
  step_s = 1,
  baseline_s = 120,
  baseline_quantile = 0.75,
  apnea_share = 0.6,
  merge_gap_s = 2,
  arousal_window_s = 3,
  desaturation_lag_s = 30,
  spo2_range = c(50, 100)
)
```

## Arguments

- psg:

  An `mrpheus_psg` object from
  [`prepare_psg()`](https://mrpheus.circadia-lab.uk/reference/prepare_psg.md).

- airflow_channel:

  Character. Airflow channel label (e.g. nasal pressure or thermistor).
  If `NULL` (default), the first non-bad AIRFLOW channel is used, or
  failing that the first non-bad RESP channel. An SPO2 or EFFORT channel
  is never chosen automatically.

- spo2_channel:

  Character or `NULL`. SpO2 channel label. If `NULL` (default), the
  first non-bad SPO2 channel, if there is one.

- min_duration_s:

  Numeric. Minimum event duration in seconds. Default `10`.

- apnea_threshold:

  Numeric. Fractional reduction required for apnea classification.
  Default `0.90`.

- hypopnea_threshold:

  Numeric. Fractional reduction required for hypopnea classification.
  Default `0.30`.

- desaturation_threshold:

  Numeric or `NULL`. SpO2 drop (percentage points) required to confirm a
  hypopnea. If `NULL` (default), 3 for the recommended rule and 4 for
  the acceptable rule.

- effort_channel:

  Character or `NULL`. Respiratory effort channel label. If `NULL`
  (default), the first non-bad EFFORT channel, if there is one.

- arousals:

  Output of
  [`detect_arousals()`](https://mrpheus.circadia-lab.uk/reference/detect_arousals.md)
  (the list or its `events` table) or `NULL`. Used by the recommended
  hypopnea rule.

- staging:

  Tibble from
  [`stage_epochs()`](https://mrpheus.circadia-lab.uk/reference/stage_epochs.md)
  or `NULL`.

- hypopnea_rule:

  Character. `"aasm_recommended"` (default) or `"aasm_acceptable"`.

- window_s, step_s:

  Numeric. Amplitude window and step in seconds. Defaults `4` and `1`.

- baseline_s:

  Numeric. Baseline length in seconds. Default `120`.

- baseline_quantile:

  Numeric. Quantile of the amplitude used as baseline. Default `0.75`.

- apnea_share:

  Numeric. Share of an event's windows that must reach `apnea_threshold`
  for it to be an apnea. Default `0.6`.

- merge_gap_s:

  Numeric. Flagged runs closer than this are joined. Default `2`.

- arousal_window_s:

  Numeric. Seconds after the event end in which an arousal still counts
  as associated. Default `3`.

- desaturation_lag_s:

  Numeric. Seconds after the event end searched for the SpO2 nadir.
  Default `30`.

- spo2_range:

  Numeric vector of length 2. Valid SpO2 range in percent; samples
  outside it are dropouts. Default `c(50, 100)`.

## Value

A list with:

- events:

  Tibble. One row per event: `epoch`, `start_s`, `end_s`, `duration_s`,
  `type` (`"apnea"` / `"hypopnea"`), `subtype` (`"obstructive"`,
  `"central"`, `"mixed"` or `NA`), `desaturation` (percentage points,
  `NA` without SpO2), `arousal` (logical) and `stage` (`NA` without
  `staging`).

- summary:

  Tibble. `n_apneas`, `n_hypopneas`, `n_events`, `n_obstructive`,
  `n_central`, `n_mixed`.

The hypopnea rule used is attached as the attribute `"hypopnea_rule"`.

## Details

**Experimental.** The detector approximates the rules without access to
expert-scored recordings: its thresholds and the amplitude measure are
untested defaults and its agreement with human scoring has not been
measured. An unplugged or saturated sensor reads as an apnea, so check
the airflow channel first.

Airflow amplitude is the root-mean-square of the demeaned signal in
windows of `window_s` seconds every `step_s` seconds. The pre-event
baseline is the `baseline_quantile` quantile of that amplitude over the
`baseline_s` seconds before each window (the upper quartile stands in
for the AASM "stable breathing" level, so frequent events do not drag
the baseline down). A window is flagged when its amplitude is at least
`hypopnea_threshold` below baseline; runs of flagged windows, joined
across gaps up to `merge_gap_s`, that last at least `min_duration_s` are
events. An event is an apnea when at least `apnea_share` of its windows
reach the `apnea_threshold` drop (the AASM wording is "at least 90% of
the event"; the share is lower because the amplitude windows smooth the
edges), otherwise a hypopnea candidate. Event boundaries are the centres
of the first and last flagged window, accurate to about `step_s`.

**Hypopnea rule.** With `"aasm_recommended"` (AASM rule 1A) a hypopnea
needs a desaturation of at least 3 percentage points or an arousal; with
`"aasm_acceptable"` (rule 1B) it needs a desaturation of at least 4
points and arousals are not used. `desaturation_threshold` overrides the
3 or 4. The desaturation is the pre-event SpO2 baseline (the 90th
percentile of valid SpO2 in the `baseline_s` before the event) minus the
lowest valid SpO2 from the event start to `desaturation_lag_s` after its
end. An arousal is associated when it starts from the event start to
`arousal_window_s` after its end. Without an SpO2 channel and without
arousals no hypopnea can be confirmed, and none is scored.

**Apnea type.** With an effort channel, the effort amplitude is compared
with its baseline in the same way: a window with at least 80% reduction
is absent. An apnea with effort absent in its first third and present in
its last third is mixed; one with effort absent in at least
`apnea_share` of its windows is central; otherwise it is obstructive.
Without an effort channel the type is `NA`.

If `staging` is given, events that start in a wake or unscored epoch are
dropped and each event gets its stage. Not implemented: the
flow-limitation and snoring criteria for central hypopneas, and
respiratory effort-related arousals. The rules follow the AASM Manual
for the Scoring of Sleep and Associated Events (version 3, 2023; checked
against the published 2012 to 2014 rules).

## See also

[`compute_ahi()`](https://mrpheus.circadia-lab.uk/reference/compute_ahi.md),
[`summarise_ahi()`](https://mrpheus.circadia-lab.uk/reference/summarise_ahi.md),
[`compute_odi()`](https://mrpheus.circadia-lab.uk/reference/compute_odi.md),
[`detect_arousals()`](https://mrpheus.circadia-lab.uk/reference/detect_arousals.md)

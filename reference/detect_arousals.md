# Detect EEG arousals

Detects arousals on the continuous EEG signal, following the AASM rule:
an abrupt shift of EEG frequency, including alpha, theta and/or
frequencies above 16 Hz but not spindles, lasting at least 3 s, with at
least 10 s of stable sleep before it. In REM sleep an arousal also needs
a concurrent increase of submental EMG lasting at least 1 s.

## Usage

``` r
detect_arousals(
  psg,
  staging,
  eeg_channel = NULL,
  emg_channel = NULL,
  min_duration_s = 3,
  max_duration_s = 15,
  preceding_sleep_s = 10,
  ratio_threshold = 2,
  window_s = 1,
  baseline_s = 60,
  fast_bands = list(c(8, 11), c(16, 30)),
  merge_gap_s = 1,
  rem_requires_emg = TRUE,
  emg_ratio_threshold = 2,
  emg_min_s = 1
)
```

## Arguments

- psg:

  An `mrpheus_psg` object from
  [`prepare_psg()`](https://mrpheus.circadia-lab.uk/reference/prepare_psg.md).

- staging:

  The tibble from
  [`stage_epochs()`](https://mrpheus.circadia-lab.uk/reference/stage_epochs.md)
  (or any tibble with `epoch` and `stage`, stages `W`, `N1`, `N2`, `N3`,
  `REM`, `NA`), one row per epoch.

- eeg_channel:

  Character or `NULL`. EEG channel label. If `NULL` (default), the first
  non-bad EEG channel is used.

- emg_channel:

  Character or `NULL`. Submental EMG channel label. If `NULL` (default),
  the first non-bad EMG channel is used, if there is one.

- min_duration_s:

  Numeric. Minimum arousal duration. Default `3`.

- max_duration_s:

  Numeric. Longer events are dropped, as awakenings. Default `15` (the
  limit of the 1992 ASDA definition).

- preceding_sleep_s:

  Numeric. Sleep needed before an arousal, and between two arousals.
  Default `10`.

- ratio_threshold:

  Numeric. Power, relative to the running median, at which a window is
  flagged. Default `2`.

- window_s:

  Numeric. Window length in seconds. Default `1`.

- baseline_s:

  Numeric. Length of the running median, in seconds. Default `60`.

- fast_bands:

  List of length-2 numeric vectors. Frequency bands (Hz) whose power
  marks an arousal. Default `list(c(8, 11), c(16, 30))`.

- merge_gap_s:

  Numeric. Flagged runs closer than this are joined. Default `1`.

- rem_requires_emg:

  Logical. Require an EMG increase for arousals in REM. Default `TRUE`.

- emg_ratio_threshold:

  Numeric. EMG amplitude, relative to its running median, that counts as
  an increase. Default `2`.

- emg_min_s:

  Numeric. Time the EMG increase must last inside the event. Default
  `1`.

## Value

A list with:

- events:

  Tibble. One row per arousal: `epoch` (of the start), `start_s`,
  `end_s`, `duration_s`, `stage` (at the start).

- summary:

  Tibble with one row: `n_arousals`, `sleep_hours` (epochs staged N1,
  N2, N3 or REM) and `arousal_index` (arousals per hour of sleep).

- by_stage:

  Tibble with `stage`, `n_arousals`, `sleep_hours` and `arousal_index`
  for N1, N2, N3 and REM.

## Details

**Experimental.** The detector is an approximation of the rule, written
without access to expert-scored recordings: its thresholds are untested
defaults and its agreement with human scoring has not been measured.
Treat the output as a screening tool until it has been validated.

The EEG is cut into overlapping windows of `window_s` seconds (hop
`window_s / 2`). In each window the power in `fast_bands` is computed
with a Hann-tapered FFT; the default bands, 8 to 11 Hz and 16 to 30 Hz,
are alpha and beta and leave out the spindle range (11 to 16 Hz). A
window is flagged when that power is at least `ratio_threshold` times
its running median over `baseline_s` seconds. Runs of flagged windows
are turned into events, then:

1.  runs separated by at most `merge_gap_s` are joined;

2.  runs shorter than `min_duration_s` are dropped, before any further
    joining, so that two bursts that are each too short are not scored
    together;

3.  events less than `preceding_sleep_s` apart are joined into one
    event, because a second arousal needs that much sleep between;

4.  an event is dropped if it starts in a wake or unscored epoch, if the
    `preceding_sleep_s` before it are not all in sleep epochs, or if it
    lasts longer than `max_duration_s`;

5.  an event that starts in REM is dropped unless the EMG channel rises:
    the root-mean-square amplitude must reach `emg_ratio_threshold`
    times its running median for at least `emg_min_s` seconds inside the
    event. Without an EMG channel, REM events are dropped when
    `rem_requires_emg` is `TRUE`.

Event boundaries are found from overlapping windows, so they are
accurate to about one hop (`window_s / 2`): an event starts at the
centre of its first flagged window and ends at the centre of its last.
The EMG increase is measured with windows half as long as `emg_min_s`
(at most `window_s`), so that a short burst is not stretched to the
minimum.

Not implemented: the AASM v3 recommendation to score arousals
immediately before a transition to wake, and the exclusion of artefacts,
K-complexes and delta waves. The rules follow the AASM Manual for the
Scoring of Sleep and Associated Events (version 3, 2023; the arousal
text was checked against version 2.1).

## See also

[`stage_epochs()`](https://mrpheus.circadia-lab.uk/reference/stage_epochs.md),
[`compute_slow_oscillations()`](https://mrpheus.circadia-lab.uk/reference/compute_slow_oscillations.md)

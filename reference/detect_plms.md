# Detect leg movements and periodic limb movements in sleep

Detects leg movements (LMs) on the tibialis anterior EMG and scores the
periodic ones, following the AASM rules: an LM starts when the EMG rises
at least 8 uV above its resting level, ends when it has been less than 2
uV above rest for at least 0.5 s, and lasts 0.5 to 10 s; a periodic
series is at least four LMs in a row with 5 to 90 s between their
onsets.

## Usage

``` r
detect_plms(
  psg,
  leg_channels = NULL,
  staging = NULL,
  respiratory_events = NULL,
  arousals = NULL,
  lm_onset_uv = 8,
  lm_end_uv = 2,
  lm_end_min_s = 0.5,
  min_lm_s = 0.5,
  max_lm_s = 10,
  bilateral_gap_s = 5,
  min_interval_s = 5,
  max_interval_s = 90,
  min_series = 4L,
  resp_exclusion_s = 0.5,
  arousal_gap_s = 0.5,
  window_s = 0.2,
  baseline_s = 60
)
```

## Arguments

- psg:

  An `mrpheus_psg` object from
  [`prepare_psg()`](https://mrpheus.circadia-lab.uk/reference/prepare_psg.md).

- leg_channels:

  Character vector or `NULL`. Leg EMG channel labels. If `NULL`
  (default), every non-bad LEG_EMG channel.

- staging:

  Tibble from
  [`stage_epochs()`](https://mrpheus.circadia-lab.uk/reference/stage_epochs.md)
  or `NULL`.

- respiratory_events:

  Output of
  [`detect_apneas()`](https://mrpheus.circadia-lab.uk/reference/detect_apneas.md)
  (the list or its events table) or `NULL`.

- arousals:

  Output of
  [`detect_arousals()`](https://mrpheus.circadia-lab.uk/reference/detect_arousals.md)
  (the list or its events table) or `NULL`.

- lm_onset_uv, lm_end_uv:

  Numeric. EMG rise above rest (uV) that starts a movement and that ends
  it. Defaults `8` and `2`.

- lm_end_min_s:

  Numeric. Time below `lm_end_uv` that ends a movement. Default `0.5`.

- min_lm_s, max_lm_s:

  Numeric. Movement duration limits. Defaults `0.5` and `10`.

- bilateral_gap_s:

  Numeric. Movements in two legs closer than this are one. Default `5`.

- min_interval_s, max_interval_s:

  Numeric. Interval between the onsets of consecutive movements in a
  series. Defaults `5` and `90`.

- min_series:

  Integer. Movements needed for a series. Default `4`.

- resp_exclusion_s:

  Numeric. Margin around respiratory events. Default `0.5`.

- arousal_gap_s:

  Numeric. Maximum gap for an associated arousal. Default `0.5`.

- window_s:

  Numeric. EMG amplitude window in seconds. Default `0.2`.

- baseline_s:

  Numeric. Length of the resting-level running median in seconds.
  Default `60`.

## Value

A list with:

- events:

  Tibble. One row per leg movement: `epoch`, `start_s`, `end_s`,
  `duration_s`, `leg` (channel label, or `"both"`), `plm` (logical),
  `series` (series number or `NA`), `arousal` (logical) and `stage`
  (`NA` without `staging`).

- summary:

  Tibble with one row: `n_lm`, `n_plm`, `n_series`, `sleep_hours`,
  `lm_index`, `plm_index` and `plm_arousal_index` (per hour of sleep).

## Details

**Experimental.** The detector approximates the rules without access to
expert-scored recordings: the EMG amplitude measure and its resting
baseline are untested choices and its agreement with human scoring has
not been measured. The channel must be in microvolts and, ideally,
band-passed (10 to 100 Hz) beforehand.

EMG amplitude is the root-mean-square of the demeaned signal in windows
of `window_s` seconds every `window_s / 2` seconds. The resting level is
the running median of that amplitude over `baseline_s` seconds, so
movements shorter than half that length do not move it. The processing,
per leg and then across legs, is:

1.  a movement is a stretch where the amplitude is at least `lm_end_uv`
    above rest, with breaks shorter than `lm_end_min_s` ignored, that
    contains at least one window `lm_onset_uv` above rest; it starts at
    the first such window;

2.  movements shorter than `min_lm_s` or longer than `max_lm_s` are
    dropped;

3.  movements in different legs that start less than `bilateral_gap_s`
    apart are one movement (leg `"both"`);

4.  movements from `resp_exclusion_s` before to `resp_exclusion_s` after
    a respiratory event (from
    [`detect_apneas()`](https://mrpheus.circadia-lab.uk/reference/detect_apneas.md))
    are dropped;

5.  if `staging` is given, movements that start in a wake or unscored
    epoch are dropped;

6.  a run of at least `min_series` movements, each starting
    `min_interval_s` to `max_interval_s` after the one before, is a
    periodic series, and its movements are periodic limb movements
    (PLMs). A movement outside that interval starts a new run.

A movement is associated with an arousal when an arousal (from
[`detect_arousals()`](https://mrpheus.circadia-lab.uk/reference/detect_arousals.md))
overlaps it or starts or ends within `arousal_gap_s` of it. Indices are
per hour of sleep and need `staging`; without it they are `NA`.

## See also

[`detect_apneas()`](https://mrpheus.circadia-lab.uk/reference/detect_apneas.md),
[`detect_arousals()`](https://mrpheus.circadia-lab.uk/reference/detect_arousals.md)

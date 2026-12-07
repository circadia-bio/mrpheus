# Compute HRV metrics across sleep stages

Extracts R-peak positions from the ECG channel with
[`detect_qrs()`](https://mrpheus.circadia-lab.uk/reference/detect_qrs.md),
computes the standard time- and frequency-domain heart rate variability
(HRV) metrics of the Task Force (1996), and stratifies the results by
sleep stage.

## Usage

``` r
compute_hrv_sleep(
  psg,
  staging = NULL,
  ecg_channel = NULL,
  min_rr_ms = 300,
  max_rr_ms = 2000,
  max_rr_change = 0.2,
  min_segment_s = 120
)
```

## Arguments

- psg:

  An `mrpheus_psg` object from
  [`prepare_psg()`](https://mrpheus.circadia-lab.uk/reference/prepare_psg.md).

- staging:

  Tibble from
  [`stage_epochs()`](https://mrpheus.circadia-lab.uk/reference/stage_epochs.md)
  or `NULL`. If `NULL`, HRV is computed across all epochs without stage
  stratification.

- ecg_channel:

  Character or `NULL`. ECG channel label. If `NULL` (default), the first
  non-bad ECG channel is used.

- min_rr_ms:

  Numeric. Minimum physiologically plausible RR interval (ms). Default
  `300` (200 bpm ceiling).

- max_rr_ms:

  Numeric. Maximum physiologically plausible RR interval (ms). Default
  `2000` (30 bpm floor).

- max_rr_change:

  Numeric. Largest relative difference from the local median interval.
  Default `0.2`.

- min_segment_s:

  Numeric. Shortest stretch of one stage used for the frequency-domain
  metrics. Default `120`.

## Value

A tibble with one row per sleep stage present (`W`, `N1`, `N2`, `N3`,
`REM`), or one row if `staging` is `NULL`:

- stage:

  Character. AASM stage or `"ALL"`.

- n_epochs:

  Integer. Number of epochs in this stage.

- n_beats:

  Integer. Accepted RR intervals.

- mean_rr_ms:

  Numeric. Mean RR interval (ms).

- mean_hr_bpm:

  Numeric. 60000 / mean RR.

- sdnn_ms:

  Numeric. SDNN, the SD of the accepted intervals.

- rmssd_ms:

  Numeric. RMSSD, root mean square of successive differences.

- pnn50_pct:

  Numeric. Percentage of successive differences above 50 ms.

- lf_power:

  Numeric. LF band power (0.04-0.15 Hz, ms^2).

- hf_power:

  Numeric. HF band power (0.15-0.4 Hz, ms^2).

- lf_hf_ratio:

  Numeric. LF/HF ratio.

## Details

**Experimental.** The beat detector, the ectopic-beat filter and the
segment rules are untested defaults and the result has not been compared
with other HRV software. Treat the numbers as a screening summary.

Beat times come from
[`detect_qrs()`](https://mrpheus.circadia-lab.uk/reference/detect_qrs.md);
RR intervals are the differences between consecutive beats. An interval
is rejected when it is outside `min_rr_ms`-`max_rr_ms` or differs from
the median of the five intervals around it by more than `max_rr_change`
(a simple ectopic-beat filter). Time-domain metrics use the accepted
intervals of the stage: mean RR, mean heart rate, SDNN, RMSSD (over
successive accepted pairs) and pNN50, the percentage of successive
differences above 50 ms.

Frequency-domain metrics are computed on stretches of one stage that
last at least `min_segment_s`, because LF needs a few minutes of data.
In each stretch the accepted intervals are interpolated to 4 Hz with a
cubic spline, the linear trend removed, a Hann-tapered periodogram
taken, and the power integrated over the LF (0.04 to 0.15 Hz) and HF
(0.15 to 0.4 Hz) bands, in ms^2. The values for a stage are the means
over its stretches weighted by their number of accepted intervals; a
stage with no stretch long enough gets `NA`. A stretch is used only if
at least 70% of the beats expected in it were accepted.

The stage of a beat is the stage of the epoch it falls in. The ECG must
be a raw or lightly filtered signal;
[`detect_qrs()`](https://mrpheus.circadia-lab.uk/reference/detect_qrs.md)
does its own band-pass.

## References

Task Force of the European Society of Cardiology and the North American
Society of Pacing and Electrophysiology. Heart rate variability:
standards of measurement, physiological interpretation and clinical use.
*Circulation*. 1996;93(5):1043-1065.

## See also

[`detect_qrs()`](https://mrpheus.circadia-lab.uk/reference/detect_qrs.md),
[`compute_hrv_freq()`](https://mrpheus.circadia-lab.uk/reference/compute_hrv_freq.md)

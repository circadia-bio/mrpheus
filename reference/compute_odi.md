# Compute Oxygen Desaturation Index (ODI)

Calculates the ODI, the number of desaturations of at least `threshold`
percentage points per hour of sleep, from the SpO2 signal.

## Usage

``` r
compute_odi(
  psg,
  spo2_channel,
  tst_hours,
  threshold = 3,
  staging = NULL,
  range = c(50, 100),
  baseline_s = 120,
  min_duration_s = 10,
  max_duration_s = 180,
  merge_gap_s = 3
)
```

## Arguments

- psg:

  An `mrpheus_psg` object from
  [`prepare_psg()`](https://mrpheus.circadia-lab.uk/reference/prepare_psg.md).

- spo2_channel:

  Character. SpO2 channel label.

- tst_hours:

  Numeric. Total sleep time in hours.

- threshold:

  Numeric. Desaturation threshold (percentage points). Default `3`.

- staging:

  Tibble from
  [`stage_epochs()`](https://mrpheus.circadia-lab.uk/reference/stage_epochs.md)
  or `NULL`.

- range:

  Numeric vector of length 2. Valid SpO2 range in percent. Default
  `c(50, 100)`.

- baseline_s:

  Numeric. Baseline length in seconds. Default `120`.

- min_duration_s, max_duration_s:

  Numeric. Duration limits in seconds. Defaults `10` and `180`.

- merge_gap_s:

  Numeric. Runs closer than this are joined. Default `3`.

## Value

Numeric scalar. ODI (desaturations per hour). The desaturations are
attached as the attribute `"events"`, a tibble with `start_s`, `end_s`,
`duration_s`, `nadir` and `drop`.

## Details

**Experimental.** The AASM manual does not define the ODI, so the
definition here is the common clinical one, and its agreement with other
scorers has not been measured. The SpO2 samples outside `range` are
dropouts, as in
[`compute_spo2()`](https://mrpheus.circadia-lab.uk/reference/compute_spo2.md);
the signal is reduced to one value per second (the median of the valid
samples), the baseline is the 90th percentile of the valid values over
the `baseline_s` seconds before each second, and a desaturation is a run
of seconds at least `threshold` points below baseline, joined across
gaps up to `merge_gap_s`, that lasts between `min_duration_s` and
`max_duration_s` (longer runs are a change of baseline, not an event).
With `staging`, only desaturations that start in a sleep epoch are
counted.

## See also

[`compute_spo2()`](https://mrpheus.circadia-lab.uk/reference/compute_spo2.md),
[`detect_apneas()`](https://mrpheus.circadia-lab.uk/reference/detect_apneas.md)

# Slow-wave activity per stage, per hour and its decay across the night

Slow-wave activity (SWA) is the EEG power in the slow-wave band, by
default 0.5 to 4 Hz. This function takes the absolute band power of each
epoch from
[`compute_band_power()`](https://mrpheus.circadia-lab.uk/reference/compute_band_power.md)
and summarises it by sleep stage, by hour of sleep, and as a decay
across the night.

## Usage

``` r
compute_swa(
  psg,
  staging,
  channel = NULL,
  band = c(0.5, 4),
  nrem_stages = c("N2", "N3"),
  win_sec = 4,
  min_epochs = 10L
)
```

## Arguments

- psg:

  An `mrpheus_psg` object from
  [`prepare_psg()`](https://mrpheus.circadia-lab.uk/reference/prepare_psg.md).

- staging:

  Tibble from
  [`stage_epochs()`](https://mrpheus.circadia-lab.uk/reference/stage_epochs.md),
  one row per epoch.

- channel:

  Character or `NULL`. EEG channel label. If `NULL` (default), the first
  non-bad EEG channel is used.

- band:

  Numeric vector of length 2. Slow-wave band in Hz. Default `c(0.5, 4)`.

- nrem_stages:

  Character. Stages that count as NREM for the hourly summary and the
  decay. Default `c("N2", "N3")`.

- win_sec:

  Numeric. Welch window length in seconds, passed to
  [`compute_band_power()`](https://mrpheus.circadia-lab.uk/reference/compute_band_power.md).
  Default `4`.

- min_epochs:

  Integer. Fewest NREM epochs for a decay fit. Default `10`.

## Value

A list with:

- epochs:

  Tibble. `epoch`, `stage`, `time_h` (hours since sleep onset, `NA`
  before it) and `swa`.

- by_stage:

  Tibble. `stage` (each stage present, and `"NREM"`), `minutes`,
  `mean_swa` and `median_swa`.

- by_hour:

  Tibble. `hour` (1 is the first hour since sleep onset),
  `nrem_minutes`, `mean_swa` and `relative_to_first` (the mean over the
  mean of the first hour that has NREM).

- decay:

  Tibble with one row: `slope_per_h`, `half_life_h`, `r2`, `n_epochs`.

## Details

**Experimental.** The decay model is a simple log-linear fit and the
result has not been validated against other tools.

The power is the absolute power of `band` in each epoch, in the units of
`compute_band_power(relative = FALSE)`. Time is measured from the start
of the first epoch that is not wake (sleep onset), at the middle of each
epoch.

The decay is the straight-line fit of `log(swa)` against hours since
sleep onset over the epochs in `nrem_stages` that have a positive,
finite power: `slope_per_h` is the change in the natural log of SWA per
hour (negative when SWA falls), `half_life_h` is `log(2) / -slope_per_h`
when the slope is negative (and `NA` otherwise), and `r2` is the
proportion of variance explained. This is a one-number summary of the
fall of SWA across the night, not a fit of the two-process model, which
uses the decay across NREM episodes. At least `min_epochs` epochs are
needed.

## See also

[`compute_band_power()`](https://mrpheus.circadia-lab.uk/reference/compute_band_power.md),
[`stage_epochs()`](https://mrpheus.circadia-lab.uk/reference/stage_epochs.md)

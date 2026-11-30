# Summarise SpO2 over the staged sleep of a window

Mean, minimum, maximum and time below a threshold of the SpO2 in the
sleep epochs of a window, from the per-epoch result of
[`compute_spo2()`](https://mrpheus.circadia-lab.uk/reference/compute_spo2.md).

## Usage

``` r
summarise_spo2(
  x,
  stage,
  epochs = NULL,
  sleep_stages = c("N1", "N2", "N3", "REM"),
  epoch_s = attr(x, "epoch_s")
)
```

## Arguments

- x:

  Output of
  [`compute_spo2()`](https://mrpheus.circadia-lab.uk/reference/compute_spo2.md).

- stage:

  A vector of stages, one per epoch in `epochs`.

- epochs:

  Integer vector. The epoch numbers of the window, in the order of
  `stage`. Default `NULL`, all epochs of `x`.

- sleep_stages:

  The values of `stage` that are sleep. Default
  `c("N1", "N2", "N3", "REM")`; `NA` is never sleep.

- epoch_s:

  Numeric. Epoch length in seconds. Default: the `epoch_s` attribute of
  `x`.

## Value

A one-row tibble: `spo2_mean`, `spo2_min`, `spo2_max` (percent),
`t90_min` (minutes below the `below` threshold of
[`compute_spo2()`](https://mrpheus.circadia-lab.uk/reference/compute_spo2.md),
90 by default) and `invalid_min` (minutes of sleep without valid SpO2).

## Details

Only epochs staged as sleep (`sleep_stages`) with valid SpO2 count. Wake
epochs and epochs with no stage are left out of the four numbers, and so
are sleep epochs without valid SpO2; those are reported in
`invalid_min`. The mean is weighted by the number of valid samples. Time
below is the number of valid samples below the threshold, divided by the
sampling rate, so a partial dropout inside a valid epoch undercounts it
slightly. A number with no valid SpO2 behind it is `NA`, never 0; time
below is 0 only when there is valid SpO2 and none of it is below the
threshold. The device's averaging time changes the minimum and the time
below and is not corrected.

## See also

[`compute_spo2()`](https://mrpheus.circadia-lab.uk/reference/compute_spo2.md)

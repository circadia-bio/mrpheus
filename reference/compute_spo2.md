# Per-epoch SpO2 statistics, with dropouts left out

Summarises an oximetry channel epoch by epoch: how many samples are
valid, and their mean, minimum and maximum and the number below a
threshold. The result is computed once and then summarised over any
window and hypnogram with
[`summarise_spo2()`](https://mrpheus.circadia-lab.uk/reference/summarise_spo2.md).

## Usage

``` r
compute_spo2(
  psg,
  spo2_channel,
  range = c(50, 100),
  valid_share = 0.5,
  below = 90
)
```

## Arguments

- psg:

  An `mrpheus_psg` object from
  [`prepare_psg()`](https://mrpheus.circadia-lab.uk/reference/prepare_psg.md).

- spo2_channel:

  Character. SpO2 channel label.

- range:

  Numeric vector of length 2. Valid range in percent. Default
  `c(50, 100)`. Narrow it to the channel's physical range when the
  header gives a narrower one.

- valid_share:

  Numeric. An epoch is valid when more than this share of its samples
  are valid. Default `0.5`.

- below:

  Numeric. Samples strictly below this value are counted in `n_below`.
  Default `90`.

## Value

A tibble with one row per epoch: `epoch`, `n_samples` (samples in the
epoch), `n_valid`, `valid` (logical), `mean`, `min`, `max` (over the
valid samples) and `n_below`. The attributes `epoch_s`, `spo2_channel`
and `range` are set.

## Details

A sample is a dropout when it is `NA` or outside `range`. An epoch has
valid SpO2 when more than `valid_share` of its samples are not dropouts;
its statistics are over its non-dropout samples, and an epoch without
any has `NA`. Flat runs are not treated as dropouts, because SpO2
legitimately sits at one value for minutes. A device that holds its last
reading during a dropout is therefore not detected. The default range of
50 to 100 percent and the "more than half" rule are choices, not a
standard.

Values are expected in percent. A signal in fractions (0 to 1) is not
rescaled and every sample would be a dropout. Epochs are taken from
`psg$epochs`, as
[`prepare_psg()`](https://mrpheus.circadia-lab.uk/reference/prepare_psg.md)
made them.

## See also

[`summarise_spo2()`](https://mrpheus.circadia-lab.uk/reference/summarise_spo2.md)

## Examples

``` r
if (FALSE) { # \dontrun{
psg <- prepare_psg(read_edf("data/psg_001.edf"))
sp  <- compute_spo2(psg, "SpO2")
summarise_spo2(sp, stage = stages$stage)
} # }
```

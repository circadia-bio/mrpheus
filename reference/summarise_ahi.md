# AHI by sleep stage and body position

Apnea-hypopnea index (apneas and hypopneas per hour) for all sleep, for
NREM and REM, and, when a body position channel is given, for each
position.

## Usage

``` r
summarise_ahi(
  events,
  staging,
  psg = NULL,
  position_channel = NULL,
  position_codes = c(right = 0, left = 1, supine = 2, prone = 3),
  epoch_s = 30
)
```

## Arguments

- events:

  Output of
  [`detect_apneas()`](https://mrpheus.circadia-lab.uk/reference/detect_apneas.md)
  (the list or its events table). Only events of type `"apnea"` or
  `"hypopnea"` are counted.

- staging:

  Tibble from
  [`stage_epochs()`](https://mrpheus.circadia-lab.uk/reference/stage_epochs.md),
  one row per epoch.

- psg:

  An `mrpheus_psg` object. Needed for `position_channel` and for the
  epoch length; otherwise `epoch_s` is used.

- position_channel:

  Character or `NULL`. Body position channel label.

- position_codes:

  Named numeric vector. Values of the position channel for `right`,
  `left`, `supine` and `prone`. Default
  `c(right = 0, left = 1, supine = 2, prone = 3)`.

- epoch_s:

  Numeric. Epoch length in seconds when `psg` is not given. Default
  `30`.

## Value

A tibble with `group` (`"all"`, `"NREM"`, `"REM"` and, with a position
channel, `"supine"`, `"non_supine"`, `"left"`, `"right"`, `"prone"`),
`n_events`, `hours` and `ahi`.

## Details

The hours in each group come from the staging (sleep epochs only; wake
and unscored epochs count in none) and, for positions, from the most
frequent position value in each sleep epoch. Events are assigned to a
stage by their epoch and to a position by the epoch they start in.
`position_codes` defaults to the SHHS coding (0 right, 1 left, 2 supine,
3 prone); other datasets code position differently, so check yours.
Groups with no sleep time have `NA`.

## See also

[`detect_apneas()`](https://mrpheus.circadia-lab.uk/reference/detect_apneas.md),
[`compute_ahi()`](https://mrpheus.circadia-lab.uk/reference/compute_ahi.md)

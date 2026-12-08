# Sleep apnea-specific hypoxic burden

Computes the hypoxic burden of Azarbarzin and colleagues: the area under
the SpO2 curve, between the pre-event baseline and the curve,
accumulated over the respiratory events, divided by sleep time
(percentage points times minutes per hour).

## Usage

``` r
compute_hypoxic_burden(
  psg,
  events,
  tst_hours,
  spo2_channel = NULL,
  baseline_s = 100,
  search_window = NULL,
  ensemble_s = c(-20, 100),
  default_window_s = c(-10, 60),
  range = c(50, 100),
  min_events = 10L,
  min_valid = 0.5
)
```

## Arguments

- psg:

  An `mrpheus_psg` object from
  [`prepare_psg()`](https://mrpheus.circadia-lab.uk/reference/prepare_psg.md).

- events:

  Output of
  [`detect_apneas()`](https://mrpheus.circadia-lab.uk/reference/detect_apneas.md)
  (the list or its events table).

- tst_hours:

  Numeric. Total sleep time in hours.

- spo2_channel:

  Character or `NULL`. SpO2 channel label. If `NULL` (default), the
  first non-bad SPO2 channel.

- baseline_s:

  Numeric. Length of the pre-event baseline window. Default `100`.

- search_window:

  Numeric vector of length 2 or `NULL`. Seconds relative to the end of
  an event over which the area is taken. If `NULL` (default), derived
  from the ensemble average.

- ensemble_s:

  Numeric vector of length 2. Seconds relative to the end of an event
  covered by the ensemble average. Default `c(-20, 100)`.

- default_window_s:

  Numeric vector of length 2. Window used when it cannot be derived.
  Default `c(-10, 60)`.

- range:

  Numeric vector of length 2. Valid SpO2 range in percent. Default
  `c(50, 100)`.

- min_events:

  Integer. Fewest events for deriving the window. Default `10`.

- min_valid:

  Numeric. Share of the window's seconds that must be valid. Default
  `0.5`.

## Value

A list with:

- hypoxic_burden:

  Numeric. Percentage points times minutes per hour of sleep.

- events:

  Tibble. One row per event: `start_s`, `end_s`, `baseline`, `nadir`,
  `valid_share`, `area_pct_min` (`NA` when not used).

- search_window_s:

  Numeric vector of length 2, relative to the end of an event.

- ensemble:

  Tibble. `t_s` and `spo2`, the ensemble-average curve (empty when the
  window was given or could not be derived).

## Details

**Experimental.** The respiratory events it needs come from
[`detect_apneas()`](https://mrpheus.circadia-lab.uk/reference/detect_apneas.md),
which is not validated against expert scoring, and the calculation here
follows the published description without a reference implementation to
compare against.

For each event the baseline is the highest SpO2 in the `baseline_s`
seconds before the end of the event (100 s in the original method). The
SpO2 curves of all events are aligned at the end of the event and
averaged; the search window is the time between the two maxima of that
average curve on either side of its minimum, so it is specific to the
recording. The area of an event is the sum, over the seconds of the
search window, of the baseline minus SpO2 where that is positive
(percentage points times seconds, reported in minutes). Events with
fewer than `min_valid` of their window's seconds valid are left out. The
hypoxic burden is the sum of the areas divided by `tst_hours`.

SpO2 samples outside `range` are dropouts. SpO2 is reduced to one value
per second (the median of the valid samples). With fewer than
`min_events` usable events the search window cannot be derived and
`default_window_s` is used, with a note. A window can also be given as
`search_window`.

## References

Azarbarzin A, Sands SA, Stone KL, et al. The hypoxic burden of sleep
apnoea predicts cardiovascular disease-related mortality. *Eur Heart J*.
2019;40(14):1149-1157.

## See also

[`detect_apneas()`](https://mrpheus.circadia-lab.uk/reference/detect_apneas.md),
[`compute_odi()`](https://mrpheus.circadia-lab.uk/reference/compute_odi.md)

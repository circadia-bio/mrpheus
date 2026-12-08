# Slow oscillation and spindle coupling

Measures how spindles are timed relative to slow oscillations: for each
spindle, the phase of the slow oscillation at the spindle's peak, and
whether the peak falls inside a detected slow oscillation; and, per
stage, the preferred phase, how tightly the phases cluster, and how many
slow oscillations carry a spindle.

## Usage

``` r
compute_so_spindle_coupling(
  psg,
  spindles,
  so,
  staging = NULL,
  channel = NULL,
  freq_so = c(0.3, 1.5),
  transition_hz = 0.2,
  in_so_only = TRUE
)
```

## Arguments

- psg:

  An `mrpheus_psg` object from
  [`prepare_psg()`](https://mrpheus.circadia-lab.uk/reference/prepare_psg.md).

- spindles:

  Tibble from
  [`compute_spindles()`](https://mrpheus.circadia-lab.uk/reference/compute_spindles.md).

- so:

  Tibble from
  [`compute_slow_oscillations()`](https://mrpheus.circadia-lab.uk/reference/compute_slow_oscillations.md).

- staging:

  Tibble from
  [`stage_epochs()`](https://mrpheus.circadia-lab.uk/reference/stage_epochs.md)
  or `NULL`.

- channel:

  Character or `NULL`. EEG channel whose signal gives the phase. If
  `NULL` (default), the channel of `spindles`.

- freq_so:

  Numeric vector of length 2. Slow-oscillation band in Hz. Default
  `c(0.3, 1.5)`.

- transition_hz:

  Numeric. Filter transition width in Hz. Default `0.2`.

- in_so_only:

  Logical. Phase statistics over spindles inside a slow oscillation
  only. Default `TRUE`.

## Value

A list with:

- spindles:

  Tibble. One row per spindle: `peak_s`, `epoch`, `stage`, `phase_deg`
  (from -180 to 180) and `in_so`.

- summary:

  Tibble. Per stage: `stage`, `n_spindles`, `n_in_so`, `pct_in_so`,
  `n_phase` (spindles in the phase statistics), `mean_phase_deg`, `mvl`,
  `rayleigh_p`, `n_so` and `pct_so_with_spindle`.

## Details

**Experimental.** The coupling measures follow common practice but have
not been checked against another implementation.

The EEG is band-passed to the slow-oscillation band (`freq_so`) with the
same FIR filter as
[`compute_slow_oscillations()`](https://mrpheus.circadia-lab.uk/reference/compute_slow_oscillations.md),
and the phase of its analytic signal (Hilbert transform) is read at each
spindle peak (`peak_s` of
[`compute_spindles()`](https://mrpheus.circadia-lab.uk/reference/compute_spindles.md)).
Phase 0 is the positive peak of the slow oscillation (the up state), and
plus or minus 180 degrees is its negative peak. A spindle is `in_so`
when its peak lies between the start and the end of a detected slow
oscillation.

Per stage (the stage of the spindle's epoch, or `"ALL"` without
`staging`), the phase summary uses the spindles inside a slow
oscillation when `in_so_only` is `TRUE` (default) and all spindles
otherwise: `mean_phase_deg` is the circular mean, `mvl` the mean vector
length (0 for no preferred phase, 1 for the same phase every time), and
`rayleigh_p` the Rayleigh test of uniformity (Zar's approximation; `NA`
below two spindles). `pct_so_with_spindle` is the share of the stage's
slow oscillations that contain at least one spindle peak.

## See also

[`compute_spindles()`](https://mrpheus.circadia-lab.uk/reference/compute_spindles.md),
[`compute_slow_oscillations()`](https://mrpheus.circadia-lab.uk/reference/compute_slow_oscillations.md),
[`compute_spindle_density()`](https://mrpheus.circadia-lab.uk/reference/compute_spindle_density.md)

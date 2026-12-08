# Spindle density by sleep stage, with a fast and slow split

Counts the spindles found by
[`compute_spindles()`](https://mrpheus.circadia-lab.uk/reference/compute_spindles.md)
in each sleep stage, as a density per minute of that stage, and splits
them into slow and fast spindles by their frequency.

## Usage

``` r
compute_spindle_density(spindles, staging, epoch_s = 30, split_hz = 13.5)
```

## Arguments

- spindles:

  Tibble from
  [`compute_spindles()`](https://mrpheus.circadia-lab.uk/reference/compute_spindles.md).

- staging:

  Tibble from
  [`stage_epochs()`](https://mrpheus.circadia-lab.uk/reference/stage_epochs.md),
  one row per epoch.

- epoch_s:

  Numeric. Epoch length in seconds. Default `30`.

- split_hz:

  Numeric. Frequency below which a spindle is slow. Default `13.5`.

## Value

A tibble with one row per stage present in the staging and one for
`"NREM"` (N1, N2 and N3): `stage`, `minutes`, `n_spindles`,
`density_per_min`, `n_slow`, `n_fast`, `density_slow`, `density_fast`,
`mean_freq_hz`, `mean_duration_s` and `mean_amplitude_uv`. Densities are
`NA` for a stage with no minutes.

## Details

The stage of a spindle is the stage of the epoch of its peak. The
minutes of a stage come from the staging. A spindle is slow when its
`peak_freq_hz` is below `split_hz` and fast otherwise.
[`compute_spindles()`](https://mrpheus.circadia-lab.uk/reference/compute_spindles.md)
looks for spindles between 12 and 15 Hz by default, so the default split
is the midpoint of that band, 13.5 Hz; when the detection band is wider
(9 to 16 Hz, say), a split near 12 Hz is more usual. The split is a
modelling choice, not a fact about the data, so it is an argument.

**Experimental.** The split frequency is untested against other
definitions.

## See also

[`compute_spindles()`](https://mrpheus.circadia-lab.uk/reference/compute_spindles.md),
[`compute_so_spindle_coupling()`](https://mrpheus.circadia-lab.uk/reference/compute_so_spindle_coupling.md)

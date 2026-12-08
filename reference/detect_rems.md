# Detect rapid eye movements and REM density

Finds rapid eye movements (REMs) in the EOG during REM sleep: sharp
deflections that rise by at least `min_amplitude_uv` within
`max_rise_s`. It returns the movements, the REM density (movements per
minute of REM sleep), and the share of 3-second mini-epochs of REM sleep
that contain a movement (phasic REM, the rest being tonic).

## Usage

``` r
detect_rems(
  psg,
  staging,
  loc_channel = NULL,
  roc_channel = NULL,
  min_amplitude_uv = 50,
  max_rise_s = 0.5,
  highpass_hz = 0.3,
  lowpass_hz = 10,
  min_interval_s = 0.5,
  mini_epoch_s = 3,
  target_rate_hz = 25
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

- loc_channel, roc_channel:

  Character or `NULL`. EOG channel labels. If `NULL` (default), the
  first and second non-bad EOG channels; with only one, that one alone.

- min_amplitude_uv:

  Numeric. Smallest swing in microvolts. Default `50`.

- max_rise_s:

  Numeric. Longest time for the swing. Default `0.5`.

- highpass_hz, lowpass_hz:

  Numeric. Band-pass limits in Hz. Defaults `0.3` and `10`.

- min_interval_s:

  Numeric. Movements closer than this are one. Default `0.5`.

- mini_epoch_s:

  Numeric. Mini-epoch length for phasic REM. Default `3`.

- target_rate_hz:

  Numeric. Rate the signal is reduced to. Default `25`.

## Value

A list with:

- events:

  Tibble. `epoch`, `time_s`, `amplitude_uv`, `rise_s`.

- by_epoch:

  Tibble. One row per REM epoch: `epoch`, `n_rems`, `n_phasic_mini`.

- summary:

  Tibble with one row: `rem_minutes`, `n_rems`, `rem_density_per_min`,
  `n_mini`, `n_phasic_mini`, `pct_phasic_mini`.

## Details

**Experimental.** The detector is a simple amplitude-and-rise-time rule
written without access to expert-scored recordings; its thresholds are
untested defaults and its agreement with human scoring has not been
measured.

With two EOG channels the signal is their difference (left minus right),
which doubles conjugate eye movements and cancels EEG and artefact that
reach both channels equally; with one channel it is that channel. The
signal is band-passed (`highpass_hz` to `lowpass_hz`) and block-averaged
to about `target_rate_hz`. A window of `max_rise_s` that contains a
swing of at least `min_amplitude_uv` marks a candidate; each run of such
windows is one movement, placed midway between its highest and lowest
points, and it is kept if those two points are no more than `max_rise_s`
apart. Movements closer than `min_interval_s` are reduced to the larger.
Only movements in REM epochs are kept. Two saccades inside one run count
as one movement, and blinks and other artefacts are not separated from
eye movements.

## See also

[`compute_rswa()`](https://mrpheus.circadia-lab.uk/reference/compute_rswa.md),
[`stage_epochs()`](https://mrpheus.circadia-lab.uk/reference/stage_epochs.md)

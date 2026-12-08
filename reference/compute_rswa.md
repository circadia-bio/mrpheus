# REM sleep without atonia (RSWA) from the chin EMG

Scores tonic and phasic chin EMG activity in REM sleep, in 3-second
mini-epochs, and summarises it as the share of REM sleep that has it, by
the AASM epoch rules and by the SINBAR mini-epoch percentages.

## Usage

``` r
compute_rswa(
  psg,
  staging,
  emg_channel = NULL,
  exclude_events = NULL,
  background_uv = NULL,
  nrem_stages = c("N1", "N2", "N3"),
  mini_epoch_s = 3,
  background_quantile = 0.05,
  phasic_ratio = 4,
  tonic_ratio = 2,
  burst_s = c(0.1, 5),
  burst_window_s = 0.1,
  tonic_fraction = 0.5,
  phasic_epoch_fraction = 0.5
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

- emg_channel:

  Character or `NULL`. Chin EMG channel label. If `NULL` (default), the
  first non-bad EMG channel.

- exclude_events:

  Tibble with `start_s` and `end_s` (for example the arousals from
  [`detect_arousals()`](https://mrpheus.circadia-lab.uk/reference/detect_arousals.md))
  or `NULL`. Mini-epochs overlapping them are excluded.

- background_uv:

  Numeric or `NULL`. Background EMG amplitude (uV). If `NULL` (default),
  taken from the NREM mini-epochs.

- nrem_stages:

  Character. Stages the background is taken from. Default
  `c("N1", "N2", "N3")`.

- mini_epoch_s:

  Numeric. Mini-epoch length in seconds. Default `3`.

- background_quantile:

  Numeric. Quantile of the NREM amplitude used as background. Default
  `0.05`.

- phasic_ratio, tonic_ratio:

  Numeric. Amplitude relative to the background that marks a burst and
  tonic activity. Defaults `4` and `2`.

- burst_s:

  Numeric vector of length 2. Burst duration limits in seconds. Default
  `c(0.1, 5)`.

- burst_window_s:

  Numeric. Window for the burst amplitude. Default `0.1`.

- tonic_fraction, phasic_epoch_fraction:

  Numeric. Share of an epoch's mini-epochs that makes it tonic and
  phasic. Defaults `0.5` and `0.5`.

## Value

A list with:

- epochs:

  Tibble. One row per REM epoch: `epoch`, `n_mini` (not excluded),
  `n_phasic`, `n_tonic`, `tonic_epoch`, `phasic_epoch`, `rswa_epoch`.

- summary:

  Tibble with one row: `background_uv`, `rem_epochs`, `rem_minutes`,
  `n_mini`, `pct_phasic_mini`, `pct_tonic_mini`, `pct_any_mini` (phasic
  or tonic), `pct_tonic_epochs`, `pct_phasic_epochs`, `pct_rswa_epochs`.

## Details

**Experimental.** This is an automated approximation of visual scoring
rules, with a background level taken from the data; its thresholds are
untested defaults and its agreement with human scoring has not been
measured. Artefacts and arousal-related EMG should be excluded through
`exclude_events`.

The EMG amplitude is the root mean square of the demeaned signal in
windows of `burst_window_s`; the level of a 3-second mini-epoch is the
median of its windows, so a brief burst does not make a mini-epoch look
tonic. The background level is the `background_quantile` quantile
(default the 5th percentile, as in the STREAM method) of that amplitude
over the mini-epochs of `nrem_stages`; it stands in for the AASM wording
"the minimum amplitude in NREM sleep". It can be given directly in
microvolts as `background_uv`.

A mini-epoch in REM is **phasic** when it holds a burst: a stretch of
the amplitude (in windows of `burst_window_s`) of at least
`phasic_ratio` times the background that lasts `burst_s[1]` to
`burst_s[2]` seconds. It is **tonic** when its amplitude is at least
`tonic_ratio` times the background; the default of 2 is the SINBAR
value, and 1 is the literal AASM wording, which is very sensitive to
noise. A 30 s REM epoch is a tonic epoch when at least `tonic_fraction`
of its mini-epochs are tonic, a phasic epoch when at least
`phasic_epoch_fraction` of them are phasic (5 of 10, the AASM rule), and
an RSWA epoch when it is either. Mini-epochs that overlap an event of
`exclude_events` are left out of the counts and of the shares.

## See also

[`detect_rems()`](https://mrpheus.circadia-lab.uk/reference/detect_rems.md),
[`detect_arousals()`](https://mrpheus.circadia-lab.uk/reference/detect_arousals.md)

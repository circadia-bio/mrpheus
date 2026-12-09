# Heart rate and heart rate variability

This article covers
[`detect_qrs()`](https://mrpheus.circadia-lab.uk/reference/detect_qrs.md),
[`compute_hr_signal()`](https://mrpheus.circadia-lab.uk/reference/compute_hr_signal.md),
[`compute_hrv_sleep()`](https://mrpheus.circadia-lab.uk/reference/compute_hrv_sleep.md),
[`compute_hrv_freq()`](https://mrpheus.circadia-lab.uk/reference/compute_hrv_freq.md),
[`compute_hrv_freq_windowed()`](https://mrpheus.circadia-lab.uk/reference/compute_hrv_freq_windowed.md)
and
[`read_philips_physlog()`](https://mrpheus.circadia-lab.uk/reference/read_philips_physlog.md).
The sleep HRV function is **experimental**; the others are described in
[MRI physiological signal
processing](https://mrpheus.circadia-lab.uk/articles/mri-physiology.md)
for the scanner case.

The data are the 40-minute excerpt of recording *plm5* of the open [CAP
Sleep Database](https://physionet.org/content/capslpdb/1.0.0/) (Open
Data Commons Attribution License): a 256 Hz ECG, a thoracic effort belt
and the staging.

``` r

rec <- read_edf(file.path(data_dir, "cap-plm5-excerpt.edf"))
psg <- prepare_psg(rec, leg_emg_pattern = "DX1|SX1", effort_pattern = "TORACE|ADDOME")
#> ℹ Segmenting into 80 epochs of 30 s each.
psg <- preprocess_psg(psg, verbose = FALSE)
stg <- stage_epochs(psg)
#> ℹ Staging with EEG="C4-A1", EOG="ROC-LOC", EMG="EMG1-EMG2" (YASA classifier "clf_eeg+eog+emg")
#> ℹ Extracting staging features (80 epochs)...
#> ✔ Staging complete: 80 epochs.
sig <- function(label) unlist(lapply(psg$epochs, `[[`, label))
ecg <- sig("ECG1-ECG2"); fs <- 256
```

## Detecting heartbeats

[`detect_qrs()`](https://mrpheus.circadia-lab.uk/reference/detect_qrs.md)
implements the Pan-Tompkins (1985) algorithm and returns the R-peak
positions as a `mrpheus_qrs` object:

``` r

qrs <- detect_qrs(ecg, fs = fs)
qrs
#> 
#> ── mrpheus QRS detection ───────────────────────────────────────────────────────
#> ℹ R-peaks detected: 2287
#> ℹ Mean HR: 57 bpm
#> ℹ Filter delay: 19 samples (0.074 s)
#> ℹ Sampling rate: 256 Hz
```

``` r

bp <- bandpass_filter(ecg, fs, 5, 15)                 # the band the detector works in
w <- seq(120 * fs + 1, 128 * fs)
pk <- qrs$qrs_i[qrs$qrs_i %in% w]
ggplot(data.frame(t = (w - 1) / fs, v = bp[w]), aes(t, v)) +
  geom_line(colour = pal[["bistre"]], linewidth = 0.4) +
  geom_point(data = data.frame(t = (pk - 1) / fs, v = bp[pk]), colour = pal[["vermillion"]], size = 2.2) +
  labs(x = "Seconds from the start of the excerpt", y = "ECG, 5 to 15 Hz", title = "R-peaks found by detect_qrs()")
```

![](uc-cardiac_files/figure-html/qrs-figure-1.png)

The intervals between beats give the heart rate. Plotted against time
and coloured by sleep stage, they show the slowing in N3 and the greater
variability in REM:

``` r

rr <- diff(qrs$qrs_i) / fs * 1000
tt <- qrs$qrs_i[-1] / fs
ok <- rr > 300 & rr < 2000
tach <- data.frame(min = tt[ok] / 60, rr = rr[ok], stage = factor(stg$stage[pmin(floor(tt[ok] / 30) + 1, nrow(stg))], names(stage_cols)))
ggplot(tach, aes(min, rr, colour = stage)) + geom_point(size = 0.7) +
  scale_colour_manual(values = stage_cols) + guides(colour = guide_legend(override.aes = list(size = 2.5))) +
  labs(x = "Minutes", y = "RR interval (ms)", colour = NULL, title = "Beat-to-beat intervals by sleep stage")
```

![](uc-cardiac_files/figure-html/tachogram-1.png)

## Instantaneous heart rate

[`compute_hr_signal()`](https://mrpheus.circadia-lab.uk/reference/compute_hr_signal.md)
turns the detected beats into a heart rate in beats per minute for every
sample (the rate of the beat interval each sample falls in), which is
what is needed to line the heart rate up with other signals:

``` r

hr <- compute_hr_signal(qrs)
length(hr) == max(qrs$qrs_i)
#> [1] TRUE
hr1 <- data.frame(min = seq(fs, length(hr), by = fs) / fs / 60, bpm = hr[seq(fs, length(hr), by = fs)])
ggplot(hr1, aes(min, bpm)) + geom_line(colour = pal[["vermillion"]], linewidth = 0.5) +
  labs(x = "Minutes", y = "Heart rate (beats per minute)", title = "Instantaneous heart rate, one value per second")
```

![](uc-cardiac_files/figure-html/hr-1.png)

## HRV by sleep stage

[`compute_hrv_sleep()`](https://mrpheus.circadia-lab.uk/reference/compute_hrv_sleep.md)
computes time-domain HRV (SDNN, RMSSD, pNN50) and LF and HF power for
each stage, following the Task Force (1996) definitions, from the beats
of each stage’s epochs:

``` r

hrv <- compute_hrv_sleep(psg, stg)
#> `compute_hrv_sleep()` is experimental: the result has not been compared with other HRV software.
#> ✔ HRV computed from 2287 beats in "ECG1-ECG2".
#> 
#> This message is displayed once per session.
hrv[, c("stage", "n_epochs", "n_beats", "mean_hr_bpm", "sdnn_ms", "rmssd_ms", "pnn50_pct", "lf_power", "hf_power", "lf_hf_ratio")]
#> # A tibble: 4 × 10
#>   stage n_epochs n_beats mean_hr_bpm sdnn_ms rmssd_ms pnn50_pct lf_power
#>   <chr>    <int>   <int>       <dbl>   <dbl>    <dbl>     <dbl>    <dbl>
#> 1 W            3      94        65.2   161.      73.4      29.4      NA 
#> 2 N2          35    1000        58.0   108.      65.6      34.0    3312.
#> 3 N3          17     469        55.3    37.1     39.6      16.3     685.
#> 4 REM         25     697        55.9   109.      81.5      35.8    2917.
#> # ℹ 2 more variables: hf_power <dbl>, lf_hf_ratio <dbl>
```

``` r

h <- hrv[hrv$n_beats >= 200, ]                   # stages with enough beats to mean anything
long <- data.frame(stage = factor(rep(h$stage, 3), names(stage_cols)),
                   measure = rep(c("Mean heart rate (bpm)", "SDNN (ms)", "RMSSD (ms)"), each = nrow(h)),
                   value = c(h$mean_hr_bpm, h$sdnn_ms, h$rmssd_ms))
ggplot(long, aes(stage, value, fill = stage)) + geom_col() + facet_wrap(~ measure, scales = "free_y") +
  scale_fill_manual(values = stage_cols, guide = "none") +
  labs(x = NULL, y = NULL, title = "Heart rate and HRV by sleep stage")
```

![](uc-cardiac_files/figure-html/hrv-figure-1.png)

Stages with only a few epochs (here wake) have no frequency-domain
values because a band-power estimate needs a few minutes of beats; the
table shows `NA` for them. The excerpt is short, so these are
illustrations of the output.

## Respiration-locked HRV

[`compute_hrv_freq()`](https://mrpheus.circadia-lab.uk/reference/compute_hrv_freq.md)
measures the HRV power in a narrow band around the person’s own
breathing frequency, found from a respiration signal, instead of a fixed
0.15 to 0.4 Hz band. The respiration signal must have the ECG’s sampling
rate, so the thoracic belt (64 Hz) is interpolated up to 256 Hz first:

``` r

tor <- sig("TORACE")
resp <- stats::approx(seq_along(tor), tor, xout = seq(1, length(tor), length.out = length(ecg)))$y
hf <- compute_hrv_freq(qrs, resp_signal = resp, fs = fs)
hf[c("resp_freq_hz", "hf_power", "band_low", "band_high", "n_beats_used")]
#> $resp_freq_hz
#> [1] 0.3
#> 
#> $hf_power
#> [1] 0.0003376963
#> 
#> $band_low
#> [1] 0.2
#> 
#> $band_high
#> [1] 0.4
#> 
#> $n_beats_used
#> [1] 467
```

The windowed version tracks it over time, a window of `window_sec`
seconds every `step_sec`:

``` r

hw <- compute_hrv_freq_windowed(qrs, resp_signal = resp, fs = fs, window_sec = 120, step_sec = 30)
d <- rbind(data.frame(min = hw$time / 60, value = hw$hf_power, what = "Respiration-locked HF power"),
           data.frame(min = hw$time / 60, value = hw$resp_freq_hz * 60, what = "Breathing rate (per minute)"))
ggplot(d, aes(min, value)) + geom_line(colour = pal[["slate"]], linewidth = 0.6) +
  facet_grid(what ~ ., scales = "free_y") +
  labs(x = "Minutes", y = NULL, title = "Respiration-locked HRV over the excerpt")
```

![](uc-cardiac_files/figure-html/hf-windowed-1.png)

## Reading a Philips MRI physiology log

For recordings made in the scanner,
[`read_philips_physlog()`](https://mrpheus.circadia-lab.uk/reference/read_philips_physlog.md)
parses a Philips PMU `.log` file into the ECG or VCG, the pulse-oximeter
signal, the respiration signal and the scanner event markers. The
package ships a small example; the same
[`detect_qrs()`](https://mrpheus.circadia-lab.uk/reference/detect_qrs.md)
and
[`compute_hr_signal()`](https://mrpheus.circadia-lab.uk/reference/compute_hr_signal.md)
calls above then work on its ECG, as shown step by step in [MRI
physiological signal
processing](https://mrpheus.circadia-lab.uk/articles/mri-physiology.md):

``` r

path <- system.file("extdata", "example_physlog.log", package = "mrpheus")
ml <- read_philips_physlog(path)
ml
#> 
#> ── mrpheus Philips PMU recording ───────────────────────────────────────────────
#> ℹ Path: /home/runner/work/_temp/Library/mrpheus/extdata/example_physlog.log
#> ℹ System: wBTU (496 Hz)
#> ℹ Channels: v1raw, v2raw, v1, v2, ppu, resp, gx, gy, gz, mark
#> ℹ Samples: 9920 (0.3 min)
#> ℹ Markers: 52 events
```

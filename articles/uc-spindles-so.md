# Spindles, slow oscillations and their coupling

This article covers
[`compute_spindles()`](https://mrpheus.circadia-lab.uk/reference/compute_spindles.md),
[`compute_slow_oscillations()`](https://mrpheus.circadia-lab.uk/reference/compute_slow_oscillations.md),
[`compute_spindle_density()`](https://mrpheus.circadia-lab.uk/reference/compute_spindle_density.md)
and
[`compute_so_spindle_coupling()`](https://mrpheus.circadia-lab.uk/reference/compute_so_spindle_coupling.md).
The detectors reproduce [YASA](https://github.com/raphaelvallat/yasa)’s
`spindles_detect()` and `sw_detect()` (the repository’s parity tests
check them against YASA to numerical precision); the density and
coupling functions are built on their output.

The data are the 40-minute excerpt of recording *plm5* of the open [CAP
Sleep Database](https://physionet.org/content/capslpdb/1.0.0/), staged
automatically so that detection can be restricted to NREM sleep:

``` r

rec <- read_edf(file.path(data_dir, "cap-plm5-excerpt.edf"))
psg <- prepare_psg(rec, leg_emg_pattern = "DX1|SX1", effort_pattern = "TORACE|ADDOME")
#> ℹ Segmenting into 80 epochs of 30 s each.
psg <- preprocess_psg(psg, verbose = FALSE)
stg <- stage_epochs(psg)
#> ℹ Staging with EEG="C4-A1", EOG="ROC-LOC", EMG="EMG1-EMG2" (YASA classifier "clf_eeg+eog+emg")
#> ℹ Extracting staging features (80 epochs)...
#> ✔ Staging complete: 80 epochs.
nrem <- stg$epoch[stg$stage %in% c("N2", "N3")]
length(nrem)
#> [1] 52
x <- unlist(lapply(psg$epochs, `[[`, "C4-A1"))      # the continuous EEG, for the figures
sr <- 128
```

## Sleep spindles

[`compute_spindles()`](https://mrpheus.circadia-lab.uk/reference/compute_spindles.md)
returns one row per detected spindle. The `stages` argument limits
detection to the epochs where spindles may occur:

``` r

sp <- compute_spindles(psg, channel = "C4-A1", stages = nrem)
#> ✔ Detected 53 spindles in channel "C4-A1".
head(sp[, c("epoch", "start_s", "duration_s", "peak_freq_hz", "amplitude_uv", "peak_s", "symmetry")])
#> # A tibble: 6 × 7
#>   epoch start_s duration_s peak_freq_hz amplitude_uv peak_s symmetry
#>   <int>   <dbl>      <dbl>        <dbl>        <dbl>  <dbl>    <dbl>
#> 1    29   28.2       0.820         13.3         51.0   868.    0.255
#> 2    30   19.2       0.586         12.8        104.    890.    0.711
#> 3    31    7.71      0.656         12.8         65.1   908.    0.776
#> 4    32   17.2       1.27          13.1         82.0   947.    0.152
#> 5    32   21.5       1.27          13.6         77.9   952.    0.274
#> 6    35   12.9       0.680         13.1         70.9  1033.    0.148
```

A look at the largest one, with the EEG band-passed in the sigma range,
which is what the detector works on:

``` r

k <- which.max(sp$amplitude_uv)
t0 <- sp$peak_s[k]; w <- seq(round((t0 - 1.5) * sr), round((t0 + 1.5) * sr))
sig <- bandpass_filter(x, sr, 11, 16)
d <- rbind(data.frame(time = (w - 1) / sr - t0, uv = x[w], what = "EEG, 0.3 to 35 Hz"),
           data.frame(time = (w - 1) / sr - t0, uv = sig[w], what = "Sigma band, 11 to 16 Hz"))
ggplot(d, aes(time, uv)) + geom_line(colour = pal[["bistre"]], linewidth = 0.4) +
  geom_vline(xintercept = c(sp$start_s[k] + (sp$epoch[k] - 1) * 30 - t0, sp$start_s[k] + (sp$epoch[k] - 1) * 30 + sp$duration_s[k] - t0),
             colour = pal[["vermillion"]], linetype = 2) +
  facet_grid(what ~ ., scales = "free_y") +
  labs(x = "Seconds around the spindle peak", y = "uV", title = sprintf("A spindle of %.1f Hz and %.1f s", sp$peak_freq_hz[k], sp$duration_s[k]))
```

![](uc-spindles-so_files/figure-html/spindle-example-1.png)

The properties of all of them:

``` r

props <- data.frame(value = c(sp$peak_freq_hz, sp$duration_s, sp$amplitude_uv),
                    what = rep(c("Frequency (Hz)", "Duration (s)", "Amplitude (uV)"), each = nrow(sp)))
ggplot(props, aes(value)) + geom_histogram(bins = 18, fill = pal[["olive"]], colour = "white") +
  facet_wrap(~ what, scales = "free") + labs(x = NULL, y = "Spindles", title = sprintf("%d spindles in NREM", nrow(sp)))
```

![](uc-spindles-so_files/figure-html/spindle-properties-1.png)

### Density by stage, and slow and fast spindles

[`compute_spindle_density()`](https://mrpheus.circadia-lab.uk/reference/compute_spindle_density.md)
counts the spindles per minute of each stage and splits them at
`split_hz`. By default
[`compute_spindles()`](https://mrpheus.circadia-lab.uk/reference/compute_spindles.md)
looks between 12 and 15 Hz, so the split defaults to the midpoint, 13.5
Hz:

``` r

dens <- compute_spindle_density(sp, stg)
#> `compute_spindle_density()` is experimental: the fast and slow split is a modelling choice.
#> This message is displayed once per session.
dens[, c("stage", "minutes", "n_spindles", "density_per_min", "n_slow", "n_fast", "mean_freq_hz")]
#> # A tibble: 5 × 7
#>   stage minutes n_spindles density_per_min n_slow n_fast mean_freq_hz
#>   <chr>   <dbl>      <int>           <dbl>  <int>  <int>        <dbl>
#> 1 W         1.5          0            0         0      0         NA  
#> 2 N2       17.5         44            2.51     34     10         13.2
#> 3 N3        8.5          9            1.06      9      0         12.9
#> 4 REM      12.5          0            0         0      0         NA  
#> 5 NREM     26           53            2.04     43     10         13.2
```

Slow spindles (about 11 to 13 Hz) are usually studied with a wider
detection band. Here the detector looks from 9 to 16 Hz and the split is
moved to 12 Hz:

``` r

sp_wide <- compute_spindles(psg, channel = "C4-A1", stages = nrem, freq_spindle = c(9, 16))
#> ✔ Detected 107 spindles in channel "C4-A1".
dens_wide <- compute_spindle_density(sp_wide, stg, split_hz = 12)
dens_wide[dens_wide$stage %in% c("N2", "N3"), c("stage", "n_slow", "n_fast", "density_slow", "density_fast")]
#> # A tibble: 2 × 5
#>   stage n_slow n_fast density_slow density_fast
#>   <chr>  <int>  <int>        <dbl>        <dbl>
#> 1 N2        60     26         3.43        1.49 
#> 2 N3        18      3         2.12        0.353

ggplot(sp_wide, aes(peak_freq_hz)) + geom_histogram(binwidth = 0.5, fill = pal[["slate"]], colour = "white") +
  geom_vline(xintercept = 12, colour = pal[["vermillion"]], linetype = 2) +
  labs(x = "Spindle frequency (Hz)", y = "Spindles", title = "Slow (left) and fast (right) spindles, split at 12 Hz")
```

![](uc-spindles-so_files/figure-html/density-wide-1.png)

## Slow oscillations

[`compute_slow_oscillations()`](https://mrpheus.circadia-lab.uk/reference/compute_slow_oscillations.md)
finds the large slow waves (0.3 to 1.5 Hz) that mark deep sleep, one row
each, with the negative and positive peaks and the slope:

``` r

so <- compute_slow_oscillations(psg, channel = "C4-A1", stages = nrem)
#> ✔ Detected 60 slow oscillations in channel "C4-A1".
head(so[, c("epoch", "duration_s", "neg_peak_uv", "pos_peak_uv", "ptp_uv", "slope_uv_s", "neg_peak_s")])
#> # A tibble: 6 × 7
#>   epoch duration_s neg_peak_uv pos_peak_uv ptp_uv slope_uv_s neg_peak_s
#>   <int>      <dbl>       <dbl>       <dbl>  <dbl>      <dbl>      <dbl>
#> 1    27      0.898       -51.6        25.1   76.7       207.       786.
#> 2    32      1.55        -74.9        42.0  117.        192.       958.
#> 3    34      1.12        -60.6        37.0   97.6       176.      1006.
#> 4    34      1.97        -48.8        39.1   87.9       184.      1011.
#> 5    35      1.52        -61.5        61.4  123.        246.      1044.
#> 6    37      0.742       -69.1        38.2  107.        328.      1101.
table(stage = stg$stage[so$epoch])
#> stage
#> N2 N3 
#> 27 33
```

Averaging the EEG around their negative peaks gives the characteristic
waveform (the noise averages out):

``` r

so_sig <- x
half <- 1.5 * sr
mat <- t(vapply(so$neg_peak_s, function(t) {
  i <- round(t * sr) + 1; if (i - half < 1 || i + half > length(so_sig)) rep(NA_real_, 2 * half + 1) else so_sig[(i - half):(i + half)]
}, numeric(2 * half + 1)))
avg <- data.frame(time = seq(-1.5, 1.5, length.out = 2 * half + 1), uv = colMeans(mat, na.rm = TRUE))
ggplot(avg, aes(time, uv)) + geom_hline(yintercept = 0, colour = "grey70") +
  geom_line(colour = pal[["slate"]], linewidth = 1) +
  labs(x = "Seconds from the negative peak", y = "uV (EEG, averaged)", title = sprintf("Average of %d slow oscillations", nrow(so)))
```

![](uc-spindles-so_files/figure-html/so-average-1.png)

## Slow oscillation and spindle coupling

Spindles do not occur at random in the slow-oscillation cycle.
[`compute_so_spindle_coupling()`](https://mrpheus.circadia-lab.uk/reference/compute_so_spindle_coupling.md)
reads the phase of the slow oscillation at each spindle peak (0 degrees
is the positive peak, the up state; plus or minus 180 degrees the
negative peak), says whether the spindle falls inside a detected slow
oscillation, and summarises the preferred phase, how tightly the phases
cluster (mean vector length) and a Rayleigh test, per stage:

``` r

cp <- compute_so_spindle_coupling(psg, sp, so, staging = stg)
#> `compute_so_spindle_coupling()` is experimental: it has not been checked against another implementation.
#> This message is displayed once per session.
cp$summary[, c("stage", "n_spindles", "n_in_so", "pct_in_so", "n_so", "pct_so_with_spindle")]
#> # A tibble: 2 × 6
#>   stage n_spindles n_in_so pct_in_so  n_so pct_so_with_spindle
#>   <chr>      <int>   <int>     <dbl> <int>               <dbl>
#> 1 N2            44       1      2.27    27                3.70
#> 2 N3             9       0      0       33                0
```

By default the phase statistics use only the spindles that fall inside a
detected slow oscillation. The detector’s amplitude criteria are strict
(peak-to-peak 75 to 350 uV) and this excerpt has only about eight
minutes of N3, so few spindles qualify: here 1 of 44 in N2. With
`in_so_only = FALSE` the phase is read for every spindle, whether or not
the slow oscillation around it was large enough to be detected:

``` r

cp_all <- compute_so_spindle_coupling(psg, sp, so, staging = stg, in_so_only = FALSE)
cp_all$summary[, c("stage", "n_phase", "mean_phase_deg", "mvl", "rayleigh_p")]
#> # A tibble: 2 × 5
#>   stage n_phase mean_phase_deg   mvl rayleigh_p
#>   <chr>   <int>          <dbl> <dbl>      <dbl>
#> 1 N2         44          -24.7 0.105      0.616
#> 2 N3          9          -43.4 0.471      0.136
head(cp_all$spindles)
#> # A tibble: 6 × 5
#>   peak_s epoch stage phase_deg in_so
#>    <dbl> <int> <chr>     <dbl> <lgl>
#> 1   868.    29 N2        147.  FALSE
#> 2   890.    30 N2        115.  FALSE
#> 3   908.    31 N2        -93.8 FALSE
#> 4   947.    32 N2        -33.6 FALSE
#> 5   952.    32 N2        164.  FALSE
#> 6  1033.    35 N2        -19.5 FALSE
```

The phases of all the spindles, as a circular histogram:

``` r

ph <- cp_all$spindles
ggplot(ph, aes(phase_deg)) +
  geom_histogram(breaks = seq(-180, 180, by = 30), fill = pal[["olive"]], colour = "white") +
  coord_polar(start = pi / 2, direction = -1) +
  scale_x_continuous(limits = c(-180, 180), breaks = c(-90, 0, 90, 180), labels = c("-90", "0 (up state)", "90", "180")) +
  labs(x = NULL, y = NULL, title = sprintf("Slow-oscillation phase at %d spindle peaks", nrow(ph)))
```

![](uc-spindles-so_files/figure-html/coupling-figure-1.png)

Detection is only as good as the staging and the thresholds, so treat
this as an illustration of the functions on a single short excerpt; the
coupling measures follow common practice but have not been compared with
another implementation, and are marked experimental.

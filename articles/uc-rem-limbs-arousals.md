# Arousals, REM sleep and limb movements

This article covers
[`detect_arousals()`](https://mrpheus.circadia-lab.uk/reference/detect_arousals.md),
[`detect_rems()`](https://mrpheus.circadia-lab.uk/reference/detect_rems.md),
[`compute_rswa()`](https://mrpheus.circadia-lab.uk/reference/compute_rswa.md)
and
[`detect_plms()`](https://mrpheus.circadia-lab.uk/reference/detect_plms.md).
All four are **experimental**: they follow the AASM rules but were
written without expert-scored recordings, and none has been validated,
so the numbers show what the functions return, not clinical findings.

The data are the 40-minute excerpt of recording *plm5* of the open [CAP
Sleep Database](https://physionet.org/content/capslpdb/1.0.0/) (Open
Data Commons Attribution License). This recording comes from the
periodic-limb-movement group of the database and has both tibialis
anterior EMGs, a chin EMG and an EOG next to the EEG.

``` r

rec <- read_edf(file.path(data_dir, "cap-plm5-excerpt.edf"))
psg <- prepare_psg(rec, leg_emg_pattern = "DX1|SX1", effort_pattern = "TORACE|ADDOME")
#> ℹ Segmenting into 80 epochs of 30 s each.
psg <- preprocess_psg(psg, verbose = FALSE)
stg <- stage_epochs(psg)
#> ℹ Staging with EEG="C4-A1", EOG="ROC-LOC", EMG="EMG1-EMG2" (YASA classifier "clf_eeg+eog+emg")
#> ℹ Extracting staging features (80 epochs)...
#> ✔ Staging complete: 80 epochs.
table(stg$stage)
#> 
#>  N2  N3 REM   W 
#>  35  17  25   3
sig <- function(label) unlist(lapply(psg$epochs, `[[`, label))      # a continuous channel
```

## Arousals

[`detect_arousals()`](https://mrpheus.circadia-lab.uk/reference/detect_arousals.md)
follows the AASM rule: an abrupt shift of EEG frequency (alpha, theta or
faster than 16 Hz, but not spindles) lasting at least 3 s after at least
10 s of stable sleep, and in REM sleep a concurrent rise in chin EMG. It
returns the events, the arousal index per hour of sleep and the index by
stage:

``` r

ar <- detect_arousals(psg, stg)
#> `detect_arousals()` is experimental: its agreement with expert scoring has not been measured.
#> ✔ Detected 26 arousals (40.5 per hour of sleep).
#> 
#> This message is displayed once per session.
ar$summary
#> # A tibble: 1 × 3
#>   n_arousals sleep_hours arousal_index
#>        <int>       <dbl>         <dbl>
#> 1         26       0.642          40.5
ar$by_stage
#> # A tibble: 4 × 4
#>   stage n_arousals sleep_hours arousal_index
#>   <chr>      <int>       <dbl>         <dbl>
#> 1 N1             0       0              NA  
#> 2 N2            16       0.292          54.9
#> 3 N3             7       0.142          49.4
#> 4 REM            3       0.208          14.4
head(ar$events)
#> # A tibble: 6 × 5
#>   epoch start_s end_s duration_s stage
#>   <int>   <dbl> <dbl>      <dbl> <chr>
#> 1     2    51     59         8   REM  
#> 2     3    75.5   81         5.5 REM  
#> 3     4   115    120         5   REM  
#> 4    26   751    754         3   N2   
#> 5    27   780    792        12   N2   
#> 6    28   812.   816.        3   N2
```

``` r

k <- which(ar$events$stage == "N2")[1]
t0 <- ar$events$start_s[k]; sr <- 128
w <- seq(round((t0 - 15) * sr), round((t0 + 20) * sr))
d <- rbind(data.frame(time = (w - 1) / sr, v = sig("C4-A1")[w], what = "EEG (C4-A1)"),
           data.frame(time = (w - 1) / sr, v = sig("EMG1-EMG2")[2 * w], what = "Chin EMG"))
d <- d[!is.na(d$v), ]
ggplot(d, aes(time, v)) +
  annotate("rect", xmin = ar$events$start_s[k], xmax = ar$events$end_s[k], ymin = -Inf, ymax = Inf, fill = pal[["sand"]], alpha = 0.6) +
  geom_line(colour = pal[["bistre"]], linewidth = 0.25) + facet_grid(what ~ ., scales = "free_y") +
  labs(x = "Seconds from the start of the excerpt", y = "uV", title = "An arousal in N2 (shaded)")
```

![](uc-rem-limbs-arousals_files/figure-html/arousal-figure-1.png)

``` r

bs <- ar$by_stage[ar$by_stage$sleep_hours > 0, ]
ggplot(bs, aes(stage, arousal_index, fill = stage)) + geom_col() +
  scale_fill_manual(values = stage_cols, guide = "none") +
  labs(x = NULL, y = "Arousals per hour", title = "Arousal index by stage")
```

![](uc-rem-limbs-arousals_files/figure-html/arousal-stage-1.png)

## Rapid eye movements and REM density

[`detect_rems()`](https://mrpheus.circadia-lab.uk/reference/detect_rems.md)
finds the rapid eye movements of REM epochs in the EOG, as fast swings
of at least 50 uV (the difference of two EOG channels when there are
two, one channel on its own otherwise). It returns the movements, the
REM density per minute of REM sleep, and the share of 3-second
mini-epochs of REM that contain one (phasic REM):

``` r

rem <- detect_rems(psg, stg)
#> `detect_rems()` is experimental: its agreement with expert scoring has not been measured.
#> ✔ Detected 36 rapid eye movements in 12.5 min of REM sleep.
#> 
#> This message is displayed once per session.
rem$summary
#> # A tibble: 1 × 6
#>   rem_minutes n_rems rem_density_per_min n_mini n_phasic_mini pct_phasic_mini
#>         <dbl>  <int>               <dbl>  <int>         <int>           <dbl>
#> 1        12.5     36                2.88    250            30              12
head(rem$events)
#> # A tibble: 6 × 4
#>   epoch time_s amplitude_uv rise_s
#>   <int>  <dbl>        <dbl>  <dbl>
#> 1     1   7.01         81.3  0.469
#> 2     2  33.6          61.7  0.234
#> 3     2  37.2          56.1  0.469
#> 4     2  37.9          55.9  0.469
#> 5     2  40.2         330.   0.469
#> 6     2  58.0          51.3  0.430
```

``` r

ev <- rem$events
bin <- floor(ev$time_s / 60); best <- as.integer(names(which.max(table(bin))))
w0 <- best * 60; w <- seq(w0 * sr + 1, (w0 + 60) * sr)
d <- data.frame(time = (w - 1) / sr, uv = sig("ROC-LOC")[w])
ggplot(d, aes(time, uv)) + geom_line(colour = pal[["bistre"]], linewidth = 0.3) +
  geom_vline(data = ev[ev$time_s >= w0 & ev$time_s < w0 + 60, ], aes(xintercept = time_s), colour = pal[["vermillion"]], alpha = 0.7) +
  labs(x = "Seconds from the start of the excerpt", y = "EOG (uV)", title = "Detected rapid eye movements (red lines) in one minute of REM")
```

![](uc-rem-limbs-arousals_files/figure-html/rem-figure-1.png)

## REM sleep without atonia

In normal REM sleep the chin EMG is almost silent.
[`compute_rswa()`](https://mrpheus.circadia-lab.uk/reference/compute_rswa.md)
scores tonic and phasic chin EMG activity in REM in 3-second
mini-epochs, against a background taken from the person’s own NREM EMG,
and reports the share of REM that has it by the AASM epoch rules and by
the SINBAR mini-epoch percentages. Arousals are passed as events to
exclude, because arousal-related EMG is not RSWA:

``` r

rs <- compute_rswa(psg, stg, exclude_events = ar$events)
#> `compute_rswa()` is experimental: its agreement with visual scoring has not been measured.
#> ✔ RSWA in 0% of 25 REM epochs.
#> 
#> This message is displayed once per session.
rs$summary
#> # A tibble: 1 × 10
#>   background_uv rem_epochs rem_minutes n_mini pct_phasic_mini pct_tonic_mini
#>           <dbl>      <int>       <dbl>  <int>           <dbl>          <dbl>
#> 1         0.621         25        12.5    243            7.82           1.65
#> # ℹ 4 more variables: pct_any_mini <dbl>, pct_tonic_epochs <dbl>,
#> #   pct_phasic_epochs <dbl>, pct_rswa_epochs <dbl>
```

``` r

pc <- rs$summary
bars <- data.frame(measure = c("Phasic mini-epochs", "Tonic mini-epochs", "Any activity"),
                   pct = c(pc$pct_phasic_mini, pc$pct_tonic_mini, pc$pct_any_mini))
ggplot(bars, aes(measure, pct)) + geom_col(fill = pal[["ochre"]]) +
  labs(x = NULL, y = "% of REM mini-epochs", title = "Chin EMG activity in REM sleep")
```

![](uc-rem-limbs-arousals_files/figure-html/rswa-figure-1.png)

This is an automated approximation of visual scoring: its background
level is estimated from the data and its thresholds are untested, so
compare it with a scorer before relying on it. One known limitation is
that sustained activity can also register as phasic when its
fluctuations pass the burst level.

## Periodic limb movements

[`detect_plms()`](https://mrpheus.circadia-lab.uk/reference/detect_plms.md)
finds the leg movements on the tibialis anterior EMG (a rise of at least
8 uV above the resting level, lasting 0.5 to 10 s; movements in the two
legs less than 5 s apart count once) and scores the periodic ones: at
least four movements in a row, 5 to 90 s apart. With the staging it
leaves out movements in wake, with the arousals it links each movement
to an arousal, and it can take respiratory events to exclude movements
that follow them:

``` r

plm <- detect_plms(psg, staging = stg, arousals = ar)
#> `detect_plms()` is experimental: its agreement with expert scoring has not been measured.
#> ✔ Detected 44 leg movements, 38 periodic.
#> 
#> This message is displayed once per session.
plm$summary
#> # A tibble: 1 × 7
#>    n_lm n_plm n_series sleep_hours lm_index plm_index plm_arousal_index
#>   <int> <int>    <int>       <dbl>    <dbl>     <dbl>             <dbl>
#> 1    44    38        3       0.642     68.6      59.2              1.56
head(plm$events)
#> # A tibble: 6 × 9
#>   epoch start_s end_s duration_s leg     plm   series arousal stage
#>   <int>   <dbl> <dbl>      <dbl> <chr>   <lgl>  <int> <lgl>   <chr>
#> 1     1     4.5   6.6      2.1   DX1-DX2 TRUE       1 FALSE   REM  
#> 2     2    47.2  48.7      1.5   DX1-DX2 TRUE       1 FALSE   REM  
#> 3     3    74.9  75.6      0.700 DX1-DX2 TRUE       1 TRUE    REM  
#> 4     4    90.1  90.7      0.600 DX1-DX2 TRUE       1 FALSE   REM  
#> 5     7   195.  196.       1.20  DX1-DX2 FALSE     NA FALSE   REM  
#> 6     7   206.  207.       0.800 DX1-DX2 FALSE     NA FALSE   REM
table(leg = plm$events$leg, periodic = plm$events$plm)
#>          periodic
#> leg       FALSE TRUE
#>   both        1   12
#>   DX1-DX2     5   26
```

The leg EMG envelope with the movements marked, periodic ones in red:

``` r

ev <- plm$events
first <- min(ev$start_s[ev$plm]); w0 <- max(0, first - 60); w1 <- w0 + 240
envelope <- function(label) {
  x <- sig(label); sr2 <- 128; e <- sqrt(as.numeric(stats::filter(x^2, rep(1 / 32, 32))))
  i <- seq(w0 * sr2 + 1, w1 * sr2, by = 8); data.frame(time = (i - 1) / sr2, rms = e[i], leg = label)
}
env <- rbind(envelope("DX1-DX2"), envelope("SX1-SX2"))
inw <- ev[ev$start_s >= w0 & ev$end_s <= w1, ]
ggplot(env, aes(time, rms)) +
  geom_rect(data = inw, aes(xmin = start_s, xmax = end_s, ymin = -Inf, ymax = Inf, fill = plm), inherit.aes = FALSE, alpha = 0.55) +
  geom_line(colour = pal[["bistre"]], linewidth = 0.3) + facet_grid(leg ~ ., scales = "free_y") +
  scale_fill_manual(values = c(`TRUE` = unname(pal[["vermillion"]]), `FALSE` = unname(pal[["sand"]])), name = "Periodic") +
  labs(x = "Seconds from the start of the excerpt", y = "Leg EMG, RMS (uV)", title = "Leg movements and periodic series, four minutes")
```

![](uc-rem-limbs-arousals_files/figure-html/plm-figure-1.png)

The intervals between the onsets of successive periodic movements fall
in the 5 to 90 s range, around 20 to 30 s:

``` r

pp <- ev[ev$plm, ]
iv <- unlist(tapply(pp$start_s, pp$series, function(s) diff(s)))
ggplot(data.frame(interval = iv), aes(interval)) + geom_histogram(binwidth = 5, fill = pal[["slate"]], colour = "white") +
  labs(x = "Seconds between movement onsets", y = "Intervals", title = "Inter-movement intervals within series")
```

![](uc-rem-limbs-arousals_files/figure-html/plm-intervals-1.png)

## Putting the indices together

``` r

data.frame(
  index = c("Arousal index (per hour of sleep)", "REM density (per minute of REM)", "% REM mini-epochs with any chin EMG activity",
            "Leg movement index (per hour)", "PLM index (per hour)", "PLM-arousal index (per hour)"),
  value = round(c(ar$summary$arousal_index, rem$summary$rem_density_per_min, rs$summary$pct_any_mini,
                  plm$summary$lm_index, plm$summary$plm_index, plm$summary$plm_arousal_index), 1))
#>                                          index value
#> 1            Arousal index (per hour of sleep)  40.5
#> 2              REM density (per minute of REM)   2.9
#> 3 % REM mini-epochs with any chin EMG activity   7.8
#> 4                Leg movement index (per hour)  68.6
#> 5                         PLM index (per hour)  59.2
#> 6                 PLM-arousal index (per hour)   1.6
```

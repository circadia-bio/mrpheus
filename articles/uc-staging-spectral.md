# Sleep staging and spectral analysis

This article covers
[`stage_epochs()`](https://mrpheus.circadia-lab.uk/reference/stage_epochs.md),
[`export_hypnogram()`](https://mrpheus.circadia-lab.uk/reference/export_hypnogram.md),
[`compute_band_power()`](https://mrpheus.circadia-lab.uk/reference/compute_band_power.md),
[`compute_temporal_bandpower()`](https://mrpheus.circadia-lab.uk/reference/compute_temporal_bandpower.md),
[`compute_spectrogram()`](https://mrpheus.circadia-lab.uk/reference/compute_spectrogram.md)
and
[`compute_swa()`](https://mrpheus.circadia-lab.uk/reference/compute_swa.md).
It uses the 40-minute excerpt of the open [CAP Sleep
Database](https://physionet.org/content/capslpdb/1.0.0/) recording
*plm5* (see [Ingest, prepare and clean a
recording](https://mrpheus.circadia-lab.uk/articles/uc-ingest-prepare.md)
for how it is read and cleaned), which the scorer staged by hand. That
gives us something to compare the automatic staging with.

``` r

rec <- read_edf(file.path(data_dir, "cap-plm5-excerpt.edf"))
psg <- prepare_psg(rec, leg_emg_pattern = "DX1|SX1", effort_pattern = "TORACE|ADDOME")
#> ℹ Segmenting into 80 epochs of 30 s each.
psg <- preprocess_psg(psg, verbose = FALSE)
ref <- read.csv(file.path(data_dir, "cap-plm5-excerpt-stages.csv"))
```

## Automatic staging

[`stage_epochs()`](https://mrpheus.circadia-lab.uk/reference/stage_epochs.md)
classifies every 30 s epoch as W, N1, N2, N3 or REM with the pre-trained
LightGBM model ported from [YASA](https://github.com/raphaelvallat/yasa)
(Vallat and Walker, 2021). It needs an EEG channel and uses an EOG and a
chin EMG when the recording has them; here it finds all three on its
own. The result has the stage and the model’s probability for each
stage:

``` r

stg <- stage_epochs(psg)
#> ℹ Staging with EEG="C4-A1", EOG="ROC-LOC", EMG="EMG1-EMG2" (YASA classifier "clf_eeg+eog+emg")
#> ℹ Extracting staging features (80 epochs)...
#> ✔ Staging complete: 80 epochs.
head(stg)
#> # A tibble: 6 × 7
#>   epoch stage  prob_N1 prob_N2   prob_N3 prob_REM  prob_W
#>   <int> <chr>    <dbl>   <dbl>     <dbl>    <dbl>   <dbl>
#> 1     1 REM   0.00193  0.0245  0.000410     0.910 0.0634 
#> 2     2 REM   0.00386  0.00651 0.0000531    0.971 0.0182 
#> 3     3 REM   0.00203  0.00697 0.0000768    0.980 0.0106 
#> 4     4 REM   0.00142  0.00519 0.0000380    0.973 0.0205 
#> 5     5 REM   0.00284  0.0375  0.000370     0.943 0.0159 
#> 6     6 REM   0.000424 0.00184 0.0000225    0.993 0.00473
table(stg$stage)
#> 
#>  N2  N3 REM   W 
#>  35  17  25   3
```

### Agreement with the scorer

The confusion matrix against the scorer’s hypnogram, and the overall
agreement and Cohen’s kappa:

``` r

lv <- c("W", "N1", "N2", "N3", "REM")
cm <- table(scorer = factor(ref$stage, lv), mrpheus = factor(stg$stage, lv))
cm
#>       mrpheus
#> scorer  W N1 N2 N3 REM
#>    W    1  0  0  0   0
#>    N1   1  0  1  0   0
#>    N2   0  0 34  5   0
#>    N3   1  0  0 12   0
#>    REM  0  0  0  0  25
kappa <- function(t) { n <- sum(t); po <- sum(diag(t)) / n; pe <- sum(rowSums(t) * colSums(t)) / n^2; (po - pe) / (1 - pe) }
c(agreement = round(sum(diag(cm)) / sum(cm), 3), kappa = round(kappa(cm), 3))
#> agreement     kappa 
#>     0.900     0.847
```

This is a short excerpt of mostly consolidated sleep from one person, so
these numbers say the pipeline works end to end, not how accurate the
model is in general; see the parity tests in the repository for that.

``` r

cmd <- as.data.frame(cm)
ggplot(cmd, aes(mrpheus, scorer, fill = Freq)) +
  geom_tile(colour = "white") + geom_text(aes(label = Freq), colour = pal[["bistre"]]) +
  scale_fill_gradient(low = "white", high = pal[["olive"]], guide = "none") +
  scale_y_discrete(limits = rev(lv)) + coord_equal() +
  labs(x = "mrpheus", y = "Scorer", title = "Epoch-by-epoch agreement")
```

![](uc-staging-spectral_files/figure-html/confusion-figure-1.png)

### The hypnogram

``` r

lv_plot <- c("N3", "N2", "N1", "REM", "W")
hyp <- rbind(data.frame(minutes = (seq_len(nrow(ref)) - 1) * 0.5, stage = ref$stage, who = "Scorer"),
             data.frame(minutes = (seq_len(nrow(stg)) - 1) * 0.5, stage = stg$stage, who = "mrpheus"))
hyp$level <- match(hyp$stage, lv_plot)
ggplot(hyp, aes(minutes, level, colour = who)) +
  geom_step(linewidth = 0.7, alpha = 0.9) +
  scale_y_continuous(breaks = seq_along(lv_plot), labels = lv_plot) +
  scale_colour_manual(values = unname(pal[c("bistre", "vermillion")])) +
  labs(x = "Minutes from the start of the excerpt", y = NULL, colour = NULL, title = "Hypnogram: scorer and automatic staging")
```

![](uc-staging-spectral_files/figure-html/hypnogram-1.png)

and the model’s posterior probabilities, which show where it is
confident:

``` r

pr <- stg[, c("epoch", paste0("prob_", c("W", "N1", "N2", "N3", "REM")))]
long <- data.frame(epoch = rep(pr$epoch, 5), stage = rep(c("W", "N1", "N2", "N3", "REM"), each = nrow(pr)),
                   p = unlist(pr[, -1]))
long$stage <- factor(long$stage, lv)
ggplot(long, aes((epoch - 1) * 0.5, p, fill = stage)) +
  geom_area(position = "stack", colour = NA) +
  scale_fill_manual(values = stage_cols) +
  labs(x = "Minutes", y = "Probability", fill = NULL, title = "Posterior probability of each stage")
```

![](uc-staging-spectral_files/figure-html/probabilities-1.png)

## Exporting the hypnogram

[`export_hypnogram()`](https://mrpheus.circadia-lab.uk/reference/export_hypnogram.md)
packages the staging as a `mrpheus_hypnogram`, the object that the
[hypnoR](https://github.com/circadia-bio/hypnoR) package takes, with the
epoch length and a participant label:

``` r

hg <- export_hypnogram(stg, epoch_s = 30, participant_id = "plm5-excerpt")
#> ✔ Hypnogram ready: 80 epochs. Pass to `hypnor::new_hypnogram()` once hypnor is available.
hg
#> 
#> ── mrpheus hypnogram ───────────────────────────────────────────────────────────
#> ℹ Epochs: 80
#> ℹ Epoch length: 30 s
#> ℹ Participant: plm5-excerpt
#> ℹ Source: mrpheus / AASM
#> # A tibble: 80 × 7
#>    epoch stage  prob_N1 prob_N2   prob_N3 prob_REM  prob_W
#>    <int> <chr>    <dbl>   <dbl>     <dbl>    <dbl>   <dbl>
#>  1     1 REM   0.00193  0.0245  0.000410     0.910 0.0634 
#>  2     2 REM   0.00386  0.00651 0.0000531    0.971 0.0182 
#>  3     3 REM   0.00203  0.00697 0.0000768    0.980 0.0106 
#>  4     4 REM   0.00142  0.00519 0.0000380    0.973 0.0205 
#>  5     5 REM   0.00284  0.0375  0.000370     0.943 0.0159 
#>  6     6 REM   0.000424 0.00184 0.0000225    0.993 0.00473
#>  7     7 REM   0.00109  0.0100  0.0000896    0.981 0.00766
#>  8     8 REM   0.000747 0.00303 0.0000493    0.993 0.00335
#>  9     9 REM   0.000587 0.00336 0.0000374    0.993 0.00279
#> 10    10 REM   0.000131 0.00151 0.0000358    0.997 0.00152
#> # ℹ 70 more rows
```

## Band power

[`compute_band_power()`](https://mrpheus.circadia-lab.uk/reference/compute_band_power.md)
gives the power in each band for every epoch and channel, as relative or
absolute power. The defaults are delta, theta, alpha, sigma, beta and
gamma, and the method reproduces YASA’s `bandpower()`:

``` r

bp <- compute_band_power(psg, channels = "C4-A1")
head(bp)
#> # A tibble: 6 × 9
#>   epoch channel delta theta  alpha  sigma   beta    gamma total_power
#>   <int> <chr>   <dbl> <dbl>  <dbl>  <dbl>  <dbl>    <dbl>       <dbl>
#> 1     1 C4-A1   0.579 0.262 0.0996 0.0363 0.0235 0.000401        206.
#> 2     2 C4-A1   0.524 0.312 0.0917 0.0388 0.0322 0.000931        151.
#> 3     3 C4-A1   0.594 0.226 0.102  0.0402 0.0362 0.00139         131.
#> 4     4 C4-A1   0.522 0.255 0.143  0.0476 0.0321 0.000892        143.
#> 5     5 C4-A1   0.626 0.225 0.0920 0.0315 0.0246 0.000627        198.
#> 6     6 C4-A1   0.588 0.246 0.0990 0.0379 0.0281 0.000710        147.
```

Averaged within each stage the pattern is the familiar one: delta
dominates N3, sigma is highest in N2, theta is relatively higher in REM:

``` r

bands <- c("delta", "theta", "alpha", "sigma", "beta")
bp$stage <- factor(stg$stage[match(bp$epoch, stg$epoch)], lv)
agg <- stats::aggregate(bp[, bands], list(stage = bp$stage), mean)
longb <- data.frame(stage = rep(agg$stage, length(bands)), band = rep(bands, each = nrow(agg)), rel = unlist(agg[, bands]))
longb$band <- factor(longb$band, bands)
ggplot(longb, aes(stage, rel, fill = band)) + geom_col(position = "stack") +
  scale_fill_manual(values = unname(pal[c("slate", "olive", "ochre", "vermillion", "bistre")])) +
  labs(x = NULL, y = "Mean relative power", fill = NULL, title = "Relative band power by sleep stage")
```

![](uc-staging-spectral_files/figure-html/band-by-stage-1.png)

The bands, the Welch window and absolute or relative power are
arguments:

``` r

compute_band_power(psg, channels = "C4-A1", relative = FALSE, win_sec = 8,
                   bands = list(slow = c(0.5, 1), delta = c(1, 4), sigma = c(12, 16)))[1:4, ]
#> # A tibble: 4 × 6
#>   epoch channel  slow delta sigma total_power
#>   <int> <chr>   <dbl> <dbl> <dbl>       <dbl>
#> 1     1 C4-A1    35.7  78.6  7.69        200.
#> 2     2 C4-A1    15.7  64.5  5.41        144.
#> 3     3 C4-A1    29.7  48.6  4.99        129.
#> 4     4 C4-A1    13.9  56.2  6.74        128.
```

## Temporal band power

[`compute_temporal_bandpower()`](https://mrpheus.circadia-lab.uk/reference/compute_temporal_bandpower.md)
slides a window of several epochs across the recording and returns the
band power over time, with the dominant stage of each window. The stages
are passed as integer codes (0 W, 1 N1, 2 N2, 3 N3, 4 REM):

``` r

codes <- c(W = 0L, N1 = 1L, N2 = 2L, N3 = 3L, REM = 4L)
tbp <- compute_temporal_bandpower(psg, hypno = unname(codes[stg$stage]), channels = "C4-A1",
                                  window_epochs = 6L, step_epochs = 2L)
head(tbp)
#> # A tibble: 6 × 7
#>   time_hours epoch_start epoch_end dominant_stage band    power relative_power
#>        <dbl>       <dbl>     <dbl>          <int> <chr>   <dbl>          <dbl>
#> 1          0           1         6              4 delta 111.          0.578   
#> 2          0           1         6              4 theta  49.7         0.260   
#> 3          0           1         6              4 alpha  18.6         0.0974  
#> 4          0           1         6              4 sigma   6.93        0.0362  
#> 5          0           1         6              4 beta    5.20        0.0272  
#> 6          0           1         6              4 gamma   0.138       0.000722
sel <- tbp[tbp$band %in% c("delta", "sigma", "theta"), ]
ggplot(sel, aes(time_hours * 60, relative_power, colour = band)) + geom_line(linewidth = 0.8) +
  scale_colour_manual(values = unname(pal[c("slate", "olive", "vermillion")])) +
  labs(x = "Minutes", y = "Relative power", colour = NULL, title = "Band power over time")
```

![](uc-staging-spectral_files/figure-html/temporal-1.png)

## Spectrogram

[`compute_spectrogram()`](https://mrpheus.circadia-lab.uk/reference/compute_spectrogram.md)
returns the power at every frequency for every epoch, in dB by default:

``` r

sp <- compute_spectrogram(psg, channel = "C4-A1", freq_range = c(0.5, 30))
sp
#> 
#> ── mrpheus spectrogram ─────────────────────────────────────────────────────────
#> ℹ Channel: "C4-A1"
#> ℹ Epochs: 80
#> ℹ Frequency range: 0.5-30 Hz (60 bins)
#> ℹ Units: dB
grid <- expand.grid(epoch = sp$epochs, freq = sp$freqs)
grid$db <- as.vector(sp$power)
ggplot(grid, aes((epoch - 1) * 0.5, freq, fill = db)) + geom_raster() +
  scale_fill_gradientn(colours = unname(pal[c("ivory", "sand", "ochre", "vermillion", "bistre")])) +
  labs(x = "Minutes", y = "Frequency (Hz)", fill = "dB", title = "EEG spectrogram, C4-A1")
```

![](uc-staging-spectral_files/figure-html/spectrogram-1.png)

## Slow-wave activity

[`compute_swa()`](https://mrpheus.circadia-lab.uk/reference/compute_swa.md)
summarises slow-wave activity (0.5 to 4 Hz power) by stage, by hour of
sleep and as a decay across the night. It needs the staging as well as
the signal:

``` r

swa <- compute_swa(psg, stg)
#> `compute_swa()` is experimental: the decay is a simple log-linear fit and has not been validated.
#> This message is displayed once per session.
swa$by_stage
#> # A tibble: 5 × 4
#>   stage minutes mean_swa median_swa
#>   <chr>   <dbl>    <dbl>      <dbl>
#> 1 W         1.5    216.       191. 
#> 2 N2       17.5    116.       102. 
#> 3 N3        8.5    408.       416. 
#> 4 REM      12.5     81.4       77.6
#> 5 NREM     26      211.       122.
```

``` r

ggplot(swa$epochs, aes((epoch - 1) * 0.5, swa, colour = stage)) +
  geom_point(size = 1.6) + scale_colour_manual(values = stage_cols) + scale_y_log10() +
  labs(x = "Minutes", y = "SWA (a.u., log)", colour = NULL, title = "Slow-wave activity per epoch")
```

![](uc-staging-spectral_files/figure-html/swa-figure-1.png)

``` r

swa$decay
#> # A tibble: 1 × 4
#>   slope_per_h half_life_h    r2 n_epochs
#>         <dbl>       <dbl> <dbl>    <int>
#> 1        4.05          NA 0.588       52
```

The decay is a log-linear fit of SWA against time over the NREM epochs,
so it needs a whole night to mean much; over this 40-minute excerpt,
which goes from N2 into N3, the slope is positive and there is no
half-life. On a full recording the same call gives the fall of SWA
across the night.

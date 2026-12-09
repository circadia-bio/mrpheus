# Ingest, prepare and clean a recording

This article follows one recording from the file to a clean, epoched
object, and uses it to run the ingestion and cleaning functions:
[`read_edf()`](https://mrpheus.circadia-lab.uk/reference/read_edf.md),
[`read_annotations()`](https://mrpheus.circadia-lab.uk/reference/read_annotations.md),
[`prepare_psg()`](https://mrpheus.circadia-lab.uk/reference/prepare_psg.md),
[`preprocess_psg()`](https://mrpheus.circadia-lab.uk/reference/preprocess_psg.md),
[`remove_dc()`](https://mrpheus.circadia-lab.uk/reference/remove_dc.md),
[`detect_powerline()`](https://mrpheus.circadia-lab.uk/reference/detect_powerline.md),
[`notch_filter()`](https://mrpheus.circadia-lab.uk/reference/notch_filter.md),
[`bandpass_filter()`](https://mrpheus.circadia-lab.uk/reference/bandpass_filter.md),
[`detect_artifacts()`](https://mrpheus.circadia-lab.uk/reference/detect_artifacts.md),
[`correct_eog_regression()`](https://mrpheus.circadia-lab.uk/reference/correct_eog_regression.md)
and
[`correct_eog_ica()`](https://mrpheus.circadia-lab.uk/reference/correct_eog_ica.md).

The data are a 40-minute excerpt of recording *plm5* of the open [CAP
Sleep Database](https://physionet.org/content/capslpdb/1.0.0/) (Terzano
et al., 2001; Open Data Commons Attribution License): one EEG
derivation, an EOG, the chin EMG, an ECG, both tibialis anterior EMGs,
thoracic and abdominal effort, and SpO2. The excerpt is stored in
`vignettes/articles/data/` with its attribution; see
`data-raw/make_sample_data.py` for how it was made. Every figure and
table below is computed when the site is built.

``` r

rec_path <- file.path(data_dir, "cap-plm5-excerpt.edf")
```

## Reading an EDF

[`read_edf()`](https://mrpheus.circadia-lab.uk/reference/read_edf.md)
wraps `edfReader` and returns a tidy description of the recording. With
`only_header = TRUE` it reads just the header, which is instant even for
a whole night:

``` r

read_edf(rec_path, only_header = TRUE)
#> $header
#> Patient              : X X X X  
#> RecordingId          : CAP plm5 excerpt (decimated, ROC-LOC in uV)  
#> StartTime            : 2009-01-01 01:16:16 UTC  
#> Continuous recording : TRUE  
#> Labels               : C4-A1, ROC-LOC, EMG1-EMG2, ECG1-ECG2, DX1-DX2, SX1-SX2, TORACE, ADDOME, SAO2  
#> 
#> $path
#> [1] "/home/runner/work/mrpheus/mrpheus/vignettes/articles/data/cap-plm5-excerpt.edf"
#> 
#> attr(,"class")
#> [1] "mrpheus_edf_header"
```

The full read keeps one signal per channel, at its own sampling rate.
The `channels` argument reads only some of them:

``` r

rec <- read_edf(rec_path)
rec$channels[, c("label", "sample_rate", "phys_min", "phys_max", "transducer")]
#> # A tibble: 9 × 5
#>   label     sample_rate phys_min phys_max transducer   
#>   <chr>           <dbl>    <dbl>    <dbl> <chr>        
#> 1 C4-A1             128 -427.     427.    EEG C4-A1    
#> 2 ROC-LOC           128 -544.     544.    EOG          
#> 3 EMG1-EMG2         256 -195.     195.    EEG EMG1-EMG2
#> 4 ECG1-ECG2         256   -0.901    0.901 EEG ECG1-ECG2
#> 5 DX1-DX2           128 -341.     341.    EMG          
#> 6 SX1-SX2           128 -426.     426.    EMG          
#> 7 TORACE             64   -5.10     5.10  HP           
#> 8 ADDOME             64   -5.10     5.10  HP           
#> 9 SAO2                1 -100.0    100.0   Oximeter
only_eeg <- read_edf(rec_path, channels = c("C4-A1", "ROC-LOC"))
only_eeg$channels$label
#> [1] "C4-A1"   "ROC-LOC"
```

A look at 30 seconds of each channel, taken from REM sleep:

``` r

grab <- function(label, from, to) {
  s <- rec$signals[[label]]; sr <- s$sRate
  i <- seq(from * sr + 1, to * sr)
  data.frame(time = (i - 1) / sr, value = s$signal[i], channel = label)
}
raw <- do.call(rbind, lapply(c("C4-A1", "ROC-LOC", "EMG1-EMG2", "ECG1-ECG2", "DX1-DX2"), grab, from = 330, to = 360))
raw$channel <- factor(raw$channel, unique(raw$channel))
ggplot(raw, aes(time, value)) +
  geom_line(colour = pal[["bistre"]], linewidth = 0.25) +
  facet_grid(channel ~ ., scales = "free_y") +
  labs(x = "Seconds from the start of the excerpt", y = NULL, title = "Thirty seconds of REM sleep, as recorded")
```

![](uc-ingest-prepare_files/figure-html/raw-signals-1.png)

## Reading scored events

[`read_annotations()`](https://mrpheus.circadia-lab.uk/reference/read_annotations.md)
reads the event annotations that come with a recording, from an NSRR XML
file or from an EDF+ file, into one tibble of `onset_s`, `duration_s`
and `type`. Nothing is interpreted: `type` is the text the file gives.
To show it without needing a large download, the next chunk writes the
scored respiratory events of the second public recording used on this
site (the University College Dublin Sleep Apnea Database) into a small
NSRR-style XML file and reads them back:

``` r

ev <- read.csv(file.path(data_dir, "ucddb002-excerpt-events.csv"))
xml <- c('<?xml version="1.0" encoding="UTF-8"?>', "<PSGAnnotation>", "<ScoredEvents>",
         sprintf(paste0("<ScoredEvent><EventType>Respiratory|Respiratory</EventType>",
                        "<EventConcept>%s %s|%s</EventConcept><Start>%d</Start><Duration>%d</Duration></ScoredEvent>"),
                 ev$subtype, ev$kind, ev$type, ev$onset_s, ev$duration_s),
         "</ScoredEvents>", "</PSGAnnotation>")
xml_path <- tempfile(fileext = ".xml")
writeLines(xml, xml_path)

ann <- read_annotations(xml_path)
head(ann)
#> # A tibble: 6 × 3
#>   onset_s duration_s type                      
#>     <dbl>      <dbl> <chr>                     
#> 1     125         14 central hypopnea|HYP-C    
#> 2     213         22 central hypopnea|HYP-C    
#> 3     264         16 central hypopnea|HYP-C    
#> 4     303         16 central hypopnea|HYP-C    
#> 5     328         18 obstructive hypopnea|HYP-O
#> 6     360         19 obstructive apnea|APNEA-O
sort(table(ann$type), decreasing = TRUE)
#> 
#> obstructive hypopnea|HYP-O     central hypopnea|HYP-C 
#>                         44                         18 
#>  obstructive apnea|APNEA-O        mixed apnea|APNEA-M 
#>                          5                          2 
#>       mixed hypopnea|HYP-M 
#>                          1
```

## Preparing a recording

[`prepare_psg()`](https://mrpheus.circadia-lab.uk/reference/prepare_psg.md)
cuts the recording into epochs and decides what each channel is, by
matching its label against patterns. The result is an `mrpheus_psg`
object, with a `channel_map` that says which channel is EEG, EOG, EMG,
ECG, airflow, SpO2 and so on. Labels differ between laboratories, so it
is worth looking at the map:

``` r

psg_default <- prepare_psg(rec)
#> ℹ Segmenting into 80 epochs of 30 s each.
psg_default$channel_map
#> # A tibble: 9 × 4
#>   label     type  sample_rate bad  
#>   <chr>     <chr>       <dbl> <lgl>
#> 1 C4-A1     EEG           128 FALSE
#> 2 ROC-LOC   EOG           128 FALSE
#> 3 EMG1-EMG2 EMG           256 FALSE
#> 4 ECG1-ECG2 ECG           256 FALSE
#> 5 DX1-DX2   OTHER         128 FALSE
#> 6 SX1-SX2   OTHER         128 FALSE
#> 7 TORACE    OTHER          64 FALSE
#> 8 ADDOME    OTHER          64 FALSE
#> 9 SAO2      SPO2            1 FALSE
```

The defaults recognise the EEG, EOG, EMG, ECG and SpO2 channels here,
but the leg EMGs are labelled `DX1-DX2` and `SX1-SX2` and the effort
belts `TORACE` and `ADDOME`, which no default pattern matches. Each
channel type has a pattern argument, so a dataset’s own labels are one
argument away:

``` r

psg <- prepare_psg(rec, leg_emg_pattern = "DX1|SX1", effort_pattern = "TORACE|ADDOME")
#> ℹ Segmenting into 80 epochs of 30 s each.
psg
#> 
#> ── mrpheus PSG ─────────────────────────────────────────────────────────────────
#> ℹ Epochs: 80 x 30 s
#> ℹ Recording: 0.67 h
#> # A tibble: 9 × 4
#>   label     type    sample_rate bad  
#>   <chr>     <chr>         <dbl> <lgl>
#> 1 C4-A1     EEG             128 FALSE
#> 2 ROC-LOC   EOG             128 FALSE
#> 3 EMG1-EMG2 EMG             256 FALSE
#> 4 ECG1-ECG2 ECG             256 FALSE
#> 5 DX1-DX2   LEG_EMG         128 FALSE
#> 6 SX1-SX2   LEG_EMG         128 FALSE
#> 7 TORACE    EFFORT           64 FALSE
#> 8 ADDOME    EFFORT           64 FALSE
#> 9 SAO2      SPO2              1 FALSE
psg$channel_map
#> # A tibble: 9 × 4
#>   label     type    sample_rate bad  
#>   <chr>     <chr>         <dbl> <lgl>
#> 1 C4-A1     EEG             128 FALSE
#> 2 ROC-LOC   EOG             128 FALSE
#> 3 EMG1-EMG2 EMG             256 FALSE
#> 4 ECG1-ECG2 ECG             256 FALSE
#> 5 DX1-DX2   LEG_EMG         128 FALSE
#> 6 SX1-SX2   LEG_EMG         128 FALSE
#> 7 TORACE    EFFORT           64 FALSE
#> 8 ADDOME    EFFORT           64 FALSE
#> 9 SAO2      SPO2              1 FALSE
```

The `bad` column marks channels that are flat; `flat_threshold` sets how
flat counts. The object holds the signal of every channel in 30 s
epochs, which is what all the downstream functions work on.

## Cleaning the signals

The signal-level functions work on a plain numeric vector and the
sampling rate, so they are easy to try on their own. We take five
minutes of the EEG and damage it on purpose with a DC offset and a 50 Hz
hum:

``` r

sr <- 128
x <- rec$signals[["C4-A1"]]$signal[1:(sr * 300)]
tt <- (seq_along(x) - 1) / sr
x_bad <- x + 150 + 12 * sin(2 * pi * 50 * tt)
```

[`remove_dc()`](https://mrpheus.circadia-lab.uk/reference/remove_dc.md)
removes the mean, and
[`detect_powerline()`](https://mrpheus.circadia-lab.uk/reference/detect_powerline.md)
finds the mains frequency:

``` r

c(before = mean(x_bad), after = mean(remove_dc(x_bad)))
#>       before        after 
#> 1.500264e+02 2.380588e-15
detect_powerline(x_bad, sr)
#> [1] 50
```

[`notch_filter()`](https://mrpheus.circadia-lab.uk/reference/notch_filter.md)
removes it, and
[`bandpass_filter()`](https://mrpheus.circadia-lab.uk/reference/bandpass_filter.md)
keeps the EEG band. The spectrum shows what each step does:

``` r

psd <- function(v, label) {
  s <- stats::spec.pgram(v - mean(v), spans = c(7, 7), taper = 0.1, plot = FALSE)
  data.frame(freq = s$freq * sr, power = s$spec, signal = label)
}
x_notch <- notch_filter(x_bad, sr, freq = 50, harmonics = FALSE)
x_clean <- bandpass_filter(x_notch, sr, low_hz = 0.3, high_hz = 35)
spec <- rbind(psd(x_bad, "1 damaged"), psd(x_notch, "2 notch 50 Hz"), psd(x_clean, "3 band-pass 0.3 to 35 Hz"))
ggplot(spec, aes(freq, power, colour = signal)) +
  geom_line(linewidth = 0.5) + scale_y_log10() +
  scale_colour_manual(values = unname(pal[c("vermillion", "ochre", "slate")])) +
  labs(x = "Frequency (Hz)", y = "Power (a.u., log)", colour = NULL,
       title = "Mains hum removed, then the EEG band kept")
```

![](uc-ingest-prepare_files/figure-html/spectra-1.png)

[`preprocess_psg()`](https://mrpheus.circadia-lab.uk/reference/preprocess_psg.md)
applies the whole standard chain to every channel of the right type (DC
removal, a notch at the mains frequency and its harmonics, and a
band-pass for each signal type: EEG, EOG, EMG, ECG) and returns a new
`mrpheus_psg`:

``` r

clean <- preprocess_psg(psg, verbose = FALSE)
before <- unlist(lapply(psg$epochs, `[[`, "C4-A1"))
after  <- unlist(lapply(clean$epochs, `[[`, "C4-A1"))
spec2 <- rbind(psd(before, "before"), psd(after, "after"))
ggplot(spec2, aes(freq, power, colour = signal)) +
  geom_line(linewidth = 0.5) + scale_y_log10() +
  scale_colour_manual(values = unname(pal[c("sand", "bistre")])) +
  labs(x = "Frequency (Hz)", y = "Power (a.u., log)", colour = NULL, title = "EEG spectrum before and after preprocess_psg()")
```

![](uc-ingest-prepare_files/figure-html/preprocess-1.png)

## Finding artefact epochs

[`detect_artifacts()`](https://mrpheus.circadia-lab.uk/reference/detect_artifacts.md)
flags epochs with a large peak-to-peak amplitude or an excess of
high-frequency (muscle) power, with the reason for each:

``` r

art <- detect_artifacts(clean, verbose = FALSE)
head(art[art$artefact, ])
#> # A tibble: 3 × 5
#>   epoch artefact reason    peak_to_peak_uv hf_power_db
#>   <int> <lgl>    <chr>               <dbl>       <dbl>
#> 1    33 TRUE     amplitude            557.       -31.8
#> 2    43 TRUE     high_freq            360.       -30.6
#> 3    57 TRUE     amplitude            559.       -31.7
table(flagged = art$artefact)
#> flagged
#> FALSE  TRUE 
#>    77     3

ggplot(art, aes(epoch, peak_to_peak_uv, colour = artefact)) +
  geom_point(size = 1.4) +
  scale_colour_manual(values = unname(pal[c("slate", "vermillion")])) +
  labs(x = "Epoch (30 s)", y = "Peak-to-peak amplitude (uV)", colour = "Flagged",
       title = "Artefact detection per epoch")
```

![](uc-ingest-prepare_files/figure-html/artifacts-1.png)

## Correcting eye-movement artefacts

Eye movements and blinks leak into the EEG.
[`correct_eog_regression()`](https://mrpheus.circadia-lab.uk/reference/correct_eog_regression.md)
regresses the EOG out of each EEG channel. The effect is clearest in REM
sleep, where the eyes move; here is the REM epoch with the largest EOG
activity, before and after:

``` r

corr <- correct_eog_regression(clean, verbose = FALSE)
eog_sd <- vapply(clean$epochs, function(e) stats::sd(e[["ROC-LOC"]]), numeric(1))
ref <- read.csv(file.path(data_dir, "cap-plm5-excerpt-stages.csv"))
k <- which.max(ifelse(ref$stage == "REM", eog_sd, -Inf))
srr <- 128; tk <- (seq_len(30 * srr) - 1) / srr
cmp <- rbind(
  data.frame(time = tk, uv = clean$epochs[[k]][["C4-A1"]], what = "EEG before"),
  data.frame(time = tk, uv = corr$epochs[[k]][["C4-A1"]],  what = "EEG after"),
  data.frame(time = tk, uv = clean$epochs[[k]][["ROC-LOC"]], what = "EOG (reference)"))
cmp$what <- factor(cmp$what, c("EEG before", "EEG after", "EOG (reference)"))
ggplot(cmp, aes(time, uv)) +
  geom_line(colour = pal[["bistre"]], linewidth = 0.3) + facet_grid(what ~ ., scales = "free_y") +
  labs(x = sprintf("Seconds, epoch %d (REM)", k), y = "uV", title = "Eye-movement correction by regression")
```

![](uc-ingest-prepare_files/figure-html/eog-regression-1.png)

[`correct_eog_ica()`](https://mrpheus.circadia-lab.uk/reference/correct_eog_ica.md)
does the same with independent component analysis, which needs at least
two EEG channels. This excerpt has one, so this chunk makes a small
synthetic recording to show the idea: three EEG channels that each mix
three brain-like sources with a blink source, plus an EOG channel that
records the blinks:

``` r

set.seed(11)
sr_s <- 100; n_ep <- 10; n <- n_ep * 30 * sr_s; t <- (seq_len(n) - 1) / sr_s
brain <- sapply(1:3, function(i) as.numeric(stats::filter(rnorm(n), 0.85 - 0.1 * i, "recursive")) * 6)
blink <- numeric(n)
for (b in seq(3, max(t) - 3, by = 4.5)) blink <- blink + 150 * exp(-((t - b) / 0.15)^2)
mix <- matrix(c(1, .2, .3,  .3, 1, .2,  .2, .3, 1), 3, byrow = TRUE)
eeg <- brain %*% t(mix) + outer(blink, c(.9, .6, .4))
sig <- cbind(eeg, blink + rnorm(n, sd = 3)); colnames(sig) <- c("Fz", "Cz", "Pz", "EOG")
per <- 30 * sr_s
syn <- structure(list(
  edf = list(signals = lapply(setNames(colnames(sig), colnames(sig)), function(ch) list(signal = sig[, ch]))),
  epochs = lapply(seq_len(n_ep), function(e) lapply(setNames(colnames(sig), colnames(sig)),
                                                   function(ch) sig[((e - 1) * per + 1):(e * per), ch])),
  n_epochs = n_ep, epoch_s = 30,
  channel_map = tibble::tibble(label = colnames(sig), type = c("EEG", "EEG", "EEG", "EOG"),
                               sample_rate = sr_s, bad = FALSE)), class = "mrpheus_psg")
fixed <- correct_eog_ica(syn, verbose = FALSE)

chan <- function(p, ch) unlist(lapply(p$epochs, `[[`, ch))
cor_with_eog <- function(p) vapply(c("Fz", "Cz", "Pz"), function(ch) cor(chan(p, ch), chan(p, "EOG")), numeric(1))
round(rbind(before = cor_with_eog(syn), after = cor_with_eog(fixed)), 2)
#>          Fz  Cz   Pz
#> before 0.94 0.9 0.83
#> after  0.00 0.0 0.00
```

The correlation of each EEG channel with the blink reference falls to
about zero after the correction:

``` r

w <- t < 12
d <- rbind(data.frame(time = t[w], uv = chan(syn, "Cz")[w], what = "Cz before"),
           data.frame(time = t[w], uv = chan(fixed, "Cz")[w], what = "Cz after ICA"))
ggplot(d, aes(time, uv, colour = what)) + geom_line(linewidth = 0.35) +
  scale_colour_manual(values = unname(pal[c("sand", "bistre")])) +
  labs(x = "Seconds", y = "uV", colour = NULL, title = "Blinks removed from a synthetic EEG channel by ICA")
```

![](uc-ingest-prepare_files/figure-html/ica-figure-1.png)

## What next

The cleaned `clean` object is what the other articles use: sleep staging
and spectral analysis, spindles and slow oscillations, arousals and
respiratory events, REM and limb movements, and the cardiac functions.

# Respiratory events, oximetry and hypoxic burden

This article covers
[`detect_apneas()`](https://mrpheus.circadia-lab.uk/reference/detect_apneas.md),
[`compute_ahi()`](https://mrpheus.circadia-lab.uk/reference/compute_ahi.md),
[`summarise_ahi()`](https://mrpheus.circadia-lab.uk/reference/summarise_ahi.md),
[`compute_spo2()`](https://mrpheus.circadia-lab.uk/reference/compute_spo2.md),
[`summarise_spo2()`](https://mrpheus.circadia-lab.uk/reference/summarise_spo2.md),
[`compute_odi()`](https://mrpheus.circadia-lab.uk/reference/compute_odi.md)
and
[`compute_hypoxic_burden()`](https://mrpheus.circadia-lab.uk/reference/compute_hypoxic_burden.md).
All of them are **experimental**: they were written from the AASM rules
without access to expert-scored recordings, so the last part of this
article checks the detector against the technologist’s scoring to show
what the output looks like and how close it is.

The data are 90 minutes (epochs 441 to 620) of recording *ucddb002* of
the open [St. Vincent’s University Hospital / University College Dublin
Sleep Apnea Database](https://physionet.org/content/ucddb/1.0.0/) (Open
Data Commons Attribution License): oro-nasal airflow, two effort belts,
SpO2, snoring sound, body position and pulse, all at 8 Hz, with the
technologist’s sleep stages and scored respiratory events. One EEG
channel (C3A2) is kept only because
[`prepare_psg()`](https://mrpheus.circadia-lab.uk/reference/prepare_psg.md)
needs an EEG channel to count the epochs: this database’s EEG amplitudes
are not calibrated, so it is not analysed, and a recording with no EEG
at all, such as a respiratory polygraphy, cannot be prepared with the
current version.

``` r

rec <- read_edf(file.path(data_dir, "ucddb002-excerpt.edf"))
psg <- prepare_psg(rec)
#> ℹ Segmenting into 180 epochs of 30 s each.
psg$channel_map
#> # A tibble: 9 × 4
#>   label   type     sample_rate bad  
#>   <chr>   <chr>          <dbl> <lgl>
#> 1 C3A2    EEG              128 FALSE
#> 2 Flow    AIRFLOW            8 FALSE
#> 3 Sum     OTHER              8 FALSE
#> 4 ribcage OTHER              8 FALSE
#> 5 abdo    OTHER              8 FALSE
#> 6 SpO2    SPO2               8 FALSE
#> 7 Sound   SNORE              8 FALSE
#> 8 BodyPos POSITION           8 FALSE
#> 9 Pulse   PULSE              8 FALSE
stg <- read.csv(file.path(data_dir, "ucddb002-excerpt-stages.csv"))
scored <- read.csv(file.path(data_dir, "ucddb002-excerpt-events.csv"))
table(stg$stage)
#> 
#>  N1  N2  N3 REM   W 
#>  87  40  10  23  20
```

The channels are typed from their labels: `Flow` is the airflow, `Sum`,
`ribcage` and `abdo` are effort, and `Sound`, `BodyPos` and `Pulse` are
snoring, position and pulse. (The sleep stages come from the
technologist.)

## What the recording looks like

Five minutes with scored events shaded: the airflow falls and the SpO2
follows a little later.

``` r

sr <- 8
sig <- function(label) unlist(lapply(psg$epochs, `[[`, label))
w <- c(1500, 1800)                                     # seconds from the start of the excerpt
i <- seq(w[1] * sr + 1, w[2] * sr)
d <- rbind(data.frame(time = (i - 1) / sr, value = sig("Flow")[i], what = "Airflow"),
           data.frame(time = (i - 1) / sr, value = sig("abdo")[i], what = "Abdominal effort"),
           data.frame(time = (i - 1) / sr, value = sig("SpO2")[i], what = "SpO2 (%)"))
d$what <- factor(d$what, c("Airflow", "Abdominal effort", "SpO2 (%)"))
shade <- scored[scored$onset_s + scored$duration_s > w[1] & scored$onset_s < w[2], ]
ggplot(d, aes(time, value)) +
  geom_rect(data = shade, aes(xmin = onset_s, xmax = onset_s + duration_s, ymin = -Inf, ymax = Inf), inherit.aes = FALSE,
            fill = pal[["sand"]], alpha = 0.5) +
  geom_line(colour = pal[["bistre"]], linewidth = 0.3) +
  facet_grid(what ~ ., scales = "free_y") +
  labs(x = "Seconds from the start of the excerpt", y = NULL, title = "Airflow, effort and SpO2, with the scored events shaded")
```

![](uc-respiratory_files/figure-html/overview-1.png)

## Detecting apneas and hypopneas

[`detect_apneas()`](https://mrpheus.circadia-lab.uk/reference/detect_apneas.md)
works on the continuous airflow signal. An apnea is a fall of at least
90% in airflow amplitude from the pre-event baseline lasting at least 10
s; a hypopnea is a fall of at least 30% that is confirmed by an oxygen
desaturation or an arousal. Apneas are typed obstructive, central or
mixed from the effort channel when there is one. Given the staging, it
drops events that start in wake and says in which stage each event fell:

``` r

stg_tbl <- tibble::tibble(epoch = stg$epoch, stage = stg$stage)
res <- detect_apneas(psg, staging = stg_tbl)
#> `detect_apneas()` is experimental: its agreement with expert scoring has not been measured.
#> ✔ Detected 0 apneas and 35 hypopneas (aasm_recommended rule).
#> 
#> This message is displayed once per session.
res$summary
#> # A tibble: 1 × 6
#>   n_apneas n_hypopneas n_events n_obstructive n_central n_mixed
#>      <int>       <int>    <int>         <int>     <int>   <int>
#> 1        0          35       35             0         0       0
head(res$events)
#> # A tibble: 6 × 9
#>   epoch start_s end_s duration_s type     subtype desaturation arousal stage
#>   <int>   <dbl> <dbl>      <dbl> <chr>    <chr>          <dbl> <lgl>   <chr>
#> 1    13     363   377         14 hypopnea NA              3.22 FALSE   N1   
#> 2    15     447   462         15 hypopnea NA              3.98 FALSE   N1   
#> 3    17     493   512         19 hypopnea NA              3.98 FALSE   N1   
#> 4    18     533   552         19 hypopnea NA              3.98 FALSE   N1   
#> 5    22     648   667         19 hypopnea NA              4.81 FALSE   N1   
#> 6    24     691   703         12 hypopnea NA              3.86 FALSE   N1
```

By default the recommended AASM rule is used (hypopnea: 3% desaturation
or an arousal). There is no EEG in this excerpt, so no arousals can be
passed; the acceptable rule (4% desaturation, no arousals) is the
alternative:

``` r

res_acc <- detect_apneas(psg, staging = stg_tbl, hypopnea_rule = "aasm_acceptable")
#> ✔ Detected 0 apneas and 23 hypopneas (aasm_acceptable rule).
c(recommended = nrow(res$events), acceptable = nrow(res_acc$events))
#> recommended  acceptable 
#>          35          23
```

## AHI, by stage

[`compute_ahi()`](https://mrpheus.circadia-lab.uk/reference/compute_ahi.md)
divides the events by the total sleep time, and
[`summarise_ahi()`](https://mrpheus.circadia-lab.uk/reference/summarise_ahi.md)
gives the index for all sleep, NREM and REM (and by body position when a
position channel and its coding are given):

``` r

tst <- sum(stg$stage != "W") * 30 / 3600
c(tst_hours = round(tst, 2), ahi = round(compute_ahi(res, tst), 1))
#> tst_hours       ahi 
#>      1.33     26.20
summarise_ahi(res, stg_tbl)
#> # A tibble: 3 × 4
#>   group n_events hours   ahi
#>   <chr>    <int> <dbl> <dbl>
#> 1 all         35 1.33   26.2
#> 2 NREM        35 1.14   30.7
#> 3 REM          0 0.192   0
```

The same index from the technologist’s scoring, counting only events
that start in sleep:

``` r

ep_of <- function(t) floor(t / 30) + 1
in_sleep <- stg$stage[ep_of(scored$onset_s)] != "W"
c(scored_events = sum(in_sleep), scored_ahi = round(sum(in_sleep) / tst, 1))
#> scored_events    scored_ahi 
#>          67.0          50.2
```

(The body-position channel of this database is not documented, so its
coding is not assumed here;
[`summarise_ahi()`](https://mrpheus.circadia-lab.uk/reference/summarise_ahi.md)
takes the coding as `position_codes`, with the SHHS coding as the
default.)

## Compared with the scoring

An event is matched when a detected and a scored event overlap in time:

``` r

det <- res$events
overlap <- function(a0, a1, b0, b1) a0 < b1 & b0 < a1
hit_scored <- vapply(seq_len(nrow(scored)), function(i)
  any(overlap(scored$onset_s[i], scored$onset_s[i] + scored$duration_s[i], det$start_s, det$end_s)), logical(1))
hit_det <- vapply(seq_len(nrow(det)), function(i)
  any(overlap(det$start_s[i], det$end_s[i], scored$onset_s, scored$onset_s + scored$duration_s)), logical(1))
data.frame(
  scored = nrow(scored), scored_found = sum(hit_scored), sensitivity = round(mean(hit_scored), 2),
  detected = nrow(det), detected_in_scored = sum(hit_det), precision = round(mean(hit_det), 2))
#>   scored scored_found sensitivity detected detected_in_scored precision
#> 1     70           35         0.5       35                 35         1
```

The detections that exist are all inside scored events, but only half of
the scored events are found. Which ones are missed?

``` r

table(kind = scored$kind[!hit_scored], subtype = scored$subtype[!hit_scored])
#>           subtype
#> kind       central mixed obstructive
#>   apnea          0     1           1
#>   hypopnea       9     0          24
```

``` r

tl <- rbind(data.frame(start = scored$onset_s, end = scored$onset_s + scored$duration_s, who = "Scored"),
            data.frame(start = det$start_s, end = det$end_s, who = "Detected"))
ggplot(tl, aes(y = who)) +
  geom_segment(aes(x = start / 60, xend = end / 60, yend = who, colour = who), linewidth = 5) +
  scale_colour_manual(values = unname(pal[c("vermillion", "bistre")]), guide = "none") +
  labs(x = "Minutes from the start of the excerpt", y = NULL, title = "Scored and detected respiratory events")
```

![](uc-respiratory_files/figure-html/timeline-1.png)

Treat this as a look at the output, not a validation: it is one
90-minute excerpt from one person, and the detector is untested against
expert scoring in general.

## SpO2

[`compute_spo2()`](https://mrpheus.circadia-lab.uk/reference/compute_spo2.md)
summarises the SpO2 signal for every epoch (mean, minimum, and how much
is below a threshold) and marks readings outside the valid range as
dropouts;
[`summarise_spo2()`](https://mrpheus.circadia-lab.uk/reference/summarise_spo2.md)
reduces that to one row for a stretch of sleep:

``` r

sp <- compute_spo2(psg, spo2_channel = "SpO2", below = 90)
head(sp)
#> # A tibble: 6 × 8
#>   epoch n_samples n_valid valid  mean   min   max n_below
#>   <int>     <int>   <int> <lgl> <dbl> <dbl> <dbl>   <int>
#> 1     1       240     240 TRUE   93.7  92.8  94.9       0
#> 2     2       240     240 TRUE   93.7  92.7  94.9       0
#> 3     3       240     240 TRUE   94.3  92.7  94.9       0
#> 4     4       240     240 TRUE   93.5  92.0  94.9       0
#> 5     5       240     240 TRUE   93.9  92.1  94.9       0
#> 6     6       240     240 TRUE   93.6  92.8  94.2       0
summarise_spo2(sp, stage = stg$stage)
#> # A tibble: 1 × 5
#>   spo2_mean spo2_min spo2_max t90_min invalid_min
#>       <dbl>    <dbl>    <dbl>   <dbl>       <dbl>
#> 1      93.6     90.1     98.0       0           0
```

``` r

ggplot(sp, aes((epoch - 1) * 0.5, mean)) +
  geom_ribbon(aes(ymin = min, ymax = max), fill = pal[["sand"]], alpha = 0.6) +
  geom_line(colour = pal[["bistre"]]) +
  labs(x = "Minutes", y = "SpO2 (%)", title = "SpO2 per epoch: mean, with the minimum and maximum")
```

![](uc-respiratory_files/figure-html/spo2-figure-1.png)

## Oxygen desaturation index

[`compute_odi()`](https://mrpheus.circadia-lab.uk/reference/compute_odi.md)
counts the desaturations of at least 3 points (the threshold is an
argument) from a rolling baseline, per hour of sleep. It returns the
index with the desaturations attached:

``` r

odi <- compute_odi(psg, spo2_channel = "SpO2", tst_hours = tst, staging = stg_tbl)
#> `compute_odi()` is experimental: the definition is the common clinical one and has not been compared with other scorers.
#> This message is displayed once per session.
as.numeric(odi)
#> [1] 37.5
head(attr(odi, "events"))
#> # A tibble: 6 × 5
#>   start_s end_s duration_s nadir  drop
#>     <dbl> <dbl>      <dbl> <dbl> <dbl>
#> 1     521   541         20  90.9  5.02
#> 2     726   739         13  92.9  3.15
#> 3     786   798         12  92.1  3.94
#> 4     817   835         18  92.1  3.96
#> 5     854   879         25  90.9  5.05
#> 6     912   927         15  90.1  4.73
```

## Hypoxic burden

[`compute_hypoxic_burden()`](https://mrpheus.circadia-lab.uk/reference/compute_hypoxic_burden.md)
follows Azarbarzin and colleagues (2019): for each respiratory event,
the area between the SpO2 curve and a pre-event baseline (the highest
value in the 100 s before the event ends), over a search window taken
from the average SpO2 curve of all the events, summed and divided by
sleep time:

``` r

hb <- compute_hypoxic_burden(psg, res, tst_hours = tst)
#> `compute_hypoxic_burden()` is experimental: it depends on events that are not validated.
#> This message is displayed once per session.
hb$hypoxic_burden
#> [1] 60.48376
hb$search_window_s
#> [1] -6 42
head(hb$events)
#> # A tibble: 6 × 6
#>   start_s end_s baseline nadir valid_share area_pct_min
#>     <dbl> <dbl>    <dbl> <dbl>       <dbl>        <dbl>
#> 1     363   377     94.9  90.9           1        1.36 
#> 2     447   462     96.0  90.9           1        2.17 
#> 3     493   512     96.0  90.9           1        1.90 
#> 4     533   552     96.0  92.1           1        1.66 
#> 5     648   667     94.9  90.1           1        2.02 
#> 6     691   703     94.9  91.8           1        0.773
```

The search window comes from the average of the SpO2 curves aligned at
the end of each event, which falls, reaches a minimum and recovers; the
window is the time between the two maxima around that minimum:

``` r

ggplot(hb$ensemble, aes(t_s, spo2)) +
  annotate("rect", xmin = hb$search_window_s[1], xmax = hb$search_window_s[2], ymin = -Inf, ymax = Inf,
           fill = pal[["sand"]], alpha = 0.5) +
  geom_line(colour = pal[["bistre"]], linewidth = 0.9) + geom_vline(xintercept = 0, linetype = 2) +
  labs(x = "Seconds from the end of the event", y = "Mean SpO2 (%)",
       title = "The ensemble-average SpO2 curve and the search window")
```

![](uc-respiratory_files/figure-html/hb-figure-1.png)

It depends on the detected events, which are not validated, so it
inherits their uncertainty.

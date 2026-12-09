# Articles

### Getting started

- [Getting started with
  mrpheus](https://mrpheus.circadia-lab.uk/articles/getting-started.md):

### Workflows

- [MRI physiological signal
  processing](https://mrpheus.circadia-lab.uk/articles/mri-physiology.md):
- [Automatic AASM Sleep
  Staging](https://mrpheus.circadia-lab.uk/articles/sleep-staging.md):
- [PSG Preprocessing
  Pipeline](https://mrpheus.circadia-lab.uk/articles/eeg-preprocessing.md):
- [Spectral Analysis of Sleep
  EEG](https://mrpheus.circadia-lab.uk/articles/spectral-analysis.md):

### Use cases on real data

Every function run on small excerpts of open PhysioNet recordings, with
outputs and figures.

- [Ingest, prepare and clean a
  recording](https://mrpheus.circadia-lab.uk/articles/uc-ingest-prepare.md):

  Read an EDF, load scored events, type the channels, clean the signals
  and correct eye-movement artefacts, with every function run on a real
  excerpt.

- [Sleep staging and spectral
  analysis](https://mrpheus.circadia-lab.uk/articles/uc-staging-spectral.md):

  Automatic AASM staging checked against the scorer, hypnogram export,
  band power, temporal band power, spectrograms and slow-wave activity,
  on a real excerpt.

- [Spindles, slow oscillations and their
  coupling](https://mrpheus.circadia-lab.uk/articles/uc-spindles-so.md):

  Detect sleep spindles and slow oscillations, count them by stage,
  split spindles into slow and fast, and measure how spindles lock to
  the slow-oscillation phase, on a real excerpt.

- [Arousals, REM sleep and limb
  movements](https://mrpheus.circadia-lab.uk/articles/uc-rem-limbs-arousals.md):

  Detect EEG arousals, rapid eye movements, REM sleep without atonia and
  periodic limb movements, with an index for each, on a real excerpt
  with leg EMG.

- [Respiratory events, oximetry and hypoxic
  burden](https://mrpheus.circadia-lab.uk/articles/uc-respiratory.md):

  Detect apneas and hypopneas, compute the AHI and ODI, summarise SpO2
  and the hypoxic burden, and compare the detections with the
  technologist’s scoring, on a real overnight excerpt.

- [Heart rate and heart rate
  variability](https://mrpheus.circadia-lab.uk/articles/uc-cardiac.md):

  Detect heartbeats in the ECG, compute instantaneous heart rate, HRV by
  sleep stage, and respiration-locked frequency-domain HRV, on a real
  excerpt; plus reading a Philips MRI physiology log.

### Live demos

Fully executed examples requiring external data.

- [Sleep Staging: Live Walkthrough
  (SC4001E0)](https://mrpheus.circadia-lab.uk/articles/sleep-staging-demo.md):

  End-to-end automatic AASM sleep staging on a real 22-hour Sleep-EDF
  cassette recording, with posterior probability figures.

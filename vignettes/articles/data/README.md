# Sample data for the mrpheus articles

Two small excerpts of open-access PhysioNet recordings, used so that every function on the website runs on real
signals. Both databases are released under the **Open Data Commons Attribution License v1.0**; the excerpts keep
that license, and the attribution below must stay with them. Neither contains identifying information (the EDF
patient and recording fields are replaced and the dates are not real).

| File | What it is |
|---|---|
| `cap-plm5-excerpt.edf` | 40 minutes (epochs 601 to 680, N2, REM and N3) of recording `plm5` of the CAP Sleep Database: C4-A1 EEG, ROC-LOC EOG, chin EMG, ECG, both tibialis anterior EMGs, ribcage and abdomen effort and SpO2. The 512 Hz channels were decimated (EEG to 128 Hz, EMG and ECG to 256 Hz) and ROC-LOC was converted from mV to uV. |
| `cap-plm5-excerpt-stages.csv` | The scorer's sleep stage of each epoch of the excerpt. |
| `ucddb002-excerpt.edf` | 90 minutes (epochs 441 to 620) of recording `ucddb002` of the St. Vincent's University Hospital / University College Dublin Sleep Apnea Database, the 8 Hz respiratory channels (airflow, effort, SpO2, sound, body position and pulse) plus C3A2, kept only so that `prepare_psg()` can count epochs; its amplitudes are uncalibrated and it is not analysed. Byte-for-byte slice of the original file. |
| `ucddb002-excerpt-stages.csv`, `ucddb002-excerpt-events.csv` | The technologist's sleep stages and scored respiratory events for that stretch (seconds from the start of the excerpt). |

`data-raw/make_sample_data.py` rebuilds all of them, downloading only the byte ranges it needs.

## Attribution

* Terzano MG, Parrino L, Sherieri A, Chervin R, Chokroverty S, Guilleminault C, Hirshkowitz M, Mahowald M,
  Moldofsky H, Rosa A, Thomas R, Walters A. Atlas, rules, and recording techniques for the scoring of cyclic
  alternating pattern (CAP) in human sleep. *Sleep Med*. 2001;2(6):537-553. CAP Sleep Database, PhysioNet,
  <https://physionet.org/content/capslpdb/1.0.0/>.
* St. Vincent's University Hospital / University College Dublin Sleep Apnea Database, PhysioNet,
  <https://physionet.org/content/ucddb/1.0.0/>.
* Pollard T, Moody BE, Lehman L, Gow B, Fernandes C, Xie C, Johnson A, Mark RG, Heldt T. PhysioNet as a global
  platform for biomedical research. *Nature Health*. 2026. <https://doi.org/10.1038/s44360-026-00096-z>.

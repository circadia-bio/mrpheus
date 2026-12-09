#!/usr/bin/env python3
"""
Build the two small public-data excerpts that the mrpheus articles run on.

Both come from open-access PhysioNet databases (Open Data Commons Attribution License v1.0):

  * CAP Sleep Database, recording plm5 (Terzano et al. 2001):
      a 40-minute excerpt (N2 / REM / N3) with EEG, EOG, chin EMG, ECG, both
      tibialis anterior EMGs, ribcage and abdomen effort and SpO2. The 512 Hz
      channels are decimated (EEG to 128 Hz, EMG and ECG to 256 Hz) to keep the file small.
  * St. Vincent's University Hospital / UCD Sleep Apnea Database, recording ucddb002:
      a 90-minute excerpt of the respiratory channels (airflow, effort, SpO2, sound,
      body position, pulse, all 8 Hz, plus one EEG channel that is only there to define epochs) with the technologist-scored respiratory events and stages.

Only the byte ranges that are needed are downloaded (HTTP range requests), so the full
files (290 MB and 29 MB) are never fetched. Requires python3, numpy, scipy and curl.

    python3 data-raw/make_sample_data.py [output_dir]      # default: vignettes/articles/data
"""
import os, re, subprocess, sys
import numpy as np
from scipy.signal import decimate

OUT = sys.argv[1] if len(sys.argv) > 1 else "vignettes/articles/data"
CAP = "https://physionet.org/files/capslpdb/1.0.0/"
UCD = "https://physionet.org/files/ucddb/1.0.0/"
TMP = "/tmp/mrpheus_sample_data"
os.makedirs(OUT, exist_ok=True); os.makedirs(TMP, exist_ok=True)

def fetch(url, a, b, out):
    subprocess.run(["curl", "-sSL", "-m", "600", "-r", f"{a}-{b}", "-o", out, url], check=True)

def read_header(url):
    p = os.path.join(TMP, "hdr.bin"); fetch(url, 0, 8191, p); b = open(p, "rb").read()
    hl = int(b[184:192])
    if len(b) < hl: fetch(url, 0, hl - 1, p); b = open(p, "rb").read()
    ns = int(b[252:256]); fields = [("label", 16), ("transducer", 80), ("physdim", 8), ("physmin", 8), ("physmax", 8),
                                   ("digmin", 8), ("digmax", 8), ("prefilter", 80), ("nsamp", 8), ("reserved", 32)]
    o, tab = 256, {}
    for name, w in fields:
        tab[name] = [b[o + w * i:o + w * (i + 1)] for i in range(ns)]; o += w * ns
    return b[:hl], ns, tab, fields

def get_records(url, hl, rec_bytes, rec0, nrec):
    p = os.path.join(TMP, "rec.bin")
    fetch(url, hl + rec0 * rec_bytes, hl + (rec0 + nrec) * rec_bytes - 1, p)
    raw = open(p, "rb").read(); assert len(raw) == nrec * rec_bytes
    return raw

def fmt8(x):
    for p in (7, 6, 5, 4, 3):
        s = f"{x:.{p}g}"
        if len(s) <= 8: return s.ljust(8)
    raise ValueError(x)

def clock(h, rec0):                         # EDF start time field plus an offset, as hh.mm.ss
    t = (int(h[0:2]) * 3600 + int(h[3:5]) * 60 + int(h[6:8]) + rec0) % 86400
    return f"{t // 3600:02d}.{t % 3600 // 60:02d}.{t % 60:02d}"

# ---------------------------------------------------------------- UCDDB: byte-for-byte slice of the 8 Hz channels
def ucddb():
    url = UCD + "ucddb002.rec"; keep = ["C3A2", "Flow", "Sum", "ribcage", "abdo", "SpO2", "Sound", "BodyPos", "Pulse"]
    rec0, nrec = 440 * 30, 180 * 30                              # epochs 441-620 (3.67 to 5.17 h)
    hdr, ns, tab, fields = read_header(url)
    labs = [x.decode("latin1").strip() for x in tab["label"]]; idx = [labs.index(l) for l in keep]
    nsamp = [int(x) for x in tab["nsamp"]]; rec_bytes = 2 * sum(nsamp); hl = len(hdr)
    offs = np.concatenate([[0], np.cumsum([2 * n for n in nsamp])])
    raw = get_records(url, hl, rec_bytes, rec0, nrec)
    chunks = [raw[r * rec_bytes + offs[i]: r * rec_bytes + offs[i + 1]] for r in range(nrec) for i in idx]
    h = bytearray(hdr[:256]); h[0:8] = b"0       "
    h[8:88] = "X X X X".ljust(80).encode(); h[88:168] = "UCDDB ucddb002 excerpt (8 Hz channels)".ljust(80).encode()
    h[168:176] = b"01.01.02"; h[176:184] = clock(hdr[176:184].decode(), rec0).encode()
    h[184:192] = f"{256 + 256 * len(idx):<8d}".encode(); h[236:244] = f"{nrec:<8d}".encode(); h[252:256] = f"{len(idx):<4d}".encode()
    sig = b"".join(b"".join(tab[name][i] for i in idx) for name, _ in fields)
    open(os.path.join(OUT, "ucddb002-excerpt.edf"), "wb").write(bytes(h) + sig + b"".join(chunks))
    # reference stages (0 wake, 1 REM, 2 S1, 3 S2, 4 and 5 S3 and S4) and respiratory events
    st = [int(x) for x in subprocess.run(["curl", "-sSL", UCD + "ucddb002_stage.txt"], capture_output=True, text=True).stdout.split()]
    code = {0: "W", 1: "REM", 2: "N1", 3: "N2", 4: "N3", 5: "N3"}
    with open(os.path.join(OUT, "ucddb002-excerpt-stages.csv"), "w") as f:
        f.write("epoch,stage\n"); [f.write(f"{k + 1},{code[st[440 + k]]}\n") for k in range(180)]
    txt = subprocess.run(["curl", "-sSL", UCD + "ucddb002_respevt.txt"], capture_output=True, text=True).stdout
    h0 = int(hdr[176:184].decode()[0:2]) * 3600 + int(hdr[176:184].decode()[3:5]) * 60 + int(hdr[176:184].decode()[6:8])
    kind = {"APNEA": "apnea", "HYP": "hypopnea"}; sub = {"O": "obstructive", "C": "central", "M": "mixed"}
    with open(os.path.join(OUT, "ucddb002-excerpt-events.csv"), "w") as f:
        f.write("onset_s,duration_s,type,kind,subtype\n")
        for l in txt.replace("\r", "").split("\n"):
            m = re.match(r"\s*(\d\d):(\d\d):(\d\d)\s+(APNEA|HYP)-([OCM])\s+(?:(?:PB|CS)\s+)?(\d+)", l)
            if not m: continue
            t = int(m[1]) * 3600 + int(m[2]) * 60 + int(m[3]) - h0 - rec0
            if 0 <= t < nrec: f.write(f"{t},{m[6]},{m[4]}-{m[5]},{kind[m[4]]},{sub[m[5]]}\n")

# ---------------------------------------------------------------- CAP plm5: decimate the 512 Hz channels
def cap():
    url = CAP + "plm5.edf"
    keep = ["C4-A1", "ROC-LOC", "EMG1-EMG2", "ECG1-ECG2", "DX1-DX2", "SX1-SX2", "TORACE", "ADDOME", "SAO2"]
    q = {"C4-A1": 4, "EMG1-EMG2": 2, "ECG1-ECG2": 2}                  # decimation factors
    to_uv = {"ROC-LOC"}                                               # stored in mV in the source
    rec0, nrec = 600 * 30, 80 * 30                                    # epochs 601-680
    hdr, ns, tab, fields = read_header(url)
    labs = [x.decode("latin1").strip() for x in tab["label"]]
    nsamp = [int(x) for x in tab["nsamp"]]; rec_bytes = 2 * sum(nsamp); hl = len(hdr)
    offs = np.concatenate([[0], np.cumsum([2 * n for n in nsamp])])
    raw = np.frombuffer(get_records(url, hl, rec_bytes, rec0, nrec), dtype="<i2").reshape(nrec, rec_bytes // 2)
    cols = {}
    new = []                                                           # (label, transducer, dim, prefilter, data, per-record samples)
    for lab in keep:
        i = labs.index(lab); a, b = offs[i] // 2, offs[i + 1] // 2
        dig = raw[:, a:b].astype(float).reshape(-1)
        pmin, pmax = float(tab["physmin"][i]), float(tab["physmax"][i]); dmin, dmax = float(tab["digmin"][i]), float(tab["digmax"][i])
        x = (dig - dmin) * (pmax - pmin) / (dmax - dmin) + pmin
        dim = tab["physdim"][i].decode().strip()
        if lab in to_uv and dim == "mV": x, dim = x * 1000, "uV"
        pre = tab["prefilter"][i].decode().strip()
        if lab in q:
            x = decimate(x, q[lab], ftype="fir", zero_phase=True); pre = (pre + f" decimated x{q[lab]}").strip()[:80]
        spr = len(x) // nrec
        new.append((lab, tab["transducer"][i].decode().strip(), dim, pre, x, spr))
    ns2 = len(new); h = bytearray(hdr[:256]); h[0:8] = b"0       "
    h[8:88] = "X X X X".ljust(80).encode(); h[88:168] = "CAP plm5 excerpt (decimated, ROC-LOC in uV)".ljust(80).encode()
    h[168:176] = b"01.01.09"; h[176:184] = clock(hdr[176:184].decode(), rec0).encode()
    h[184:192] = f"{256 + 256 * ns2:<8d}".encode(); h[236:244] = f"{nrec:<8d}".encode(); h[252:256] = f"{ns2:<4d}".encode()
    cols = {k: [] for k in ["label", "transducer", "physdim", "physmin", "physmax", "digmin", "digmax", "prefilter", "nsamp", "reserved"]}
    data = []
    for lab, tr, dim, pre, x, spr in new:
        m = max(1e-6, float(np.abs(x).max()) * 1.02)
        dig = np.clip(np.round(x / m * 32767), -32767, 32767).astype("<i2")
        data.append(dig.reshape(nrec, spr))
        for k, v in [("label", lab.ljust(16)), ("transducer", tr.ljust(80)[:80]), ("physdim", dim.ljust(8)[:8]), ("physmin", fmt8(-m)), ("physmax", fmt8(m)),
                     ("digmin", "-32767".ljust(8)), ("digmax", "32767".ljust(8)), ("prefilter", pre.ljust(80)[:80]), ("nsamp", str(spr).ljust(8)), ("reserved", " " * 32)]:
            cols[k].append(v.encode("latin1"))
    sig = b"".join(b"".join(cols[k]) for k in cols)
    body = np.concatenate(data, axis=1).astype("<i2").tobytes()
    open(os.path.join(OUT, "cap-plm5-excerpt.edf"), "wb").write(bytes(h) + sig + body)
    # reference stages from the scorer's annotation file (clock times, aligned to the EDF start)
    txt = subprocess.run(["curl", "-sSL", CAP + "plm5.txt"], capture_output=True, text=True).stdout.replace("\r", "").split("\n")
    edf0 = sum(int(v) * w for v, w in zip(hdr[176:184].decode().split("."), (3600, 60, 1)))
    code = {"S0": "W", "S1": "N1", "S2": "N2", "S3": "N3", "S4": "N3", "REM": "REM"}; seq = {}
    for l in txt:
        p = l.split("\t")
        if len(p) >= 4 and p[2].startswith("SLEEP-") and p[2][6:] in code:
            hh, mm, ss = map(int, p[1].split(":")); t = hh * 3600 + mm * 60 + ss
            if t < edf0: t += 86400
            for k in range(int(p[3]) // 30): seq[(t - edf0) // 30 + k] = code[p[2][6:]]
    with open(os.path.join(OUT, "cap-plm5-excerpt-stages.csv"), "w") as f:
        f.write("epoch,stage\n"); [f.write(f"{k + 1},{seq[600 + k]}\n") for k in range(80)]

if __name__ == "__main__":
    ucddb(); cap()
    for f in sorted(os.listdir(OUT)):
        if f.startswith(("cap-", "ucddb")): print(f"{os.path.getsize(os.path.join(OUT, f)) / 1e6:6.2f} MB  {f}")

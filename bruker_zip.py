"""Read the spectrum Bruker TopSpin/IconNMR already processed, from the data folder
as it comes off the instrument (uploaded as a folder) or zipped.

Only the few small files needed are read (nothing is ever run):
pdata/<n>/1r and procs for the spectrum, and ../../acqus for the solvent.
"""
import io
import posixpath
import re
import tempfile
import zipfile
from pathlib import Path

import numpy as np
import nmrglue as ng

MAX_1R = 64 * 1024 * 1024
SOLVENT_NAMES = {"DMSO": "DMSO", "CDCL3": "CDCl3", "MEOD": "CD3OD", "CD3OD": "CD3OD", "D2O": "D2O",
                 "ACETONE": "Acetone-d6", "CD3CN": "CD3CN", "C6D6": "C6D6", "CD2CL2": "CD2Cl2",
                 "THF": "THF-d8", "TOL": "Toluene-d8", "TOLUENE": "Toluene-d8"}


def _norm(name):
    return name.replace("\\", "/").lstrip("/")


def candidates(names):
    """Processed spectra among these file names, best first: (label, pdata folder)."""
    names = set(names)
    out = []
    for n in names:
        if posixpath.basename(n) == "1r" and posixpath.join(posixpath.dirname(n), "procs") in names:
            d = posixpath.dirname(n)                     # .../<expno>/pdata/<procno>
            parts = d.split("/")
            if len(parts) >= 3 and parts[-2] == "pdata":
                label = "/".join(p for p in parts[:-2][-2:] if p) + f" (processing {parts[-1]})"
                out.append((label, d))
    out.sort(key=lambda t: (t[1].split("/")[-1] != "1", t[1]))
    return out


def _from_files(files, size):
    """files: {path: function giving the bytes}; size: {path: byte count}."""
    cands = candidates(files)
    if not cands:
        raise ValueError("no processed spectrum (pdata/1/1r and procs) was found")
    label, d = cands[0]
    if size[d + "/1r"] > MAX_1R:
        raise ValueError("the spectrum file is unexpectedly large")
    with tempfile.TemporaryDirectory() as tmp:
        pd_ = Path(tmp) / "pdata"
        pd_.mkdir()
        for f in ("1r", "procs"):
            (pd_ / f).write_bytes(files[d + "/" + f]())
        dic, data = ng.bruker.read_pdata(str(pd_), read_procs=True, read_acqus=False, scale_data=True)
    acqus = posixpath.join(posixpath.dirname(posixpath.dirname(d)), "acqus")
    solvent = None
    if acqus in files:
        m = re.search(rb"##\$SOLVENT=\s*<([^>]*)>", files[acqus]())
        if m:
            solvent = SOLVENT_NAMES.get(m.group(1).decode(errors="ignore").strip().upper())
    p = dic["procs"]
    data = np.asarray(data).real
    if data.ndim != 1:
        raise ValueError("this is not a 1D spectrum")
    si = data.shape[-1]
    ppm = p["OFFSET"] - np.arange(si) * (p["SW_p"] / p["SF"]) / si
    return ppm, data, solvent, label, float(p["SF"])


def read(zip_bytes_or_path, with_mhz=False):
    """From a zip. Returns ppm, intensity, solvent recorded in acqus (or None), label, and with
    with_mhz=True also the spectrometer frequency in MHz."""
    with zipfile.ZipFile(zip_bytes_or_path) as zf:
        infos = {_norm(i.filename): i for i in zf.infolist() if not i.is_dir()}
        files = {n: (lambda i=i: zf.read(i)) for n, i in infos.items()}
        out = _from_files(files, {n: i.file_size for n, i in infos.items()})
    return out if with_mhz else out[:4]


def read_folder(uploaded, with_mhz=False):
    """From the files of an uploaded folder: a list of objects with .name (the path
    inside the folder, as the browser sends it) and .getvalue(). Returns what read() does."""
    by = {_norm(f.name): f for f in uploaded}
    if not any("/" in n for n in by):
        raise ValueError("the files arrived without their folder names, which can happen when a folder "
                         "is dragged in; click Browse files and choose the folder instead")
    files = {n: (lambda f=f: f.getvalue()) for n, f in by.items()}
    out = _from_files(files, {n: getattr(f, "size", None) or len(f.getvalue()) for n, f in by.items()})
    return out if with_mhz else out[:4]

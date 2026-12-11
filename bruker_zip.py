"""Read the spectrum Bruker TopSpin/IconNMR already processed, straight from a zipped data folder.

Only the few small files needed are taken out of the zip (never run, never all of it):
pdata/<n>/1r and procs for the spectrum, and ../../acqus for the solvent.
"""
import posixpath
import re
import tempfile
import zipfile
from pathlib import Path

import numpy as np
import nmrglue as ng

MAX_1R = 64 * 1024 * 1024
SOLVENT_NAMES = {"DMSO": "DMSO", "CDCL3": "CDCl3", "MEOD": "CD3OD", "CD3OD": "CD3OD", "D2O": "D2O"}


def candidates(zf):
    """Processed spectra in the zip, best first: (label, pdata dir inside the zip)."""
    names = set(zf.namelist())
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


def read(zip_bytes_or_path, pdata_dir=None):
    """Return ppm, intensity, solvent name from acqus (or None), and the label used."""
    with zipfile.ZipFile(zip_bytes_or_path) as zf:
        cands = candidates(zf)
        if not cands:
            raise ValueError("no processed spectrum (pdata/1/1r) in this zip")
        label, d = next((c for c in cands if c[1] == pdata_dir), cands[0])
        if zf.getinfo(d + "/1r").file_size > MAX_1R:
            raise ValueError("the spectrum file in this zip is unexpectedly large")
        with tempfile.TemporaryDirectory() as tmp:
            pd_ = Path(tmp) / "pdata"
            pd_.mkdir()
            for f in ("1r", "procs"):
                (pd_ / f).write_bytes(zf.read(d + "/" + f))
            dic, data = ng.bruker.read_pdata(str(pd_), read_procs=True, read_acqus=False, scale_data=True)
        acqus_name = posixpath.join(posixpath.dirname(posixpath.dirname(d)), "acqus")
        solvent = None
        if acqus_name in zf.namelist():
            m = re.search(rb"##\$SOLVENT=\s*<([^>]*)>", zf.read(acqus_name))
            if m:
                solvent = SOLVENT_NAMES.get(m.group(1).decode(errors="ignore").strip().upper())
    p = dic["procs"]
    data = np.asarray(data).real
    if data.ndim != 1:
        raise ValueError("this is not a 1D spectrum")
    si = data.shape[-1]
    ppm = p["OFFSET"] - np.arange(si) * (p["SW_p"] / p["SF"]) / si
    return ppm, data, solvent, label

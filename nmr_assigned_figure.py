"""
Assigned 1H NMR figure, with the assignment proposed for you.

You give the script three things: the spectrum (a MestReNova XY export), the
structure (SMILES, or a .mol file saved from MestReNova or ChemDraw) and the
NMR solvent. It then

  1. re-references the spectrum to the solvent residual (in D2O it keeps the
     file's own reference unless the water peak shows it is clearly off),
  2. finds the proton environments in the structure (symmetry-equivalent
     protons share a letter), estimates their shifts (by default with the free
     nmrdb.org predictor; or built-in rules offline, or shifts you supply in a
     CSV) and letters them
     a, b, c ... from high to low ppm,
  3. picks and integrates the peaks,
  4. proposes which letter belongs on which peak (by estimated shift, by
     number of protons and, as a cross-check, by splitting pattern; two or
     three letters may share one peak where their signals overlap), shows the
     proposal with a score for each of the four textbook clues, and asks you to
     accept or correct it,
  5. draws the finished figure (7.2 in wide, 400 dpi).

Your answers are saved next to the CSV, so the next run can reuse them.

Run:  python nmr_assigned_figure.py          (in Jupyter:  %run nmr_assigned_figure.py )
      add  --yes  to accept the proposal or saved answers without questions.

Requires: python -m pip install numpy pandas scipy matplotlib pillow rdkit
"""
import io
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from PIL import Image
from scipy.ndimage import gaussian_filter1d, uniform_filter1d
from scipy.optimize import linear_sum_assignment
from scipy.signal import find_peaks as signal_peaks
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

def _trapz(yv, xv):
    """Trapezoid-rule area; written out so it works with every NumPy version
    (NumPy 2 renamed np.trapz to np.trapezoid and later removed the old name)."""
    yv, xv = np.asarray(yv, float), np.asarray(xv, float)
    return float(np.sum((yv[1:] + yv[:-1]) * np.diff(xv)) / 2)

# ----------------------------------------------------------------------------
# CONFIG: the only part you need to edit
# ----------------------------------------------------------------------------
CONFIG = dict(
    csv="20240815_TC29_H_MeOD.1.fid.csv",           # MestReNova XY export (ppm, intensity)
    structure="C=C(C)C(=O)OCC(O)CO",                # SMILES, or a .mol file name
    name="GmMA (2,3-dihydroxypropyl methacrylate)",  # caption under the structure
    solvent="CD3OD",                                # a key of SOLVENTS below, e.g. CD3OD, DMSO, CDCl3
    out="GmMA_1H_NMR_assigned.png",                 # .png, .pdf or .svg
    xlim=None,                                      # e.g. (6.5, 1.0); None = automatic
    min_peak=0.02,                                  # ignore peaks smaller than this fraction of the largest
    label_exchangeable=False,                       # True to letter OH / NH protons too
    mhz=500,                                        # spectrometer frequency (MHz), to give J in Hz
    splitting=True,                                 # also use the splitting (n+1) pattern as a check
    shifts="nmrdb",                                 # where the shift estimates come from:
                                                    #   "nmrdb"  free nmrdb.org predictor (default; needs
                                                    #            internet the first time, then saved)
                                                    #   "rules"  built-in rules (fully offline)
                                                    #   "my_shifts.csv"  your own predicted shifts
                                                    #   (e.g. from MestReNova); see the README
)

# Solvent peaks, from G. R. Fulmer, A. J. M. Miller, N. H. Sherden, H. E. Gottlieb, A. Nudelman,
# B. M. Stoltz, J. E. Bercaw and K. I. Goldberg, Organometallics 2010, 29, 2176-2179, Table 1.
# For each solvent: the residual peak used to re-reference the spectrum (ref, the window it is
# searched in, and the half-width of its own narrow multiplet), and every other solvent peak to mark
# in grey as (label, low ppm, high ppm). The water peak moves with temperature, the amount of water and
# what is dissolved, so its window is wider than the residual's.
SOLVENT_SOURCE = ("G. R. Fulmer, A. J. M. Miller, N. H. Sherden, H. E. Gottlieb, A. Nudelman, B. M. Stoltz, "
                  "J. E. Bercaw and K. I. Goldberg, Organometallics 2010, 29, 2176-2179 (Table 1)")
SOLVENTS = {
    "CD3OD": dict(name="CD3OD (methanol-d4)", ref=3.31, window=(3.28, 3.36), core=0.015, label="CD$_3$OD",
                  lit=[("residual CHD2OD", 3.31), ("water (HDO)", 4.87)],
                  others=[("HDO", 4.70, 5.00)]),
    "DMSO": dict(name="DMSO-d6", ref=2.50, window=(2.47, 2.54), core=0.015, label="DMSO",
                 lit=[("residual DMSO-d5", 2.50), ("water", 3.33)],
                 others=[("H$_2$O", 3.28, 3.38)]),
    "CDCl3": dict(name="CDCl3 (chloroform-d)", ref=7.26, window=(7.22, 7.30), core=0.01, label="CHCl$_3$",
                  lit=[("residual CHCl3", 7.26), ("water", 1.56)],
                  others=[("H$_2$O", 1.50, 1.62)]),
    "D2O": dict(name="D2O", ref=4.79, window=(4.60, 5.00), core=0.10, label="HDO",
                lit=[("residual HDO", 4.79)], others=[],
                # HDO moves with temperature and pH (about 4.6 to 5.0 ppm), and D2O spectra are usually
                # referenced to DSS or TSP already, so the file's own scale is kept unless it is clearly
                # off: the tallest peak sits in check_window but more than trust ppm from 4.79
                trust=0.25, check_window=(4.30, 5.30)),
    "Acetone-d6": dict(name="Acetone-d6", ref=2.05, window=(2.02, 2.09), core=0.015,
                       label="acetone-d$_5$", lit=[("residual acetone-d5", 2.05), ("water", 2.84)],
                       others=[("H$_2$O", 2.78, 2.90)]),
    "CD3CN": dict(name="CD3CN (acetonitrile-d3)", ref=1.94, window=(1.91, 1.98), core=0.015,
                  label="CD$_2$HCN", lit=[("residual CD2HCN", 1.94), ("water", 2.13)],
                  others=[("H$_2$O", 2.08, 2.18)]),
    "C6D6": dict(name="C6D6 (benzene-d6)", ref=7.16, window=(7.12, 7.20), core=0.01, label="C$_6$D$_5$H",
                 lit=[("residual C6D5H", 7.16), ("water", 0.40)],
                 others=[("H$_2$O", 0.34, 0.46)]),
    "CD2Cl2": dict(name="CD2Cl2 (dichloromethane-d2)", ref=5.32, window=(5.29, 5.36), core=0.01,
                   label="CHDCl$_2$", lit=[("residual CHDCl2", 5.32), ("water", 1.52)],
                   others=[("H$_2$O", 1.46, 1.58)]),
    "THF-d8": dict(name="THF-d8", ref=3.58, window=(3.55, 3.62), core=0.02, label="THF-d$_7$",
                   lit=[("residual THF-d7", 3.58), ("residual THF-d7", 1.72), ("water", 2.46)],
                   others=[("THF-d$_7$", 1.69, 1.75), ("H$_2$O", 2.40, 2.52)]),
    "Toluene-d8": dict(name="Toluene-d8", ref=2.08, window=(2.05, 2.12), core=0.015, label="toluene-d$_7$",
                       lit=[("residual CD2H", 2.08), ("residual aromatic", 6.97), ("residual aromatic", 7.01),
                            ("residual aromatic", 7.09), ("water", 0.43)],
                       others=[("toluene-d$_7$", 6.955, 6.985), ("toluene-d$_7$", 6.995, 7.025),
                               ("toluene-d$_7$", 7.075, 7.105), ("H$_2$O", 0.37, 0.49)]),
}


def water_window(solvent):
    """The (low, high) ppm window in which a peak is marked as water, or None (D2O: water is the residual)."""
    return next(((lo, hi) for lab, lo, hi in SOLVENTS[solvent]["others"] if "O" in lab), None)


def solvent_peaks_text(solvent):
    """The solvent peaks looked for, in words: 'residual CHD2OD 3.31, water (HDO) 4.87 ppm'."""
    return ", ".join(f"{what} {ppm:.2f}" for what, ppm in SOLVENTS[solvent]["lit"]) + " ppm"
BLUE, GREY = "#1F4E9C", "0.45"
DPI, FIG_W = 400, 7.2           # full page width; use 3.5 for one journal column
BOND_PX, FONT_PX = 80, 40       # at 400 dpi: 0.2 in bonds, ~7 pt atom labels


# ----------------------------------------------------------------------------
# spectrum
# ----------------------------------------------------------------------------
def load_spectrum(path, solvent):
    d = pd.read_csv(path, sep=None, engine="python", header=None, usecols=[0, 1], names=["ppm", "I"])
    d = d.apply(pd.to_numeric, errors="coerce").dropna().sort_values("ppm")
    x, y = d.ppm.to_numpy(), d.I.to_numpy()
    y = y - np.median(y)
    s = SOLVENTS[solvent]
    if s.get("trust"):
        return _keep_reference_unless_off(x, y, solvent)
    w = (x > s["window"][0]) & (x < s["window"][1])
    if w.any():
        # take the peak closest to the expected position, not simply the tallest:
        # a sample multiplet next to the residual can be taller than it
        # (smoothed first, so the fine lines of the residual multiplet count as one peak)
        xw = x[w]
        yw = gaussian_filter1d(y, 0.004 / abs(np.median(np.diff(x))))[w]
        pk, _ = signal_peaks(yw, height=0.1 * yw.max())
        best = pk[np.argmin(np.abs(xw[pk] - s["ref"]))] if len(pk) else np.argmax(yw)
        shift = xw[best] - s["ref"]
        x = x - shift
        print(f"Re-referenced to {s['ref']} ppm ({solvent}) by {-shift:+.3f} ppm.")
    else:
        print("Solvent residual not found in the exported range; spectrum left as exported.")
    return x, y


def _segments(x, y):
    """Split the spectrum into multiplets.

    1. Stretches where the signal rises clearly above the baseline.
    2. Inside a stretch, cut at deep valleys of a smoothed trace, so neighbouring
       multiplets separate while the lines of one multiplet stay together.
    3. Re-join two touching pieces whose centres are closer than a large J
       (0.06 ppm), e.g. the two halves of one doublet of doublets.
    """
    step = abs(np.median(np.diff(x)))
    noise = 1.4826 * np.median(np.abs(y - np.median(y)))
    sm = uniform_filter1d(y, max(3, int(0.002 / step)))
    T = max(8 * noise, 0.002 * np.percentile(sm, 99.97))
    on = sm > T
    edges = np.flatnonzero(np.diff(np.r_[0, on.astype(int), 0]))
    runs = []
    for a, b in zip(edges[::2], edges[1::2] - 1):
        if runs and x[a] - x[runs[-1][1]] < 0.02:
            runs[-1] = (runs[-1][0], b)
        else:
            runs.append((a, b))
    g = gaussian_filter1d(y, 0.008 / step)
    pieces = []
    for a, b in runs:
        seg = g[a:b + 1]
        pk, _ = signal_peaks(seg, height=T, prominence=max(3 * T, 0.02 * seg.max()))
        cuts = [l + int(np.argmin(seg[l:r + 1])) for l, r in zip(pk[:-1], pk[1:])
                if seg[l + int(np.argmin(seg[l:r + 1]))] < 0.5 * min(seg[l], seg[r])]
        bounds = [0] + cuts + [len(seg) - 1]
        run_pieces = [[a + s, a + e] for s, e in zip(bounds[:-1], bounds[1:])]
        centre = lambda p: np.sum(x[p[0]:p[1] + 1] * np.clip(y[p[0]:p[1] + 1], 0, None)) / \
            max(np.sum(np.clip(y[p[0]:p[1] + 1], 0, None)), 1e-12)
        joined = [run_pieces[0]]
        for p in run_pieces[1:]:
            if abs(centre(p) - centre(joined[-1])) < 0.06:
                joined[-1] = [joined[-1][0], p[1]]
            else:
                joined.append(p)
        pieces += [(x[s] - (0.005 if s == a else 0), x[e] + (0.005 if e == b else 0)) for s, e in joined]
    return pieces


def find_peaks(x, y, solvent, min_peak):
    """Group the spectrum into multiplets and integrate each one."""
    s = SOLVENTS[solvent]
    solv = [(s["label"], s["ref"] - s["core"], s["ref"] + s["core"])] + list(s["others"])
    # a sample multiplet that runs into a solvent peak (e.g. a CH2 at 2.47 next to DMSO, or a
    # quartet at 3.39 next to water) is split off from it: the solvent keeps only its own window
    sm = gaussian_filter1d(y, 0.002 / abs(np.median(np.diff(x))))

    def has_top(lo, hi):     # a real peak top inside (lo, hi), not just the solvent's shoulder
        m = (x > lo) & (x < hi)
        if m.sum() < 3:
            return False
        xs, ys = x[m], sm[m]
        k = int(np.argmax(ys))
        return 0 < k < len(ys) - 1 and min(xs[k] - lo, hi - xs[k]) > 0.003

    # the residual (always present): keep only its narrow core
    c0, c1 = s["ref"] - s["core"], s["ref"] + s["core"]
    segs = []
    for lo, hi in _segments(x, y):
        if lo < c0 < hi or lo < c1 < hi:
            if c0 - lo > 0.02:
                segs.append((lo, c0))
            segs.append((max(lo, c0), min(hi, c1)))
            if hi - c1 > 0.02:
                segs.append((c1, hi))
        else:
            segs.append((lo, hi))
    # water / HDO: split only a stretch whose highest point is the water peak, and keep a side piece
    # separate only if it holds a peak of its own (not just the water's shoulder)
    for _, c0, c1 in s["others"]:
        out = []
        for lo, hi in segs:
            m = (x >= lo) & (x <= hi)
            top = x[m][np.argmax(sm[m])] if m.any() else None
            if not (lo < c0 < hi or lo < c1 < hi) or top is None or not c0 <= top <= c1:
                out.append((lo, hi))
                continue
            mid_lo, mid_hi = max(lo, c0), min(hi, c1)
            if c0 - lo > 0.02 and has_top(lo, c0):
                out.append((lo, c0))
            else:
                mid_lo = lo
            if hi - c1 > 0.02 and has_top(c1, hi):
                out.append((c1, hi))
            else:
                mid_hi = hi
            out.append((mid_lo, mid_hi))
        segs = sorted(out)
    peaks = []
    for lo, hi in segs:
        m = (x >= lo) & (x <= hi)
        area = _trapz(np.clip(y[m], 0, None), x[m])
        if area <= 0:
            continue
        centre = float(np.sum(x[m] * np.clip(y[m], 0, None)) / np.sum(np.clip(y[m], 0, None)))
        top = float(x[m][np.argmax(y[m])])
        kind = next((name for name, a, b in solv if a <= top <= b), None)
        peaks.append(dict(lo=float(lo), hi=float(hi), centre=centre, top=top, height=float(y[m].max()),
                          area=float(area), solvent=kind))
    biggest = max((p["area"] for p in peaks if not p["solvent"]), default=1.0)
    peaks = [p for p in peaks if p["solvent"] or p["area"] >= min_peak * biggest]
    peaks.sort(key=lambda p: -p["centre"])
    for n, p in enumerate(peaks, start=1):
        p["n"] = n
    return peaks


# ----------------------------------------------------------------------------
# structure: proton environments and rough shift estimates
# ----------------------------------------------------------------------------
def _keep_reference_unless_off(x, y, solvent):
    """For a solvent whose residual moves (D2O): keep the spectrum's own reference, and re-reference
    only when it is clearly off, that is when the tallest peak is the water but sits more than
    SOLVENTS[solvent]["trust"] ppm from its usual place. Locking on to the nearest peak instead can
    pick a sample peak beside the water (tested on 73 BMRB spectra in D2O, Dec 2026)."""
    s = SOLVENTS[solvent]
    lo, hi = s["check_window"]
    sm = gaussian_filter1d(y, 0.004 / abs(np.median(np.diff(x))))
    top = float(x[int(np.argmax(sm))])
    if lo < top < hi and abs(top - s["ref"]) > s["trust"]:
        shift = top - s["ref"]
        x = x - shift
        print(f"Re-referenced to {s['ref']} ppm ({solvent}) by {-shift:+.3f} ppm: the water peak was "
              f"at {top:.2f} ppm, too far from {s['ref']} for the spectrum's own reference to be right.")
    else:
        print(f"Kept the spectrum's own reference ({solvent}: the water peak moves with temperature "
              f"and pH, so it is used only when the spectrum is clearly off).")
    return x, y


def load_structure(s):
    mol = Chem.MolFromMolFile(s) if str(s).lower().endswith((".mol", ".sdf")) else Chem.MolFromSmiles(s)
    if mol is None:
        raise ValueError(f"RDKit could not read the structure: {s!r}")
    rdDepictor.SetPreferCoordGen(True)
    rdDepictor.Compute2DCoords(mol)
    return mol


def _carbonyl(a):        # C=O or C=S carbon
    return a.GetSymbol() == "C" and any(
        b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(a).GetSymbol() in ("O", "S")
        for b in a.GetBonds())


def _nitrile(a):
    return a.GetSymbol() == "C" and any(b.GetBondType() == Chem.BondType.TRIPLE for b in a.GetBonds())


def _alkene(a):          # C=C carbon
    return a.GetSymbol() == "C" and not a.GetIsAromatic() and any(
        b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(a).GetSymbol() == "C" for b in a.GetBonds())


def _alpha(nb, a):
    """Shift increment for protons on atom a from its neighbour nb (rough additivity rules)."""
    s = nb.GetSymbol()
    others = [n for n in nb.GetNeighbors() if n.GetIdx() != a.GetIdx()]
    if s == "O":
        return 2.8 if any(_carbonyl(n) for n in others) else 2.2
    if s == "N":
        return 1.9 if any(_carbonyl(n) for n in others) else 1.4
    if s == "S":
        return 2.0 if any(_carbonyl(n) for n in others) else 1.2
    if s in ("F", "Cl", "Br", "I"):
        return {"F": 3.0, "Cl": 2.1, "Br": 2.0, "I": 1.9}[s]
    if s == "C":
        if _carbonyl(nb):
            return 0.9
        if nb.GetIsAromatic():
            return 1.3
        if _nitrile(nb):
            return 1.0
        if _alkene(nb):
            return 0.7
    return 0.0


def _beta(nb, a):
    """Smaller increment from groups two bonds away (only through a carbon neighbour)."""
    inc = 0.0
    if nb.GetSymbol() != "C":
        return inc
    for n2 in nb.GetNeighbors():
        if n2.GetIdx() == a.GetIdx():
            continue
        s = n2.GetSymbol()
        if s == "O":   # ester/acyloxy O shifts more than OH or ether O
            inc += 0.25 if any(_carbonyl(n3) for n3 in n2.GetNeighbors() if n3.GetIdx() != nb.GetIdx()) else 0.1
        elif s == "N":
            inc += 0.2
        elif s in ("S", "Cl", "Br", "I"):
            inc += 0.4
        elif _nitrile(n2):
            inc += 0.4
        elif _carbonyl(n2) or n2.GetIsAromatic():
            inc += 0.2
    return inc


def estimate_shifts(a):
    """Rough 1H shift(s) for the protons on atom a; two values for a terminal =CH2."""
    s, nH = a.GetSymbol(), a.GetTotalNumHs()
    if s == "O":
        return [11.5] if any(_carbonyl(n) for n in a.GetNeighbors()) else [4.5]
    if s == "N":
        return [7.5] if any(_carbonyl(n) for n in a.GetNeighbors()) else [2.5]
    if s != "C":
        return [2.0]
    if a.GetIsAromatic():
        return [7.2]
    if _carbonyl(a):
        return [9.7]
    if _alkene(a):
        partner = next(b.GetOtherAtom(a) for b in a.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE)
        conj = any(_carbonyl(n) for n in partner.GetNeighbors() if n.GetIdx() != a.GetIdx()) or \
            any(_carbonyl(n) for n in a.GetNeighbors())
        if nH == 2:
            if conj:
                return [6.35, 5.85] if partner.GetTotalNumHs() else [6.1, 5.6]
            return [5.0, 4.9]
        return [6.1] if conj else [5.4]
    base = {3: 0.9, 2: 1.3, 1: 1.5}.get(nH, 1.5)
    incs = sorted((_alpha(nb, a) for nb in a.GetNeighbors()), reverse=True)
    est = base + sum(v * (0.7 if k else 1.0) for k, v in enumerate(incs))
    est += sum(_beta(nb, a) for nb in a.GetNeighbors())
    return [round(est, 2)]


def _atom_estimates(a, predicted):
    """Shift estimate(s) for the protons on atom a: predicted values where there
    are some, otherwise the built-in rules. A terminal =CH2 keeps two values."""
    rules = estimate_shifts(a)
    v = sorted((predicted or {}).get(a.GetIdx(), []), reverse=True)
    if not v:
        return rules
    if len(rules) == 2:
        return [v[0], v[-1]]
    return [float(np.mean(v))]


def environments(mol, label_exchangeable, predicted=None):
    """One entry per distinct proton environment, lettered a, b, c ... by estimated shift."""
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    groups = {}
    for a in mol.GetAtoms():
        nH = a.GetTotalNumHs()
        if not nH or (a.GetSymbol() in ("O", "N", "S") and not label_exchangeable):
            continue
        ests = _atom_estimates(a, predicted)
        for k, est in enumerate(ests):
            key = (ranks[a.GetIdx()], k)
            g = groups.setdefault(key, dict(atoms=[], nH=0, vals=[], sub=k, nsub=len(ests),
                                           ch2=(a.GetSymbol() == "C" and nH == 2 and len(ests) == 1)))
            g["atoms"].append(a.GetIdx())
            g["nH"] += nH // len(ests)
            g["vals"].append(est)
    for g in groups.values():
        g["est"] = round(float(np.mean(g.pop("vals"))), 2)
    envs = sorted(groups.values(), key=lambda g: -g["est"])
    for k, e in enumerate(envs):
        e["letter"] = chr(ord("a") + k)
        at = mol.GetAtomWithIdx(e["atoms"][0])
        e["what"] = f"{at.GetSymbol()}H{at.GetTotalNumHs() if at.GetTotalNumHs() > 1 else ''}" + \
                    (" (one of =CH2)" if e["nsub"] == 2 else "") + \
                    (f" x{len(e['atoms'])}" if len(e["atoms"]) > 1 else "")
    return envs


# ----------------------------------------------------------------------------
# better shift estimates: the nmrdb.org predictor, or your own CSV
# ----------------------------------------------------------------------------
NMRDB_URL = "https://nmr-prediction.service.zakodium.com/v1/predict/proton"


def _walk(obj, depth=0, key=None):
    """Yield (depth, key, value) for every value nested in a JSON answer."""
    yield depth, key, obj
    if isinstance(obj, dict):
        for k, v in obj.items():
            yield from _walk(v, depth + 1, k)
    elif isinstance(obj, list):
        for v in obj:
            yield from _walk(v, depth + 1, key)


def _find_signals(resp):
    """The list of predicted signals: dicts that carry a numeric 'delta'.
    Prefer a list called 'signals' nearest the top, so that signals repeated
    inside 'ranges' are not counted twice."""
    found = []
    for depth, key, v in _walk(resp):
        if isinstance(v, list) and v and all(isinstance(s, dict) and
                                             isinstance(s.get("delta"), (int, float)) for s in v):
            found.append((key != "signals", depth, -len(v), v))
    return sorted(found, key=lambda t: t[:3])[0][3] if found else []


def _find_molfile(resp):
    for _, key, v in sorted(_walk(resp), key=lambda t: (t[1] != "molfile", t[0])):
        if isinstance(v, str) and ("V2000" in v or "V3000" in v):
            return v
    return None


def _signal_atoms(s):
    for k in ("atoms", "atomIDs", "atomIds", "atomsIDs", "assignment", "assignments"):
        v = s.get(k)
        if isinstance(v, list) and v and all(isinstance(i, int) for i in v):
            return v
    return []


def _map_prediction(resp, mol, molH):
    """Turn a predictor's answer into {atom index in mol: [shift of each proton]}.

    The answer numbers its atoms in its own molfile (with hydrogens). Each
    numbered hydrogen is traced to the carbon (or O, N) it sits on, and that
    atom is matched to the same atom in your structure by substructure search,
    so a different atom order in the answer does not matter."""
    signals = _find_signals(resp)
    if not signals:
        raise ValueError("the answer holds no list of signals with a 'delta' (chemical shift)")
    ref, to_mine = None, None
    text = _find_molfile(resp)
    if text:
        ref = Chem.MolFromMolBlock(text, removeHs=False)
        if ref is not None:
            match = ref.GetSubstructMatch(mol)
            to_mine = {r: i for i, r in enumerate(match)} if match else None
    if to_mine is None:          # no usable molfile: assume the numbering of the molfile we sent
        ref, to_mine = molH, {i: i for i in range(mol.GetNumAtoms())}
    n = ref.GetNumAtoms()
    ids = [i for s in signals for i in _signal_atoms(s)]
    if not ids:
        raise ValueError("the signals carry no atom numbers")

    ranks = list(Chem.CanonicalRankAtoms(ref, breakTies=False))

    def carrier(i):             # the atom a listed proton sits on (or the listed atom itself)
        at = ref.GetAtomWithIdx(i)
        if at.GetAtomicNum() == 1:
            nbs = list(at.GetNeighbors())
            return nbs[0] if nbs else None
        return at

    def score(base):            # does 0- or 1-based numbering make sense of the answer?
        fit, same = 0, 0
        for s in signals:
            cs = [carrier(i - base) for i in _signal_atoms(s) if 0 <= i - base < n]
            cs = [c for c in cs if c is not None and c.GetTotalNumHs(includeNeighbors=True) > 0]
            fit += len(cs) / max(len(_signal_atoms(s)), 1)
            same += bool(cs) and len({ranks[c.GetIdx()] for c in cs}) == 1
        return (fit + same) / len(signals)
    if min(ids) == 0:
        base = 0
    elif max(ids) >= n:
        base = 1
    else:
        base = 0 if score(0) >= score(1) else 1
    per = {}
    for s in signals:
        for i in _signal_atoms(s):
            i -= base
            if not 0 <= i < n:
                continue
            at = ref.GetAtomWithIdx(i)
            if at.GetAtomicNum() == 1:
                heavy = [nb.GetIdx() for nb in at.GetNeighbors()]
                if not heavy:
                    continue
                at = ref.GetAtomWithIdx(heavy[0])
            mine = to_mine.get(at.GetIdx())
            if mine is not None:
                per.setdefault(mine, []).append(float(s["delta"]))
    if not per:
        raise ValueError("none of the predicted signals could be traced to an atom of your structure")
    return per


def nmrdb_shifts(mol, cfg):
    """Predicted shifts from the free nmrdb.org service (cheminfo / Zakodium).
    The answer is saved next to the CSV and reused while the structure is the same."""
    cache = Path(cfg["csv"]).with_suffix(".nmrdb.json")
    key = Chem.MolToSmiles(mol)
    molH = Chem.AddHs(mol, addCoords=True)
    resp = None
    if cache.exists():
        try:
            d = json.loads(cache.read_text(encoding="utf-8"))
            if d.get("smiles") == key:
                resp = d["response"]
                print(f"Using the saved nmrdb.org prediction in {cache.name}.")
        except (ValueError, KeyError):
            pass
    if resp is None:
        import urllib.error, urllib.parse, urllib.request
        print("Asking nmrdb.org for a 1H prediction (sends only the structure, as SMILES) ...")
        hdr = {"Accept": "application/json"}
        try:      # the documented GET form: ...?smiles=<SMILES>
            req = urllib.request.Request(f"{NMRDB_URL}?{urllib.parse.urlencode({'smiles': key})}", headers=hdr)
            with urllib.request.urlopen(req, timeout=60) as r:
                resp = json.loads(r.read().decode("utf-8"))
        except urllib.error.HTTPError:      # the service refused the SMILES: send a molfile instead
            req = urllib.request.Request(NMRDB_URL, method="POST",
                                         data=json.dumps({"molfile": Chem.MolToMolBlock(molH)}).encode(),
                                         headers={**hdr, "Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=60) as r:
                resp = json.loads(r.read().decode("utf-8"))
        try:
            per = _map_prediction(resp, mol, molH)
        except Exception:        # keep the answer for troubleshooting, but don't reuse it
            cache.with_suffix(".failed.json").write_text(json.dumps(dict(smiles=key, response=resp), indent=1),
                                                          encoding="utf-8")
            raise
        cache.write_text(json.dumps(dict(smiles=key, response=resp), indent=1), encoding="utf-8")
        return per
    return _map_prediction(resp, mol, molH)


def write_shift_template(mol, path, cfg):
    """A CSV to fill with your own predicted shifts, plus a picture with the atom numbers."""
    rows = []
    for a in mol.GetAtoms():
        nH = a.GetTotalNumHs()
        if not nH:
            continue
        ests = estimate_shifts(a)
        what = "OH/NH, used only if label_exchangeable=True" if a.GetSymbol() in ("O", "N", "S") else ""
        for k, est in enumerate(ests):
            note = "one row per proton of =CH2" if len(ests) == 2 else what
            rows.append(dict(atom=a.GetIdx() + 1, element=a.GetSymbol(), H=nH // len(ests),
                             ppm=est, note=note))
    pd.DataFrame(rows).to_csv(path, index=False)
    m = Chem.Mol(mol)
    for a in m.GetAtoms():
        a.SetProp("atomNote", str(a.GetIdx() + 1))
    dr = rdMolDraw2D.MolDraw2DCairo(900, 600)
    dr.drawOptions().annotationFontScale = 0.9
    dr.DrawMolecule(m)
    dr.FinishDrawing()
    pic = Path(path).with_suffix(".png")
    pic.write_bytes(dr.GetDrawingText())
    return pic


def csv_shifts(mol, path, cfg):
    """Your own predicted shifts: a CSV with an atom number (1 = first atom of the
    SMILES or .mol file) and a ppm value per row; several rows for one atom are
    taken as its separate protons. Atoms left out, or left blank, use the rules."""
    p = Path(path)
    if not p.exists():
        pic = write_shift_template(mol, p, cfg)
        print(f"\nWrote {p.name}: one row per proton-bearing atom, with the atom numbers drawn in {pic.name}.\n"
              f"Replace the ppm values with your predicted shifts (e.g. from MestReNova) and run again.\n"
              f"Using the built-in rules for now.")
        return {}
    df = pd.read_csv(p, sep=None, engine="python")
    cols = {str(c).strip().lower(): c for c in df.columns}
    acol = next((cols[k] for k in ("atom", "atom number", "atom_number", "atom no", "no", "index") if k in cols), None)
    pcol = next((cols[k] for k in ("ppm", "shift", "delta", "shift (ppm)", "δ") if k in cols), None)
    if acol is None or pcol is None:
        if df.shape[1] < 2:
            raise ValueError(f"{p.name}: need an 'atom' column and a 'ppm' column")
        acol, pcol = df.columns[0], df.columns[1]
    per, bad = {}, []
    for a, v in zip(pd.to_numeric(df[acol], errors="coerce"), pd.to_numeric(df[pcol], errors="coerce")):
        if np.isnan(a) or np.isnan(v):
            continue
        i = int(a) - 1
        if not 0 <= i < mol.GetNumAtoms() or not mol.GetAtomWithIdx(i).GetTotalNumHs():
            bad.append(int(a))
            continue
        per.setdefault(i, []).append(float(v))
    if bad:
        print(f"  {p.name}: atom number(s) {sorted(set(bad))} have no protons in the structure and were skipped.")
    return per


def predicted_shifts(mol, cfg):
    """{atom index: [ppm, ...]} from the chosen source, and a line saying what was used."""
    src = str(cfg.get("shifts", "nmrdb") or "nmrdb")
    if src.lower() == "rules":
        return {}, "built-in rules"
    try:
        if src.lower() == "nmrdb":
            per, name = nmrdb_shifts(mol, cfg), "nmrdb.org prediction"
        else:
            per, name = csv_shifts(mol, src, cfg), Path(src).name
    except Exception as err:     # no internet, blocked by a firewall, an unexpected answer ...
        import urllib.error
        if isinstance(err, urllib.error.URLError):
            why = f"could not reach nmrdb.org ({getattr(err, 'reason', err)})"
        else:
            why = str(err)
        print(f"\n  Shift source '{src}' not used: {why}.\n  Falling back to the built-in rules.")
        if src.lower() == "nmrdb" and not isinstance(err, urllib.error.URLError):
            stem = Path(cfg["csv"]).with_suffix("")
            print(f"  (If nmrdb.org answered but the answer could not be used, it is saved as "
                  f"{stem.name}.nmrdb.failed.json; delete {stem.name}.nmrdb.json, if present, to ask again.)")
        return {}, "built-in rules"
    if not per:
        return {}, "built-in rules"
    missing = [a.GetIdx() + 1 for a in mol.GetAtoms() if a.GetTotalNumHs() and a.GetIdx() not in per
               and (a.GetSymbol() == "C" or cfg.get("label_exchangeable"))]
    note = f" (rules for atom{'s' if len(missing) > 1 else ''} {', '.join(map(str, missing))})" if missing else ""
    return per, name + note


# ----------------------------------------------------------------------------
# splitting (the n+1 rule): read each peak's pattern, predict each letter's
# ----------------------------------------------------------------------------
NAMES = {1: "s", 2: "d", 3: "t", 4: "q", 5: "quint", 6: "sext", 7: "sept"}
COUPLES = {  # in which solvents OH / NH protons still split their neighbours (elsewhere they exchange)
    "O": ("DMSO",),
    "N": ("DMSO", "CDCl3", "Acetone-d6", "CD3CN", "C6D6", "CD2Cl2", "THF-d8", "Toluene-d8"),
    "S": ("DMSO", "CDCl3", "Acetone-d6", "CD3CN", "C6D6", "CD2Cl2", "THF-d8", "Toluene-d8"),
}


def _lines(x, y, p, mhz):
    """The resolved lines of one multiplet: [(position in Hz from its centre, height / tallest)]."""
    m = (x >= p["lo"]) & (x <= p["hi"])
    xs, ys = x[m], y[m]
    if len(xs) < 5:
        return []
    order = np.argsort(xs)
    xs, ys = xs[order], ys[order]
    step_hz = abs(np.median(np.diff(xs))) * mhz
    ys = gaussian_filter1d(ys, max(0.25 / step_hz, 0.5))     # ~0.25 Hz: removes noise, keeps 1 Hz lines
    top = ys.max()
    if top <= 0:
        return []
    k, _ = signal_peaks(ys, height=0.05 * top, prominence=0.02 * top, distance=max(1, int(0.6 / step_hz)))
    if not len(k):
        return []
    hz = (xs[k] - p["centre"]) * mhz
    h = ys[k] / top
    # keep the main cluster: a line more than 20 Hz from the rest (beyond any usual J) belongs to
    # something else in the same stretch, e.g. a small impurity next to a CH3 singlet
    keep = np.ones(len(hz), bool)
    main = int(np.argmax(h))
    lo_i = hi_i = main
    while lo_i > 0 and hz[lo_i] - hz[lo_i - 1] < 20:
        lo_i -= 1
    while hi_i < len(hz) - 1 and hz[hi_i + 1] - hz[hi_i] < 20:
        hi_i += 1
    keep[:lo_i] = keep[hi_i + 1:] = False
    return [(float(a), float(b)) for a, b in zip(hz[keep], h[keep])]


def _close(a, b, tol=0.25, abs_hz=1.0):
    return abs(a - b) <= max(tol * max(a, b), abs_hz)


def classify(lines):
    """Name a multiplet from its lines: s, d, t, q, quint, sext, sept, dd, dt, td, ddd or m,
    with the coupling constants (Hz) that a first-order pattern shows."""
    n = len(lines)
    if n == 0:
        return dict(pattern="?", lines=0, J=[])
    pos = sorted(a for a, _ in lines)
    h = [b for _, b in sorted(lines)]
    gaps = list(np.diff(pos))
    if n == 1:
        return dict(pattern="s", lines=1, J=[])
    equal = all(_close(g, np.mean(gaps)) for g in gaps)
    mid = h[(n - 1) // 2] if n % 2 else max(h[n // 2 - 1], h[n // 2])
    if equal and n <= 7 and (n <= 2 or mid >= 1.15 * min(h[0], h[-1])):
        return dict(pattern=NAMES[n], lines=n, J=[round(float(np.mean(gaps)), 1)])
    if n == 4 and _close(gaps[0], gaps[2]):
        return dict(pattern="dd", lines=4, J=[round(float(gaps[0] + gaps[1]), 1), round(float(gaps[0]), 1)])
    if n == 6 and _close(gaps[0], gaps[1]) and _close(gaps[3], gaps[4]) and _close(gaps[0], gaps[3]):
        small = float(np.mean([gaps[0], gaps[1], gaps[3], gaps[4]]))
        big = round(float(gaps[2] + 2 * small), 1)
        if big > 2 * small:
            return dict(pattern="dt", lines=6, J=[big, round(small, 1)])
    if n == 6 and _close(gaps[0], gaps[2]) and _close(gaps[2], gaps[4]) and _close(gaps[1], gaps[3]):
        return dict(pattern="td", lines=6, J=[round(float(gaps[0] + gaps[1]), 1), round(float(np.mean(gaps[::2])), 1)])
    if n == 8 and all(_close(gaps[i], gaps[6 - i]) for i in range(3)):
        j3 = float(gaps[0])
        j2 = float(pos[2] - pos[0])
        j1 = float(pos[4] - pos[0])
        return dict(pattern="ddd", lines=8, J=sorted([round(j1, 1), round(j2, 1), round(j3, 1)], reverse=True))
    return dict(pattern="m", lines=n, J=[])


def peak_multiplets(x, y, peaks, mhz=500):
    """Add p['mult'] (pattern, number of lines, J in Hz) to every sample peak."""
    for p in peaks:
        if p["solvent"]:
            continue
        p["mult"] = classify(_lines(x, y, p, mhz))
    return peaks


def _stereocentres(mol):
    try:
        return {i for i, _ in Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)}
    except TypeError:
        return {i for i, _ in Chem.FindMolChiralCenters(mol, includeUnassigned=True)}


def _name(groups):
    """First-order name for coupling to these sets of neighbour protons (sizes of the sets)."""
    g = sorted(groups)
    if not g:
        return "s"
    if len(g) == 1:
        return NAMES.get(g[0] + 1, "m")
    two = {(1, 1): "dd", (1, 2): "dt", (1, 3): "dq", (2, 2): "tt", (2, 3): "tq"}
    if tuple(g) in two:
        return two[tuple(g)]
    if g == [1, 1, 1]:
        return "ddd"
    return "m"


def expected_splitting(mol, envs, solvent):
    """Add e['split'] to every letter: the neighbouring protons that split it (three bonds away,
    H-C-C-H, by the n+1 rule) and the range of lines that can show.

    lo  = lines if every coupling is the same size (the n+1 rule: n neighbours, n+1 lines)
    hi  = lines if every set of neighbours couples differently (first order, all resolved)
    Small couplings (geminal =CH2, through the double bond to a CH3, four bonds) can broaden a
    line or split it a little, so they raise hi only. Protons on O, N or S count only in solvents
    where they don't exchange (OH in DMSO; NH in DMSO or CDCl3)."""
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    stereo = _stereocentres(mol)

    def near_stereo(a, d=3):
        dm = Chem.GetDistanceMatrix(mol)
        return any(dm[a.GetIdx()][s] <= d for s in stereo if s != a.GetIdx()) or \
            (a.GetIdx() in stereo)

    def diastereotopic(at):
        return at.GetSymbol() == "C" and at.GetTotalNumHs() == 2 and not _alkene(at) and \
            not at.GetIsAromatic() and bool(stereo) and near_stereo(at)

    for e in envs:
        a = mol.GetAtomWithIdx(e["atoms"][0])
        groups, small, notes, neigh_letters = {}, 0, [], set()
        for nb in a.GetNeighbors():
            nH = nb.GetTotalNumHs()
            if not nH:
                # 4-bond couplings through a double bond (allylic, e.g. CH3-C=CH2) are small
                if _alkene(a) or _alkene(nb):
                    small += any(n2.GetTotalNumHs() for n2 in nb.GetNeighbors()
                                 if n2.GetIdx() != a.GetIdx() and n2.GetSymbol() == "C")
                continue
            if nb.GetSymbol() in COUPLES and solvent not in COUPLES[nb.GetSymbol()]:
                notes.append(f"{nb.GetSymbol()}H exchanges in {solvent}")
                continue
            if ranks[nb.GetIdx()] == ranks[a.GetIdx()]:
                continue                     # equivalent protons don't split each other
            key = ranks[nb.GetIdx()]
            if diastereotopic(nb) or (_alkene(nb) and nH == 2):   # the two H of such a CH2 differ
                groups.setdefault((key, 0), 0)
                groups[(key, 0)] += 1
                groups.setdefault((key, 1), 0)
                groups[(key, 1)] += 1
            else:
                groups[(key, 0)] = groups.get((key, 0), 0) + nH
        # a terminal =CH2: its two protons couple with each other only a little (geminal, ~0-2 Hz)
        if e.get("nsub") == 2:
            small += 1
        n_total = sum(groups.values())
        # for the n+1 count, a diastereotopic CH2 neighbour counts as its two protons
        by_atom = {}
        for (key, _), v in groups.items():
            by_atom[key] = by_atom.get(key, 0) + v
        lo = n_total + 1
        hi = int(np.prod([v + 1 for v in groups.values()])) * 2 ** small
        self_dia = diastereotopic(a) and e.get("ch2")
        e["split"] = dict(n=n_total, lo=lo, hi=hi, groups=sorted(by_atom.values(), reverse=True),
                          small=small, diastereotopic=bool(self_dia), notes=sorted(set(notes)),
                          ideal=NAMES.get(n_total + 1, "m"), first_order=_name(list(by_atom.values())))
    return envs


def splitting_fit(e, p, half=False):
    """How well peak p's lines fit letter e's expected splitting: 1 = fits, 0 = clearly not.
    None when it can't be judged (no pattern read, or not a first-order case)."""
    s, m = e.get("split"), p.get("mult")
    if not s or not m or not m["lines"]:
        return None
    lo, hi = s["lo"], s["hi"]
    if s["diastereotopic"]:
        if half:            # one proton of the CH2 on its own peak: it also couples to its partner
            lo, hi = lo + 1, hi * 2
        else:               # both protons in one peak: two overlapping multiplets
            hi = hi * 4
    n = m["lines"]
    if lo <= n <= hi:
        return 1.0
    if n < lo:              # fewer lines than expected: may be unresolved (broad lines, small J)
        return max(0.0, 1 - 0.3 * (lo - n))
    return max(0.0, 1 - 0.5 * (n - hi))     # more lines than possible: a strong sign of a mismatch


def describe_expected(e):
    """e.g. 't (2 neighbour H)', or 'quint (4 neighbour H), or tt if the sets differ'."""
    s = e.get("split")
    if not s:
        return ""
    n = s["n"]
    if not n:
        txt = "s (no neighbour H)"
    else:
        txt = f"{s['ideal']} ({n} neighbour H)"
        if len(s["groups"]) > 1 and s["first_order"] != s["ideal"]:
            txt += f", or {s['first_order']} if the sets differ"
    if s["diastereotopic"]:
        txt += "; its two H may differ"
    return txt


def describe_observed(p):
    m = p.get("mult")
    if not m:
        return ""
    if m["pattern"] == "?":
        return "not read"
    j = f", J {' and '.join(f'{v:g}' for v in m['J'])} Hz" if m["J"] else ""
    if m["pattern"] == "m":
        return f"m ({m['lines']} lines)"
    return f"{m['pattern']}{j}"


# ----------------------------------------------------------------------------
# proposal: match letters to peaks
# ----------------------------------------------------------------------------
SHARE_COST = 1.0       # cost of putting one more letter on a peak that already carries one (see propose)
SHARE_REACH = 0.5      # ppm: letters can share a peak only if each one's estimate is this close to it


def propose(envs, peaks, split_weight=1.0, share_cost=None):
    """Choose a peak (or two neighbouring peaks, for a CH2) for each letter.

    Scores each pairing by how far the peak is from the estimated shift and how
    far its integral is from the letter's proton count, rewards accounting for
    the large peaks, and solves for the best overall set. Where the peaks' splitting
    patterns have been read (peak_multiplets) and the letters' expected splitting
    worked out (expected_splitting), a pattern that doesn't fit adds up to split_weight
    to the cost, enough to settle a close call but not to overrule a clear shift and
    integral match. split_weight=0 turns it off.

    Two or three letters may share one peak when their signals overlap: the peak's
    integral is then compared with their protons added together, and each letter
    beyond the first adds share_cost (default SHARE_COST), so a peak is shared only
    when its integral and both estimates say so. share_cost=None uses the default;
    a very large value turns sharing off (one letter per peak, as before Dec 2026).
    """
    share_cost = SHARE_COST if share_cost is None else share_cost
    cand = [p for p in peaks if not p["solvent"]]
    if not cand or not envs:
        return {}, 1.0
    est = np.array([e["est"] for e in envs])
    nH = np.array([e["nH"] for e in envs], float)
    # first guess of the integral per proton, from a simple shift-only pairing
    obs = np.array([p["centre"] for p in cand])
    area = np.array([p["area"] for p in cand])
    r, c = linear_sum_assignment(np.abs(est[:, None] - obs[None, :]))
    scale = float(np.median(area[c] / nH[r]))

    # options: single peaks, and two neighbouring peaks together (for a CH2 whose protons differ)
    opts = [[k] for k in range(len(cand))]
    for k in range(len(cand) - 1):
        if abs(cand[k]["centre"] - cand[k + 1]["centre"]) < 0.25:
            opts.append([k, k + 1])
    # groups of two or three letters that could share one peak (overlapping signals)
    groups = []
    if share_cost < 1e6:
        from itertools import combinations
        for k, p in enumerate(cand):
            near = [i for i, e in enumerate(envs) if abs(e["est"] - p["centre"]) < SHARE_REACH]
            groups += [(I, k) for size in (2, 3) for I in combinations(near, size)]

    def solve(scale):
        rows, costs = [], []
        for i, e in enumerate(envs):
            for o in opts:
                if len(o) == 2 and not e.get("ch2"):   # only a CH2 can show as two multiplets
                    continue
                a = sum(cand[k]["area"] for k in o)
                ctr = sum(cand[k]["centre"] * cand[k]["area"] for k in o) / a
                H = a / scale
                cost = abs(e["est"] - ctr) / 0.4 + abs(np.log(H / e["nH"])) / np.log(2) \
                    + (0.65 if len(o) == 2 else 0.0) - 4.0 - 1.0 * min(H, 2 * e["nH"])
                if split_weight:     # the splitting pattern, as a tie-breaker
                    fits = [splitting_fit(e, cand[k], half=len(o) == 2) for k in o]
                    fits = [f for f in fits if f is not None]
                    if fits:
                        cost += split_weight * (1 - float(np.mean(fits)))
                rows.append(((i,), o))
                costs.append(cost)
        for I, k in groups:          # letters sharing a peak: no splitting check (the patterns overlap)
            p = cand[k]
            H = p["area"] / scale
            want = sum(envs[i]["nH"] for i in I)
            cost = sum(abs(envs[i]["est"] - p["centre"]) / 0.4 for i in I) \
                + abs(np.log(H / want)) / np.log(2) - 4.0 * len(I) - 1.0 * min(H, 2 * want) \
                + share_cost * (len(I) - 1)
            rows.append((I, [k]))
            costs.append(cost)
        try:
            from scipy.optimize import milp, LinearConstraint, Bounds
            n = len(rows)
            A_env = np.zeros((len(envs), n))
            A_peak = np.zeros((len(cand), n))
            for j, (I, o) in enumerate(rows):
                for i in I:
                    A_env[i, j] = 1
                for k in o:
                    A_peak[k, j] = 1
            res = milp(np.array(costs), integrality=np.ones(n), bounds=Bounds(0, 1),
                       constraints=[LinearConstraint(A_env, 0, 1), LinearConstraint(A_peak, 0, 1)])
            chosen = [rows[j] for j in np.flatnonzero(res.x > 0.5)] if res.success else []
        except ImportError:   # older SciPy: single peaks only, one letter each
            M = np.full((len(envs), len(cand)), 1e6)
            for (I, o), cst in zip(rows, costs):
                if len(I) == 1 and len(o) == 1:
                    M[I[0], o[0]] = cst
            rr, cc = linear_sum_assignment(M)
            chosen = [((i,), [k]) for i, k in zip(rr, cc) if M[i, k] < 0]
        return chosen

    for _ in range(3):
        chosen = solve(scale)
        if not chosen:
            break
        ratios = [sum(cand[k]["area"] for k in o) / sum(envs[i]["nH"] for i in I) for I, o in chosen]
        scale = float(np.median(ratios))
    assign = {envs[i]["letter"]: [cand[k]["n"] for k in o] for I, o in chosen for i in I}
    return assign, scale


# ----------------------------------------------------------------------------
# scores: the number of signals for the spectrum as a whole, and how well each letter fits
# its peak by the other three textbook clues
# ----------------------------------------------------------------------------
RULES = ("Shift", "Integral", "Splitting")
SHIFT_SD = 0.25        # ppm: a shift this far from the estimate scores 61, twice as far 14
INTEGRAL_SD = 0.35     # in log2 units: 1.3 H for a 1 H letter scores 72, 1.5 H scores 25
CLOSE = 10             # points: a swap that changes the average score by less than this is a close call

# What a score means. The bands were set by scoring every correct letter-peak pair and every wrong
# one (each letter on another letter's peak) in five test spectra (GmMA and four synthetic ones,
# shifts from the built-in rules): 18 of 19 correct pairs scored 75 or more overall (the other was
# a peak the program had cut in two), and 50 of 62 wrong pairs scored under 50.
GOOD, CHECK = 75, 50
BANDS = (("Good fit", GOOD, 100, BLUE,
          "within about 0.2 ppm of the estimate, integral within about 20%, splitting as expected"),
         ("Check", CHECK, GOOD - 1, "#D9A300",
          "0.2 to 0.3 ppm off, integral 20 to 33% off, or one line short or one too many"),
         ("Mismatch", 0, CHECK - 1, "#DC3C3D",
          "more than 0.3 ppm off, integral off by more than a third, or a clearly different pattern"))


def band(v):
    """The band a score falls in: 'Good fit', 'Check' or 'Mismatch' (None for no score)."""
    if v is None:
        return None
    return next(b[0] for b in BANDS if v >= b[1])


def band_colour(v):
    return next(b[3] for b in BANDS if b[0] == band(v)) if v is not None else "0.92"


# A letter's band. The score bands above say how well each clue fits; a letter's own band also asks
# whether another letter could just as well sit on its peak. Benchmarked in Dec 2026 on 66 BMRB
# spectra (nmrdb.org shifts), letters scoring 75 or more were right only about 74% of the time,
# because two letters with similar shifts both score well wherever they go. What separated right
# from wrong was the lead over the closest rival: letters leading it by 20 points or more were right
# 92% of the time, whatever their score. So a letter is a Good fit (blue) only when it scores 50 or
# more, has its peak to itself and leads its closest rival by at least SURE points. Under 50 it is a
# Mismatch (red); anything else is Check (yellow).
SURE = 20
LETTER_BANDS = (("Good fit", BLUE, f"scores {CHECK} or more, has its peak to itself, and leads its "
                 f"closest rival by {SURE} points or more: right about 9 times in 10 in tests"),
                ("Check", "#D9A300", f"scores {CHECK} or more, but shares its peak or another letter "
                 "fits nearly as well: right about 2 times in 3"),
                ("Mismatch", "#DC3C3D", f"scores under {CHECK}: the shift, integral or splitting is "
                 "clearly off (a poor fit, not always a wrong letter)"))


def band_named(name):
    """The colour of a band, by its name."""
    return next((b[1] for b in LETTER_BANDS if b[0] == name), "0.92")


def letter_band(row):
    """A letter's band from its score row (see LETTER_BANDS)."""
    if row["overall"] is None or row["overall"] < CHECK:
        return "Mismatch"
    if row.get("lead") is not None and row["lead"] >= SURE:
        return "Good fit"
    return "Check"


def assignment_band(rows, sig_score):
    """The whole assignment's band: Mismatch if any letter or the signal check is a Mismatch, Good fit
    only if every letter is a Good fit, otherwise Check. In the Dec 2026 tests, 14 of 15 spectra with
    every letter blue had every letter right (on the held-out half), against 6 of 20 marked red."""
    names = [r.get("band") or letter_band(r) for r in rows]
    if "Mismatch" in names or (sig_score is not None and sig_score < CHECK):
        return "Mismatch"
    return "Good fit" if names and all(n == "Good fit" for n in names) else "Check"


def _group(ps):
    a = sum(p["area"] for p in ps)
    return a, sum(p["centre"] * p["area"] for p in ps) / a


def letter_scores(e, ps, scale, nH_on_peak=None, shared=False):
    """Scores (0-100) for letter e on peaks ps, one per clue, with the numbers behind them.
    (The number of signals is a check on the whole spectrum: see signal_count.)

    Shift:     closeness of the peak to the estimated shift.
    Integral:  closeness of the integral to the protons on the peak.
    Splitting: whether the number of lines fits the n+1 pattern (see splitting_fit);
               not scored for a shared peak, where two patterns overlap."""
    if not ps:
        return dict(scores=dict(Shift=None, Integral=None, Splitting=None), overall=0,
                    detail=dict(Shift="no peak", Integral="no peak", Splitting=describe_expected(e)))
    a, ctr = _group(ps)
    H = a / scale
    want = nH_on_peak or e["nH"]
    d = ctr - e["est"]
    sc = dict(Shift=float(np.exp(-0.5 * (d / SHIFT_SD) ** 2)),
              Integral=float(np.exp(-0.5 * (np.log2(max(H, 1e-6) / want) / INTEGRAL_SD) ** 2)),
              Splitting=None)
    if not shared:
        fits = [splitting_fit(e, p, half=len(ps) == 2) for p in ps]
        fits = [f for f in fits if f is not None]
        sc["Splitting"] = float(np.mean(fits)) if fits else None
    obs = "; ".join(describe_observed(p) for p in ps)
    det = dict(Shift=f"{ctr:.2f} vs est. {e['est']:.2f} ppm ({d:+.2f})",
               Integral=f"{H:.2f} H vs {want:g} H" + (" on the peak" if shared else ""),
               Splitting=("not checked: two letters share the peak" if shared else
                          f"{obs} vs expected {describe_expected(e)}"))
    have = [v for v in sc.values() if v is not None]
    return dict(scores={k: None if v is None else round(100 * v) for k, v in sc.items()},
                overall=round(100 * float(np.mean(have))), detail=det)


def score_rows(envs, peaks, assign, scale):
    """One row per letter for the current assignment."""
    by_n = {p["n"]: p for p in peaks}
    on_peak = {}
    for L, ns in assign.items():
        for n in ns:
            on_peak.setdefault(n, []).append(L)
    nH = {e["letter"]: e["nH"] for e in envs}
    rows = []
    for e in envs:
        ns = [n for n in assign.get(e["letter"], []) if n in by_n]
        ps = [by_n[n] for n in ns]
        shared = any(len(on_peak[n]) > 1 for n in ns)
        tot = sum(nH[L] for L in on_peak[ns[0]]) if shared and len(ns) == 1 else None
        r = letter_scores(e, ps, scale, nH_on_peak=tot, shared=shared)
        rows.append(dict(letter=e["letter"], what=e["what"], peaks=ns, rival=None, lead=None, **r))
    for L, c in rivals(envs, peaks, assign, scale).items():
        row = next(r for r in rows if r["letter"] == L)
        row.update(rival=c["rival"], lead=c["lead"])
    for r in rows:
        r["band"] = letter_band(r)
    return rows


def signal_count(envs, peaks, assign):
    """The first clue, for the spectrum as a whole: the number of signals.

    expected:   proton environments in the structure (one letter each)
    found:      sample peaks in the spectrum (solvent left out)
    own_peak:   letters with a peak to themselves (a CH2 whose two H differ may use two)
    missing:    letters with no peak
    unlettered: sample peaks without a letter (an impurity, or a letter spread over two peaks?)
    shared:     {peak: letters} for peaks that carry two or more letters (overlap, or a mistake?)
    split:      {letter: peaks} for letters spread over two peaks"""
    sample = [p for p in peaks if not p["solvent"]]
    ns = {p["n"] for p in sample}
    on_peak = {}
    for L, nn in assign.items():
        for n in nn:
            if n in ns:
                on_peak.setdefault(n, []).append(L)
    shared = {n: Ls for n, Ls in sorted(on_peak.items()) if len(Ls) > 1}
    letters = [e["letter"] for e in envs]
    have = {L: [n for n in assign.get(L, []) if n in ns] for L in letters}
    return dict(expected=len(envs), found=len(sample),
                own_peak=sum(1 for L in letters if have[L] and not any(n in shared for n in have[L])),
                missing=[L for L in letters if not have[L]],
                unlettered=[p["n"] for p in sample if p["n"] not in on_peak],
                shared=shared,
                split={L: nn for L, nn in have.items() if len(nn) > 1})


def signal_score(sig, peaks):
    """One 0-100 score for the signal check, read on the same good / check / mismatch scale as the letters.

    Each proton environment earns 1 if it has a peak to itself, 1/2 if it shares its peak with another
    letter (fine for a true overlap, but worth a look), and 0 if it has no peak. The average is then
    scaled by the share of the sample's integral that carries a letter, so peaks no letter explains
    (impurities, or a missing environment) pull the score down by how big they are.
    100 = every environment has its own peak and every sample peak carries a letter."""
    if not sig["expected"]:
        return 0
    on_shared = {L for Ls in sig["shared"].values() for L in Ls}
    own = sig["own_peak"]
    env = (own + 0.5 * len(on_shared - set(sig["missing"]))) / sig["expected"]
    sample = [p for p in peaks if not p["solvent"]]
    total = sum(p["area"] for p in sample) or 1.0
    unexplained = sum(p["area"] for p in sample if p["n"] in sig["unlettered"]) / total
    return int(round(100 * env * (1 - unexplained)))


def assignment_score(rows, sig_score):
    """The whole assignment in one score: the weakest part, so one red letter or a red signal check is
    never averaged away. Returns (score, what sets it), e.g. (90, 'letter d') or (63, 'signals')."""
    parts = [(sig_score, "signals")] + [(r["overall"], r["letter"]) for r in rows]
    low = min(v for v, _ in parts)
    names = [n for v, n in parts if v == low]
    lets = [n for n in names if n != "signals"]
    words = (["signals"] if "signals" in names else []) + \
        ([("letter " if len(lets) == 1 else "letters ") + " and ".join(lets)] if lets else [])
    return low, " and ".join(words)


def signal_notes(sig, envs=None):
    """Plain sentences for the signal check: a summary first, then anything to look at."""
    what = {e["letter"]: e["what"] for e in envs or []}
    nm = lambda L: f"{L} ({what[L]})" if L in what else L
    plural = lambda k, w: f"{k} {w}{'' if k == 1 else 's'}"
    out = [f"{plural(sig['expected'], 'proton environment')} expected from the structure, "
           f"{plural(sig['found'], 'sample peak')} found; "
           f"{sig['own_peak']} of {sig['expected']} environments have a peak to themselves."]
    for L in sig["missing"]:
        out.append(f"Letter {nm(L)} has no peak: missing from the spectrum, hidden under the solvent, "
                   "or overlapping another letter?")
    for n, Ls in sig["shared"].items():
        out.append(f"Peak #{n} carries {' and '.join(nm(L) for L in Ls)}: fine if their signals "
                   "overlap, otherwise one environment is missing its own peak.")
    for L, nn in sig["split"].items():
        out.append(f"Letter {nm(L)} spans peaks {' and '.join(f'#{n}' for n in nn)}: expected if its "
                   "protons differ (a CH2 next to a stereocentre), otherwise check.")
    if sig["unlettered"]:
        k = len(sig["unlettered"])
        out.append(f"Peak{'s' if k > 1 else ''} {', '.join(f'#{n}' for n in sig['unlettered'])} "
                   f"{'carry' if k > 1 else 'carries'} no letter: an impurity, a second solvent "
                   "or water, or an environment the structure doesn't show?")
    return out


def rivals(envs, peaks, assign, scale):
    """For each letter that has a peak to itself: the letter that competes most closely for that
    peak, and by how many points the current choice leads. The lead is the change in the two
    letters' average score if they swapped peaks (or, for a rival with no peak, if the rival
    took this one); a negative lead means the swap scores higher."""
    by_n = {p["n"]: p for p in peaks}
    counts = {}
    for ns in assign.values():
        for n in ns:
            counts[n] = counts.get(n, 0) + 1
    one = {L: ns[0] for L, ns in assign.items() if len(ns) == 1 and ns[0] in by_n and counts[ns[0]] == 1}
    E = {e["letter"]: e for e in envs}
    best = {}
    for L, n in one.items():
        now_L = letter_scores(E[L], [by_n[n]], scale)
        for M, e in E.items():
            if M == L:
                continue
            m = one.get(M)
            if M in assign and m is None:
                continue                         # M sits on a shared or split peak; not a simple swap
            alt_M = letter_scores(e, [by_n[n]], scale)
            now_M = letter_scores(e, [by_n[m]], scale)["overall"] if m else 0
            alt_L = letter_scores(E[L], [by_n[m]], scale)["overall"] if m else 0
            lead = ((now_L["overall"] + now_M) - (alt_M["overall"] + alt_L)) / 2
            if L not in best or lead < best[L]["lead"]:
                best[L] = dict(peak=n, letter=L, rival=M, rival_peak=m, lead=round(lead, 1),
                               mine=now_L, theirs=alt_M)
    return best


def close_calls(envs, peaks, assign, scale, margin=CLOSE):
    """Pairs of letters that compete closely: swapping them changes the average score by less
    than `margin` points. Each entry has both letters' scores on the peak in question."""
    out, seen = [], set()
    for c in sorted(rivals(envs, peaks, assign, scale).values(), key=lambda c: c["lead"]):
        pair = frozenset((c["letter"], c["rival"]))
        if c["lead"] < margin and pair not in seen:
            seen.add(pair)
            out.append(c)
    return out


def lead_text(c):
    """'c leads e by 6 points', or 'swapping a and b would score 20 points higher'."""
    if c["lead"] >= 0:
        return f"{c['letter']} leads {c['rival']} by {c['lead']:g} points"
    return f"swapping {c['letter']} and {c['rival']} would score {-c['lead']:g} points higher"


def compare(envs, peaks, scale, letters, n):
    """Side by side scores of two (or more) letters on peak n, for any pair the user picks."""
    by_n = {p["n"]: p for p in peaks}
    E = {e["letter"]: e for e in envs}
    return {L: letter_scores(E[L], [by_n[n]], scale) for L in letters}


def splitting_flags(rows):
    """Plain sentences for letters whose peak doesn't show the expected splitting."""
    out = []
    for r in rows:
        s = r["scores"]["Splitting"]
        if s is not None and s <= 50:
            peaks = ", ".join(f"#{n}" for n in r["peaks"])
            out.append(f"Letter {r['letter']} ({r['what']}) on peak {peaks}: expected "
                       f"{r['detail']['Splitting'].split(' vs expected ')[-1]}, but the peak shows "
                       f"{r['detail']['Splitting'].split(' vs expected ')[0]}.")
    return out


def _fig_bar(fig, H, x, y, v, w=0.9, name=None):
    """A score bar in figure inches (left edge x, centre y), coloured by band (the score's own band,
    or the band called name), with the score and band."""
    name = name or band(v)
    for frac, alpha in ((1, 0.18), (max(v, 3) / 100, 1)):
        fig.patches.append(plt.Rectangle((x / 7.2, (y - 0.08) / H), w * frac / 7.2, 0.16 / H,
                                         color=band_named(name), alpha=alpha, lw=0,
                                         transform=fig.transFigure, figure=fig))
    fig.text((x + w + 0.06) / 7.2, y / H, f"{v}  {name}", ha="left", va="center", fontsize=8,
             fontweight="bold")


def draw_score_chart(rows, calls, out, info=None, signals=None, signal_score=None, overall=None):
    """The score chart: the overall score (overall = (score, what sets it), from assignment_score),
    the signal check for the whole spectrum (sentences from signal_notes, and its score), then a bar
    per clue for each letter, and the close calls side by side."""
    cols = list(RULES) + ["Overall"]
    nrow, ncall = len(rows), len(calls)
    sig_lines = list(signals or [])
    H = (0.55 + 0.32 * nrow + (0.6 + 1.0 * ncall if ncall else 0) + (0.25 if info else 0) +
         (0.3 + 0.2 * len(sig_lines) if sig_lines else 0) + 0.95 + 0.8 + (0.45 if overall else 0))
    plt.rcParams.update({"font.size": 8})
    fig = plt.figure(figsize=(7.2, H))
    top = H - 0.15
    if info:
        fig.text(0.02, (top - 0.05) / H, info, ha="left", va="top", fontsize=8, color="0.25")
        top -= 0.25
    if overall:
        fig.text(0.02, (top - 0.15) / H, "Overall assignment score", ha="left", va="center", fontsize=9,
                 fontweight="bold")
        _fig_bar(fig, H, 1.75, top - 0.15, overall[0], w=1.2, name=assignment_band(rows, signal_score))
        fig.text(4.0 / 7.2, (top - 0.15) / H, f"set by the weakest part: {overall[1]}", ha="left",
                 va="center", fontsize=7, color="0.3")
        top -= 0.45
    if sig_lines:
        fig.text(0.02, (top - 0.05) / H, "Signals (whole spectrum)", ha="left", va="top", fontsize=8,
                 fontweight="bold")
        if signal_score is not None:
            _fig_bar(fig, H, 1.75, top - 0.11, signal_score)
        for i, line in enumerate(sig_lines):
            fig.text(0.02, (top - 0.27 - 0.2 * i) / H, ("" if i == 0 else "\u2022 ") + line, ha="left",
                     va="top", fontsize=7, color="0.15" if i == 0 else "0.3")
        top -= 0.3 + 0.2 * len(sig_lines) + 0.05
    # the scale: what each band of scores means
    fig.text(0.02, (top - 0.05) / H, "Score scale (100 = peak exactly at the estimated shift, integral exactly "
             "the letter's protons, splitting exactly as the n+1 rule predicts)", ha="left", va="top",
             fontsize=8, fontweight="bold")
    for i, (name, lo, hi, col, what) in enumerate(BANDS):
        yy = top - 0.38 - 0.19 * i
        fig.patches.append(plt.Rectangle((0.02, (yy - 0.06) / H), 0.25 / 7.2, 0.12 / H, color=col,
                                         transform=fig.transFigure, figure=fig, lw=0))
        fig.text(0.02 + 0.32 / 7.2, yy / H, f"{lo}-{hi}  {name}:", ha="left", va="center", fontsize=7,
                 fontweight="bold")
        fig.text(0.02 + 1.45 / 7.2, yy / H, what, ha="left", va="center", fontsize=7, color="0.25")
    top -= 0.95
    fig.text(0.02, (top - 0.05) / H, "Letter bands (the Overall column; the whole assignment is blue only if "
             "every letter is, and red if any part is)", ha="left", va="top", fontsize=8, fontweight="bold")
    for i, (name, col, what) in enumerate(LETTER_BANDS):
        yy = top - 0.33 - 0.17 * i
        fig.patches.append(plt.Rectangle((0.02, (yy - 0.06) / H), 0.25 / 7.2, 0.12 / H, color=col,
                                         transform=fig.transFigure, figure=fig, lw=0))
        fig.text(0.02 + 0.32 / 7.2, yy / H, f"{name}:", ha="left", va="center", fontsize=7, fontweight="bold")
        fig.text(0.02 + 1.0 / 7.2, yy / H, what, ha="left", va="center", fontsize=7, color="0.25")
    top -= 0.8
    x0, cw, bw = 1.2, 0.98, 0.72           # inches: first bar column, column width, bar width
    fig.text(0.02, (top - 0.15) / H, "Letter", fontsize=8, fontweight="bold", va="center")
    for j, c in enumerate(cols + ["Closest rival (points)"]):
        fig.text((x0 + j * cw) / 7.2, (top - 0.15) / H, c, fontsize=8, fontweight="bold", va="center")
    y = top - 0.47
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 7.2)
    ax.set_ylim(0, H)
    ax.axis("off")
    for r in rows:
        ax.text(0.02 * 7.2, y, f"{r['letter']}", color="0.1", fontweight="bold", fontsize=10, va="center")
        ax.text(0.3, y, r["what"].replace("CH2 (one of =CH2)", "=CH2, 1 of 2 H")[:16], fontsize=7,
                color="0.35", va="center")
        if r.get("rival"):
            gap = f"{r['lead']:g} behind" if r["lead"] >= 0 else f"{-r['lead']:g} ahead"
            ax.text(x0 + len(cols) * cw + 0.05, y, f"{r['rival']}, {gap}", fontsize=7,
                    color="0.25", va="center")
        vals = [r["scores"][k] for k in RULES] + [r["overall"]]
        for j, v in enumerate(vals):
            bx = x0 + j * cw
            col = band_named(r.get("band") or letter_band(r)) if j == len(RULES) else band_colour(v)
            ax.add_patch(plt.Rectangle((bx, y - 0.09), bw, 0.18, color="0.92" if v is None else col,
                                       alpha=1 if v is None else 0.18, lw=0))
            if v is None:
                ax.text(bx + 0.04, y, "n/a", fontsize=7, color="0.45", va="center")
                continue
            ax.add_patch(plt.Rectangle((bx, y - 0.09), bw * max(v, 3) / 100, 0.18,
                                       color=col, lw=0))
            ax.text(bx + bw + 0.03, y, f"{v}", fontsize=7, color="0.1", va="center")
        y -= 0.32
    if calls:
        y -= 0.15
        ax.text(0.02 * 7.2, y, "Close calls: the letter on the peak (top row) against its rival (bottom row); "
                f"shown when the lead is under {CLOSE} points or the rival fits better",
                fontsize=8, fontweight="bold", va="center")
        y -= 0.3
        for c in calls:
            head = (f"{c['letter']} leads {c['rival']}\nby {c['lead']:g}" if c["lead"] >= 0 else
                    f"{c['rival']} beats {c['letter']}\nby {-c['lead']:g}")
            ax.text(0.02 * 7.2, y - 0.2, f"Peak #{c['peak']}:\n{head}", fontsize=7, va="center")
            for j, k in enumerate(list(RULES) + ["Overall"]):
                bx = x0 + j * cw
                for i, who in enumerate((c["mine"], c["theirs"])):
                    v = who["overall"] if k == "Overall" else who["scores"][k]
                    yy = y - 0.08 - 0.24 * i
                    ax.add_patch(plt.Rectangle((bx, yy - 0.08), bw, 0.16, lw=0,
                                               color="0.92" if v is None else band_colour(v),
                                               alpha=1 if v is None else 0.18))
                    lab = c["letter"] if i == 0 else c["rival"]
                    if j == 0:
                        ax.text(bx - 0.06, yy, lab, fontsize=7, color="0.1", fontweight="bold",
                                va="center", ha="right")
                    if v is None:
                        ax.text(bx + 0.04, yy, "n/a", fontsize=6.5, color="0.45", va="center")
                    else:
                        ax.add_patch(plt.Rectangle((bx, yy - 0.08), bw * max(v, 3) / 100, 0.16, color=band_colour(v), lw=0))
                        ax.text(bx + bw + 0.03, yy, f"{v}", fontsize=6.5, color="0.1", va="center")
            y -= 0.9
    fig.savefig(out, dpi=200, bbox_inches="tight")
    plt.close(fig)
    return out


def show_table(envs, peaks, assign, labels, scale):
    by_peak = {}
    for L, ns in assign.items():
        for n in ns:
            by_peak.setdefault(n, []).append(L)
    split = any(e.get("split") for e in envs)
    print("\nProton environments")
    print("  letter  protons                 nH   est. ppm  ->  peak" + ("     expected splitting" if split else ""))
    for e in envs:
        ns = assign.get(e["letter"], [])
        where = ', '.join(f'#{n}' for n in ns) if ns else '(none)'
        print(f"  {e['letter']:<6}  {e['what']:<22} {e['nH']:>3}   {e['est']:>6.2f}   ->  "
              f"{where:<8}" + (f" {describe_expected(e)}" if split else "").rstrip())
    print("\nPeaks")
    print("  peak   ppm    range          H (from integral)   label" + ("     splitting" if split else ""))
    for p in peaks:
        lab = ", ".join(by_peak.get(p["n"], [])) or labels.get(p["n"], "")
        if p["solvent"]:
            lab = f"{p['solvent']} (solvent)".replace("$", "").replace("_", "")
        H = "" if p["solvent"] else f"{p['area'] / scale:6.2f}"
        line = f"  #{p['n']:<4} {p['centre']:5.2f}   {p['hi']:5.2f}-{p['lo']:<5.2f}   {H:>10}          {lab}"
        if split and p.get("mult"):
            line = f"{line:<66} {describe_observed(p)}"
        print(line.rstrip())


def show_scores(envs, peaks, assign, scale):
    """Print the score for each clue, the close calls and any splitting that doesn't fit."""
    rows = score_rows(envs, peaks, assign, scale)
    sig = signal_count(envs, peaks, assign)
    notes = signal_notes(sig, envs)
    ss = signal_score(sig, peaks)
    total, setby = assignment_score(rows, ss)
    print(f"\nOverall assignment score: {total} ({assignment_band(rows, ss)}), set by the weakest part: {setby}")
    print(f"\nSignals (whole spectrum): score {ss} ({band(ss)}). {notes[0]}")
    for n in notes[1:]:
        print(f"  - {n}")
    print("\nScores (0-100; 100 = exactly at the estimated shift, integral and splitting)")
    for name, lo, hi, _, what in BANDS:
        print(f"  {lo:>2}-{hi:<3} {name}: {what}")
    print("Letter bands (in brackets after the overall score):")
    for name, _, what in LETTER_BANDS:
        print(f"  {name}: {what}")
    print("  letter  shift  integral  splitting  overall             closest rival")
    fmt = lambda v: "  n/a" if v is None else f"{v:5d}"
    for r in rows:
        sc = r["scores"]
        print(f"  {r['letter']:<6}  {fmt(sc['Shift']):>5}  {fmt(sc['Integral']):>8}  "
              f"{fmt(sc['Splitting']):>9}  {r['overall']:>7} {('(' + r['band'] + ')'):<11}  " +
              (f"{r['rival']}, " + (f"{r['lead']:g} points behind" if r["lead"] >= 0 else
               f"{-r['lead']:g} points ahead") if r["rival"] else "").rstrip())
    calls = close_calls(envs, peaks, assign, scale)
    for c in calls:
        a, b = c["mine"], c["theirs"]
        print(f"\n  Close call on peak #{c['peak']}: {lead_text(c)}")
        for k in RULES:
            va, vb = a["scores"][k], b["scores"][k]
            print(f"    {k:<9}  {c['letter']}: {fmt(va)}   {c['rival']}: {fmt(vb)}   "
                  f"({a['detail'][k]}  |  {b['detail'][k]})")
    for f in splitting_flags(rows):
        print(f"\n  Check: {f}")
    return rows, calls


# ----------------------------------------------------------------------------
# drawing
# ----------------------------------------------------------------------------
def draw_structure(mol, envs):
    P = mol.GetConformer().GetPositions()[:, :2]
    bl = np.mean([np.linalg.norm(P[b.GetBeginAtomIdx()] - P[b.GetEndAtomIdx()]) for b in mol.GetBonds()])
    w, h = ((P.max(0) - P.min(0)) / bl + 2.6) * BOND_PX
    dr = rdMolDraw2D.MolDraw2DCairo(int(w), int(h))
    o = dr.drawOptions()
    o.fixedBondLength, o.fixedFontSize, o.bondLineWidth, o.padding = BOND_PX, FONT_PX, 3, 0.02
    dr.DrawMolecule(mol)
    dr.FinishDrawing()
    img = np.asarray(Image.open(io.BytesIO(dr.GetDrawingText())).convert("RGB"))
    xy = lambda i: np.array([dr.GetDrawCoords(i).x, dr.GetDrawCoords(i).y])
    atoms = np.array([xy(i) for i in range(mol.GetNumAtoms())])
    mids = np.array([(xy(b.GetBeginAtomIdx()) + xy(b.GetEndAtomIdx())) / 2 for b in mol.GetBonds()])
    per_atom = {}
    for e in envs:
        per_atom.setdefault(e["atoms"][0], []).append(e["letter"])
    spots = []
    for idx, letters in per_atom.items():
        c = xy(idx)
        cands = [c + 48 * np.array([np.cos(t), np.sin(t)]) for t in np.linspace(0, 2 * np.pi, 24, endpoint=False)]
        best = max(cands, key=lambda p: min(np.linalg.norm(atoms - p, axis=1).min(),
                                            np.linalg.norm(mids - p, axis=1).min()))
        spots.append((best, ",".join(letters)))
    return img, spots


def draw_figure(cfg, x, y, mol, envs, peaks, assign, labels, legend, out, show_numbers=False):
    img, spots = draw_structure(mol, envs)
    by_n = {p["n"]: p for p in peaks}
    peak_text = {}
    for L, ns in assign.items():
        for n in ns:
            peak_text.setdefault(n, []).append(L)
    used = peaks if show_numbers else \
        [p for p in peaks if p["n"] in peak_text or p["n"] in labels or p["solvent"]]
    if cfg.get("xlim"):
        xlim = cfg["xlim"]
    else:
        lo = min(p["lo"] for p in used) if used else x.min()
        hi = max(p["hi"] for p in used) if used else x.max()
        xlim = (np.ceil((hi + 0.25) * 2) / 2, np.floor((lo - 0.25) * 2) / 2)
    lettered = sorted((by_n[n]["height"] for n in peak_text if n in by_n), reverse=True)
    if not lettered:
        yt = max(p["height"] for p in peaks)
    elif len(lettered) > 1 and lettered[0] > 1.8 * lettered[1]:
        yt = 1.25 * lettered[1]      # one peak (often a CH3) towers over the rest: cut it off
    else:
        yt = 1.1 * lettered[0]

    spec_h = 2.6
    top_h = img.shape[0] / DPI
    leg_lines = [f"{k}  {v}" for k, v in legend.items()] if legend else []
    leg_h = 0.16 * len(leg_lines) + (0.08 if leg_lines else 0)   # legend goes under the axis
    bottom = 0.5 + leg_h
    H = top_h + spec_h + 0.35 + bottom
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "xtick.labelsize": 7})
    fig = plt.figure(figsize=(FIG_W, H))
    yb = bottom + spec_h + 0.2
    w_in = img.shape[1] / DPI
    a = fig.add_axes([(FIG_W / 2 - w_in / 2) / FIG_W, yb / H, w_in / FIG_W, top_h / H])
    a.imshow(img)
    a.axis("off")
    for p, s in spots:
        a.text(p[0], p[1], s, color=BLUE, fontsize=10, fontweight="bold", ha="center", va="center")
    if cfg.get("name"):
        fig.text(0.5, (yb - 0.02) / H, cfg["name"], ha="center", va="top", fontsize=8)

    ax = fig.add_axes([0.1 / FIG_W, bottom / H, (FIG_W - 0.2) / FIG_W, spec_h / H])
    m = (x > min(xlim)) & (x < max(xlim))
    ax.plot(x[m], np.minimum(y[m], yt), color="0.1", lw=0.6)
    ax.set_xlim(*xlim)
    ax.set_ylim(-0.03 * yt, 1.15 * yt)
    ax.set_yticks([])
    for s in ("left", "right", "top"):
        ax.spines[s].set_visible(False)
    ax.set_xlabel("Chemical shift (ppm)")
    # labels: letters first, then your own labels, then solvent; each one is placed
    # above the trace and nudged upwards until it clears the labels already placed
    todo = []
    for p in peaks:
        if not (min(xlim) < p["top"] < max(xlim)):
            continue
        if show_numbers:
            todo.append((0, p, f"#{p['n']}", dict(color="#B03A2E", fontsize=7)))
        if p["n"] in peak_text:
            todo.append((1, p, ",".join(peak_text[p["n"]]), dict(color=BLUE, fontsize=10, fontweight="bold")))
        elif p["n"] in labels:
            todo.append((2, p, labels[p["n"]], dict(color=GREY, fontsize=9)))
        elif p["solvent"]:
            todo.append((3, p, p["solvent"], dict(color=GREY, fontsize=7)))
    renderer = fig.canvas.get_renderer()
    to_data = ax.transData.inverted()
    yc = np.minimum(y, yt)
    placed = []
    for _, p, text, style in sorted(todo, key=lambda t: t[0]):
        ypos = min(p["height"], yt) + 0.02 * yt
        t = ax.text(p["top"], ypos, text, ha="center", va="bottom", **style)
        for _ in range(12):
            bb = t.get_window_extent(renderer).expanded(1.05, 1.1)
            (x0, y0), (x1, _) = to_data.transform([[bb.x0, bb.y0], [bb.x1, bb.y1]])
            span = (x >= min(x0, x1)) & (x <= max(x0, x1))
            under = yc[span].max() if span.any() else 0
            if under > y0:                          # sits on the trace: lift it clear
                ypos += under - y0 + 0.01 * yt
            elif any(bb.overlaps(q) for q in placed):
                ypos += 0.07 * yt                   # overlaps another label: move up
            else:
                break
            t.set_y(ypos)
        placed.append(t.get_window_extent(renderer))
    if leg_lines:
        fig.text(0.1 / FIG_W, 0.06 / H, "\n".join(leg_lines), ha="left", va="bottom", fontsize=7, color=GREY)
    fig.savefig(out, dpi=DPI, bbox_inches="tight")
    plt.close(fig)
    return out


# ----------------------------------------------------------------------------
# interaction
# ----------------------------------------------------------------------------
def _in_notebook():
    return "ipykernel" in sys.modules


def _show(path, width=700):
    if _in_notebook():
        from IPython.display import Image as IPImage, display
        display(IPImage(path, width=width))


def _can_ask():
    return "--yes" not in sys.argv and (_in_notebook() or sys.stdin.isatty())


def ask(prompt):
    try:
        return input(prompt).strip()
    except EOFError:
        return ""


HELP = """
Press Enter to accept and make the figure, or type one or more changes:
   c=3       put letter c on peak #3            (c=3,4 if it spans two peaks; c=- to drop it)
   5=*       label peak #5 with any text        (*, ◊, d′, ...)
   5=-       leave peak #5 unlabelled
   q         stop without making the figure"""


def edit(cmd, assign, labels, envs, peaks):
    letters = {e["letter"] for e in envs}
    numbers = {p["n"] for p in peaks}
    for tok in cmd.split():
        if "=" not in tok:
            print(f"  ? did not understand {tok!r}")
            continue
        left, right = tok.split("=", 1)
        if left in letters:
            if right == "-":
                assign.pop(left, None)
                continue
            try:
                ns = [int(v) for v in right.split(",")]
            except ValueError:
                print(f"  ? {tok!r}: after '{left}=' give peak numbers, e.g. {left}=3")
                continue
            bad = [n for n in ns if n not in numbers]
            if bad:
                print(f"  ? no peak #{bad[0]}")
                continue
            assign[left] = ns
            for n in ns:
                labels.pop(n, None)
        elif left.isdigit() and int(left) in numbers:
            n = int(left)
            for L in list(assign):
                assign[L] = [v for v in assign[L] if v != n]
                if not assign[L]:
                    assign.pop(L)
            if right == "-":
                labels.pop(n, None)
            else:
                labels[n] = right
        else:
            print(f"  ? {left!r} is neither a letter in the structure nor a peak number")


def saved_path(cfg):
    return Path(cfg["csv"]).with_suffix(".assignments.json")


def load_saved(cfg, peaks, envs):
    f = saved_path(cfg)
    if not f.exists():
        return None
    d = json.loads(f.read_text(encoding="utf-8"))
    # answers saved before the shifts setting existed were made with the rules
    if d.get("shifts", "rules") != str(cfg.get("shifts", "nmrdb")):
        # the letters a, b, c ... follow the shift estimates, so they can differ between sources
        print(f"\n{f.name} was made with shifts={d.get('shifts', 'rules')!r}, not {cfg.get('shifts', 'nmrdb')!r}; "
              f"its letters may not match, so it is not offered.")
        return None
    near =lambda ppm: min(peaks, key=lambda p: abs(p["centre"] - ppm))
    letters = {e["letter"] for e in envs}
    assign = {L: [near(v)["n"] for v in ppms] for L, ppms in d.get("letters", {}).items() if L in letters}
    labels = {near(float(k))["n"]: v for k, v in d.get("labels", {}).items()}
    return assign, labels, d.get("legend", {})


def save(cfg, peaks, assign, labels, legend):
    by_n = {p["n"]: p for p in peaks}
    d = dict(structure=cfg["structure"], shifts=str(cfg.get("shifts", "nmrdb")),
             letters={L: [round(by_n[n]["centre"], 3) for n in ns] for L, ns in assign.items()},
             labels={f"{by_n[n]['centre']:.3f}": t for n, t in labels.items()},
             legend=legend)
    saved_path(cfg).write_text(json.dumps(d, indent=2, ensure_ascii=False), encoding="utf-8")


def run(cfg=None):
    cfg = cfg or CONFIG
    x, y = load_spectrum(cfg["csv"], cfg["solvent"])
    mol = load_structure(cfg["structure"])
    predicted, source = predicted_shifts(mol, cfg)
    print(f"Shift estimates from: {source}.")
    envs = environments(mol, cfg.get("label_exchangeable", False), predicted)
    peaks = find_peaks(x, y, cfg["solvent"], cfg.get("min_peak", 0.02))
    if cfg.get("splitting", True):
        peak_multiplets(x, y, peaks, cfg.get("mhz") or 500)
        expected_splitting(mol, envs, cfg["solvent"])
    assign, scale = propose(envs, peaks)
    labels, legend = {}, {}

    saved = load_saved(cfg, peaks, envs)
    if saved:
        use = True
        if _can_ask():
            use = ask(f"\nFound saved answers in {saved_path(cfg).name}. Use them? [Y/n] ").lower() in ("", "y", "yes")
        if use:
            assign, labels, legend = saved
            if not _can_ask():
                print("Using saved answers.")

    stem = Path(cfg["out"]).with_suffix("")
    while True:
        show_table(envs, peaks, assign, labels, scale)
        rows, calls = show_scores(envs, peaks, assign, scale)
        sig = signal_count(envs, peaks, assign)
        ss = signal_score(sig, peaks)
        draw_score_chart(rows, calls, f"{stem}_scores.png", signals=signal_notes(sig, envs),
                         signal_score=ss, overall=assignment_score(rows, ss))
        prop = draw_figure(cfg, x, y, mol, envs, peaks, assign, labels, legend,
                           f"{stem}_proposal.png", show_numbers=True)
        _show(prop)
        if not _can_ask():
            break
        print(HELP)
        cmd = ask("> ")
        if cmd == "":
            break
        if cmd.lower() in ("q", "quit"):
            print("Stopped; nothing saved.")
            return
        edit(cmd, assign, labels, envs, peaks)

    if _can_ask():
        for sym in sorted({t for t in labels.values()} - set(legend)):
            meaning = ask(f"What does '{sym}' stand for, for the legend? (Enter to leave it out) ")
            if meaning:
                legend[sym] = meaning
    save(cfg, peaks, assign, labels, legend)
    out = draw_figure(cfg, x, y, mol, envs, peaks, assign, labels, legend, cfg["out"])
    print(f"\nSaved {Path(out).resolve()}")
    print(f"Answers saved in {saved_path(cfg).name} (delete it to start over).")
    _show(out)


if __name__ == "__main__":
    run()

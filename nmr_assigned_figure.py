"""
Assigned 1H NMR figure: structure with lettered protons above a spectrum with
matching letters on the peaks.

Input : an XY text export from MestReNova (two columns: ppm, intensity;
        tab, comma or space separated, no header needed).
Output: a PNG sized for a full journal page width (7.2 in, 400 dpi).

Requires: python -m pip install numpy pandas matplotlib rdkit

Use   : edit the CONFIG block below, then run
            python nmr_assigned_figure.py
        or paste the whole file into a Jupyter cell.
"""
from pathlib import Path
import io

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from PIL import Image
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

# ----------------------------------------------------------------------------
# CONFIG: everything specific to one spectrum lives here
# ----------------------------------------------------------------------------
CONFIG = dict(
    csv="20240815_TC29_H_MeOD.1.fid.csv",       # MestReNova XY export
    out="GmMA_1H_NMR_assigned.png",
    # referencing: where the solvent residual sits in the file vs. where it should be
    solvent_window=(3.30, 3.34),                 # search window for the residual peak
    solvent_true_ppm=3.31,                       # CHD2OD = 3.31; DMSO-d5 = 2.50; CHCl3 = 7.26
    xlim=(6.5, 1.0),                             # high ppm on the left, as NMR convention
    clip_at=150,                                 # intensity at which tall peaks are cut off (None = no cut)
    # structures: SMILES, a SMARTS whose :n map numbers mark the lettered atoms, letters per map number
    molecules=[
        dict(smiles="C=C(C)C(=O)OCC(O)CO",
             smarts="[CH2:1]=C([CH3:6])C(=O)O[CH2:3][CH1:4](O)[CH2:5]O",
             letters={1: "a,b", 6: "f", 3: "c", 4: "d", 5: "e"},
             caption="GmMA (2,3-dihydroxypropyl methacrylate)", color="#1F4E9C", x_in=2.7),
        dict(smiles="C=C(C)C(=O)OC(CO)CO",
             smarts="[CH2]=C([CH3])C(=O)O[CH1:4]([CH2:5]O)[CH2]O",
             letters={4: "d′", 5: "e′"},
             caption="regioisomer (1,3-dihydroxyprop-2-yl methacrylate)", color="#7A4FA0", x_in=5.6),
    ],
    # peak labels: (ppm, text, style)   style: "main", "minor" (purple) or "other" (grey)
    peaks=[(6.141, "a", "main"), (5.634, "b", "main"), (4.18, "c", "main"),
           (3.874, "d", "main"), (3.585, "e", "main"), (1.946, "f", "main"),
           (4.948, "d′", "minor"), (3.718, "e′", "minor"),
           (4.822, "HDO", "other"), (3.31, "MeOD", "other"),
           (2.014, "*", "other"), (1.238, "*", "other"),
           (2.835, "◊", "other"), (2.674, "◊", "other")],
    legend="* ethyl acetate\n◊ glycidyl methacrylate (residual)",
)

STYLE = {"main": dict(color="#1F4E9C", fontsize=10, fontweight="bold"),
         "minor": dict(color="#7A4FA0", fontsize=10, fontweight="bold"),
         "other": dict(color="0.45", fontsize=7, fontweight="normal")}
DPI, FIG_W = 400, 7.2           # full page width; use 3.5 for one journal column
BOND_PX, FONT_PX = 80, 40       # at 400 dpi: 0.2 in bonds, ~7 pt atom labels


def load_spectrum(path, solvent_window, solvent_true_ppm):
    d = pd.read_csv(path, sep=None, engine="python", header=None, usecols=[0, 1], names=["ppm", "I"])
    d = d.apply(pd.to_numeric, errors="coerce").dropna().sort_values("ppm")
    x, y = d.ppm.to_numpy(), d.I.to_numpy()
    y = y - np.median(y)                                  # baseline to ~0
    w = (x > solvent_window[0]) & (x < solvent_window[1])
    shift = x[w][np.argmax(y[w])] - solvent_true_ppm      # re-reference to the solvent residual
    print(f"re-referenced by {-shift:+.3f} ppm")
    return x - shift, y


def draw_molecule(smiles, smarts, letters, color):
    mol = Chem.MolFromSmiles(smiles)
    rdDepictor.SetPreferCoordGen(True)
    rdDepictor.Compute2DCoords(mol)
    P = mol.GetConformer().GetPositions()[:, :2]
    bl = np.mean([np.linalg.norm(P[b.GetBeginAtomIdx()] - P[b.GetEndAtomIdx()]) for b in mol.GetBonds()])
    w, h = ((P.max(0) - P.min(0)) / bl + 2.6) * BOND_PX
    dr = rdMolDraw2D.MolDraw2DCairo(int(w), int(h))
    o = dr.drawOptions()
    o.fixedBondLength, o.fixedFontSize, o.bondLineWidth, o.padding = BOND_PX, FONT_PX, 3, 0.02
    dr.DrawMolecule(mol)
    dr.FinishDrawing()
    img = np.asarray(Image.open(io.BytesIO(dr.GetDrawingText())).convert("RGB"))

    q = Chem.MolFromSmarts(smarts)
    match = mol.GetSubstructMatch(q)
    xy = lambda i: np.array([dr.GetDrawCoords(i).x, dr.GetDrawCoords(i).y])
    atoms = np.array([xy(i) for i in range(mol.GetNumAtoms())])
    mids = np.array([(xy(b.GetBeginAtomIdx()) + xy(b.GetEndAtomIdx())) / 2 for b in mol.GetBonds()])
    spots = []
    for k, qa in enumerate(q.GetAtoms()):
        n = qa.GetAtomMapNum()
        if n in letters:
            c = xy(match[k])
            # try 24 directions around the atom; keep the one farthest from atoms and bonds
            cands = [c + 48 * np.array([np.cos(t), np.sin(t)]) for t in np.linspace(0, 2 * np.pi, 24, endpoint=False)]
            best = max(cands, key=lambda p: min(np.linalg.norm(atoms - p, axis=1).min(),
                                                np.linalg.norm(mids - p, axis=1).min()))
            spots.append((best, letters[n]))
    return img, spots


def make_figure(cfg):
    x, y = load_spectrum(cfg["csv"], cfg["solvent_window"], cfg["solvent_true_ppm"])
    mols = [(m, *draw_molecule(m["smiles"], m["smarts"], m["letters"], m["color"])) for m in cfg["molecules"]]
    top_h = max(img.shape[0] for _, img, _ in mols) / DPI
    spec_h = 2.6
    H = top_h + spec_h + 0.85
    plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "xtick.labelsize": 7})
    fig = plt.figure(figsize=(FIG_W, H))

    # structures, placed 1:1 at 400 dpi so their labels stay ~7 pt
    yb = spec_h + 0.7
    for m, img, spots in mols:
        w_in, h_in = img.shape[1] / DPI, img.shape[0] / DPI
        a = fig.add_axes([(m["x_in"] - w_in / 2) / FIG_W, yb / H, w_in / FIG_W, h_in / H])
        a.imshow(img)
        a.axis("off")
        for p, s in spots:
            a.text(p[0], p[1], s, color=m["color"], fontsize=10, fontweight="bold", ha="center", va="center")
        fig.text(m["x_in"] / FIG_W, (yb - 0.02) / H, m["caption"], ha="center", va="top", fontsize=8,
                 color="black" if m is cfg["molecules"][0] else m["color"])

    # spectrum
    ax = fig.add_axes([0.1 / FIG_W, 0.5 / H, (FIG_W - 0.2) / FIG_W, spec_h / H])
    lo, hi = min(cfg["xlim"]), max(cfg["xlim"])
    m = (x > lo) & (x < hi)
    yt = cfg["clip_at"] or y[m].max()
    ax.plot(x[m], np.minimum(y[m], yt), color="0.1", lw=0.6)
    ax.set_xlim(*cfg["xlim"])
    ax.set_ylim(-0.03 * yt, 1.12 * yt)
    ax.set_yticks([])
    for s in ("left", "right", "top"):
        ax.spines[s].set_visible(False)
    ax.set_xlabel("Chemical shift (ppm)")
    for ppm, text, style in cfg["peaks"]:
        near = (x > ppm - 0.03) & (x < ppm + 0.03)
        ytop = min(y[near].max(), yt)
        ax.text(ppm, ytop + 0.02 * yt, text, ha="center", va="bottom", **STYLE[style])
    if cfg.get("legend"):
        ax.text(hi - 0.05, 1.10 * yt, cfg["legend"], ha="left", va="top", fontsize=7, color="0.45")

    fig.savefig(cfg["out"], dpi=DPI, bbox_inches="tight")
    plt.close(fig)
    print("saved", Path(cfg["out"]).resolve())


if __name__ == "__main__":
    make_figure(CONFIG)

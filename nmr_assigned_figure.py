"""
Assigned 1H NMR figure: structure with lettered protons above a spectrum with
matching letters on the peaks.

Input : an XY text export from MestReNova (two columns: ppm, intensity;
        tab, comma or space separated, no header needed).
Output: a PNG sized for a full journal page width (7.2 in, 400 dpi).

Requires: python -m pip install numpy pandas matplotlib pillow rdkit

Workflow (in Jupyter use  %run nmr_assigned_figure.py ; in a terminal  python nmr_assigned_figure.py )
  1. Put each molecule's SMILES in CONFIG and leave its  letters={}  empty.
  2. Run the script. With empty letters it draws every molecule with each atom
     numbered (atom_numbers_1.png, ...), lists the atoms that carry hydrogens,
     and stops.
  3. For every carbon (or O, N) whose protons you want lettered, write
     atom number: "letter"   in that molecule's  letters,  and fill in the peak labels.
  4. Run the script again. It shows each structure with "number:letter" on the
     lettered atoms, asks you to confirm, then makes the figure.
     Add  --yes  to skip the question;  --atoms  only draws the numbered structures.
"""
from pathlib import Path
import io
import sys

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
    # structures: SMILES, and  letters = {atom number: letter}  using the numbers that
    # number_atoms() shows. The letter is drawn next to that atom.
    molecules=[
        dict(smiles="C=C(C)C(=O)OCC(O)CO",
             letters={0: "a,b", 2: "f", 6: "c", 7: "d", 9: "e"},
             caption="GmMA (2,3-dihydroxypropyl methacrylate)", color="#1F4E9C", x_in=2.7),
        dict(smiles="C=C(C)C(=O)OC(CO)CO",
             letters={6: "d′", 7: "e′"},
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


def _mol_with_coords(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"RDKit could not read the SMILES: {smiles!r}")
    rdDepictor.SetPreferCoordGen(True)
    rdDepictor.Compute2DCoords(mol)
    return mol


def _canvas(mol, pad_bonds=2.6):
    P = mol.GetConformer().GetPositions()[:, :2]
    bl = np.mean([np.linalg.norm(P[b.GetBeginAtomIdx()] - P[b.GetEndAtomIdx()]) for b in mol.GetBonds()])
    w, h = ((P.max(0) - P.min(0)) / bl + pad_bonds) * BOND_PX
    dr = rdMolDraw2D.MolDraw2DCairo(int(w), int(h))
    o = dr.drawOptions()
    o.fixedBondLength, o.fixedFontSize, o.bondLineWidth, o.padding = BOND_PX, FONT_PX, 3, 0.02
    return dr


def _in_notebook():
    return "ipykernel" in sys.modules


def _show(img):
    """Show a picture under the cell when running in Jupyter."""
    if _in_notebook():
        from IPython.display import display
        display(img)


def number_atoms(cfg=None, prefix="atom_numbers", with_letters=False):
    """Draw each molecule in CONFIG with every atom numbered.

    Hydrogens are not drawn: number the carbon (or O/N) that carries them.
    With with_letters=True, lettered atoms show "number:letter" so you can check
    that each letter sits on the atom you meant.
    Saves <prefix>_1.png, <prefix>_2.png, ... and shows them in Jupyter.
    """
    cfg = cfg or CONFIG
    for k, m in enumerate(cfg["molecules"], start=1):
        mol = _mol_with_coords(m["smiles"])
        letters = m.get("letters", {}) if with_letters else {}
        for a in mol.GetAtoms():
            i = a.GetIdx()
            a.SetProp("atomNote", f"{i}:{letters[i]}" if i in letters else str(i))
        dr = _canvas(mol, pad_bonds=3.0)
        o = dr.drawOptions()
        o.annotationFontScale = 0.9
        dr.DrawMolecule(mol)
        dr.FinishDrawing()
        img = Image.open(io.BytesIO(dr.GetDrawingText()))
        path = f"{prefix}_{k}.png"
        img.save(path)
        print(f"\n{path}: {m.get('caption', m['smiles'])}")
        for a in mol.GetAtoms():
            nH = a.GetTotalNumHs()
            if nH:
                i = a.GetIdx()
                tag = f"  ->  {letters[i]}" if i in letters else ""
                print(f"   atom {i:>2}  {a.GetSymbol()}H{nH if nH > 1 else ''}{tag}")
        _show(img)


def _confirm(question):
    """Ask yes/no in a terminal or a Jupyter cell; skip when nobody can answer."""
    if "--yes" in sys.argv:
        return True
    if not (_in_notebook() or sys.stdin.isatty()):
        return True
    answer = input(f"{question} [Y/n] ").strip().lower()
    return answer in ("", "y", "yes")


def run(cfg=None):
    """Guided run: number the atoms, check the letters, then make the figure."""
    cfg = cfg or CONFIG
    if any(not m.get("letters") for m in cfg["molecules"]):
        number_atoms(cfg)
        print("\nSome molecules have no letters yet. Use the atom numbers above to fill in")
        print("  letters={atom number: \"letter\", ...}  for each molecule in CONFIG, then run again.")
        return
    number_atoms(cfg, prefix="letter_check", with_letters=True)
    if not _confirm("\nDoes each letter sit on the atom you meant? Make the figure?"):
        print("Stopped. Fix the letters in CONFIG and run again.")
        return
    make_figure(cfg)


def load_spectrum(path, solvent_window, solvent_true_ppm):
    d = pd.read_csv(path, sep=None, engine="python", header=None, usecols=[0, 1], names=["ppm", "I"])
    d = d.apply(pd.to_numeric, errors="coerce").dropna().sort_values("ppm")
    x, y = d.ppm.to_numpy(), d.I.to_numpy()
    y = y - np.median(y)                                  # baseline to ~0
    w = (x > solvent_window[0]) & (x < solvent_window[1])
    shift = x[w][np.argmax(y[w])] - solvent_true_ppm      # re-reference to the solvent residual
    print(f"re-referenced by {-shift:+.3f} ppm")
    return x - shift, y


def draw_molecule(smiles, letters):
    mol = _mol_with_coords(smiles)
    dr = _canvas(mol)
    dr.DrawMolecule(mol)
    dr.FinishDrawing()
    img = np.asarray(Image.open(io.BytesIO(dr.GetDrawingText())).convert("RGB"))

    xy = lambda i: np.array([dr.GetDrawCoords(i).x, dr.GetDrawCoords(i).y])
    atoms = np.array([xy(i) for i in range(mol.GetNumAtoms())])
    mids = np.array([(xy(b.GetBeginAtomIdx()) + xy(b.GetEndAtomIdx())) / 2 for b in mol.GetBonds()])
    spots = []
    for idx, letter in letters.items():
        if not 0 <= idx < mol.GetNumAtoms():
            raise ValueError(f"atom {idx} does not exist in {smiles!r}; run number_atoms() to see the numbers")
        if mol.GetAtomWithIdx(idx).GetTotalNumHs() == 0:
            print(f"warning: atom {idx} in {smiles!r} carries no hydrogens; check letters")
        c = xy(idx)
        # try 24 directions around the atom; keep the one farthest from atoms and bonds
        cands = [c + 48 * np.array([np.cos(t), np.sin(t)]) for t in np.linspace(0, 2 * np.pi, 24, endpoint=False)]
        best = max(cands, key=lambda p: min(np.linalg.norm(atoms - p, axis=1).min(),
                                            np.linalg.norm(mids - p, axis=1).min()))
        spots.append((best, letter))
    return img, spots


def make_figure(cfg=None):
    cfg = cfg or CONFIG
    x, y = load_spectrum(cfg["csv"], cfg["solvent_window"], cfg["solvent_true_ppm"])
    mols = [(m, *draw_molecule(m["smiles"], m["letters"])) for m in cfg["molecules"]]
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
    if _in_notebook():
        from IPython.display import Image as IPImage, display
        display(IPImage(cfg["out"], width=700))


if __name__ == "__main__":
    # python nmr_assigned_figure.py            guided run (check letters, then figure)
    # python nmr_assigned_figure.py --atoms    numbered structures only
    # python nmr_assigned_figure.py --yes      skip the confirmation question
    # (in Jupyter:  %run nmr_assigned_figure.py   with the same options)
    if "--atoms" in sys.argv:
        number_atoms()
    else:
        run()

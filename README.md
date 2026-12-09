# Assigned ¹H NMR figures

A small Python script that turns a processed ¹H NMR spectrum exported from
MestReNova into a publication-ready figure: the molecule drawn above the
spectrum, with each proton environment lettered on the structure and the same
letters on the matching peaks.

![Example: GmMA in CD3OD](example_GmMA_1H_NMR.png)

## Why

MestReNova is the right tool for processing (phasing, baseline correction,
referencing, integration), but drawing figures in it means setting fonts,
labels and scaling by hand for every spectrum. This script does the drawing
step from a short settings block, so a whole series of monomer spectra comes
out at the same size, with the same fonts and label style, and can be rebuilt
in seconds after reprocessing.

## What it does

1. Reads a two-column XY export (ppm, intensity).
2. Sets the baseline to zero and re-references the spectrum to the solvent
   residual peak you specify.
3. Draws each structure from SMILES with RDKit at a fixed bond length, so atom
   labels are ~7 pt at the final printed size.
4. Places a letter next to each proton environment you mark in a SMARTS
   pattern, choosing the spot farthest from bonds and other atoms.
5. Plots the spectrum (reversed ppm axis, no intensity axis), optionally
   cutting off tall solvent peaks so small multiplets stay readable.
6. Puts each peak label just above the tallest point within ±0.03 ppm of the
   position you give.
7. Saves a 7.2-inch-wide (full journal page), 400 dpi PNG.

## Requirements

- Python 3.8 or later
- numpy, pandas, matplotlib, Pillow, RDKit

```bash
python -m pip install -r requirements.txt
```

## Quick start

1. **Process in MestReNova.** Phase, baseline-correct and reference the
   spectrum, and decide your assignments.
2. **Export XY data.** Use *File ▸ Save As…* and choose the ASCII/text XY
   format (the wording varies slightly between MestReNova versions). Export the
   full spectral width with ppm as the x unit. The file should have two
   columns: ppm and intensity.
3. **Edit the `CONFIG` block** at the top of `nmr_assigned_figure.py`
   (see below).
4. **Run it:**

   ```bash
   python nmr_assigned_figure.py
   ```

   It also runs if you paste the whole file into a Jupyter cell.

## Settings (`CONFIG`)

| Key | Meaning | Example |
|---|---|---|
| `csv` | MestReNova XY export | `"20240815_TC29_H_MeOD.1.fid.csv"` |
| `out` | Output file name (`.png`, `.pdf` or `.svg`) | `"GmMA_1H_NMR_assigned.png"` |
| `solvent_window` | ppm window to search for the solvent residual peak | `(3.30, 3.34)` |
| `solvent_true_ppm` | Where that residual should sit | `3.31` |
| `xlim` | Plotted range, high ppm first | `(6.5, 1.0)` |
| `clip_at` | Intensity at which tall peaks are cut off (`None` = no cut) | `150` |
| `molecules` | One entry per structure drawn above the spectrum (see below) | |
| `peaks` | `(ppm, text, style)` for each label on the spectrum | `(3.874, "d", "main")` |
| `legend` | Text block for impurity and solvent symbols | `"* ethyl acetate"` |

Common solvent residuals:

| Solvent | `solvent_window` | `solvent_true_ppm` |
|---|---|---|
| CD₃OD (CHD₂OD) | `(3.30, 3.34)` | `3.31` |
| DMSO-d₆ | `(2.48, 2.53)` | `2.50` |
| CDCl₃ | `(7.24, 7.29)` | `7.26` |
| D₂O (HDO) | `(4.70, 4.85)` | `4.79` |

The HDO position moves with temperature and with what is dissolved, so for
D₂O an internal standard is the safer reference.

### Defining a molecule

```python
dict(
    smiles="C=C(C)C(=O)OCC(O)CO",                                   # the structure
    smarts="[CH2:1]=C([CH3:6])C(=O)O[CH2:3][CH1:4](O)[CH2:5]O",     # atoms to letter, numbered :1, :3, ...
    letters={1: "a,b", 6: "f", 3: "c", 4: "d", 5: "e"},             # number -> letter shown
    caption="GmMA (2,3-dihydroxypropyl methacrylate)",
    color="#1F4E9C",
    x_in=2.7,                                                       # horizontal centre, inches from the left
)
```

The SMARTS pattern must match the SMILES. Each atom you want lettered gets a
map number (`:1`, `:2`, …), and `letters` says which letter goes on that atom.

### Peak label styles

| Style | Use | Look |
|---|---|---|
| `"main"` | Protons of the main compound | bold, blue |
| `"minor"` | A second species shown with its own structure (e.g. a regioisomer) | bold, purple |
| `"other"` | Solvents and impurities (`*`, `◊`, `HDO`, `MeOD`) | small, grey |

## Figure size and format

- The figure is built at its final printed width (`FIG_W = 7.2` in for a full
  page; set `3.5` for one journal column), and the structure is placed at 1:1
  scale. Don't resize the image afterwards: that is what keeps every label the
  same legible size.
- PNG at 400 dpi is the default. For vector art, give `out` a `.pdf` or `.svg`
  name. The spectrum and text are then vector; the structure stays a 400 dpi
  image.

## Tips

- If two letters collide, nudge a label's ppm value slightly, or change a
  structure's `x_in`.
- Keep the same colours and letter scheme across a series of figures that will
  sit side by side.
- Always look at the saved figure before using it.

## Files

| File | Purpose |
|---|---|
| `nmr_assigned_figure.py` | The script |
| `requirements.txt` | Python packages |
| `example_GmMA_1H_NMR.png` | Example output (glycerol monomethacrylate in CD₃OD) |
| `LICENSE` | CC0 1.0 Universal public domain dedication |

## License

[![CC0](https://licensebuttons.net/p/zero/1.0/88x31.png)](https://creativecommons.org/publicdomain/zero/1.0/)

To the extent possible under law, the author has waived all copyright and
related or neighboring rights to this work and dedicated it to the public
domain under [CC0 1.0 Universal](https://creativecommons.org/publicdomain/zero/1.0/).
See [LICENSE](LICENSE). You may copy, modify and use it for any purpose,
without asking permission; a citation is appreciated but not required.

## Acknowledgements

The lettering scheme for glycerol monomethacrylate follows Ratcliffe, Ryan &
Armes, *Macromolecules* **2013**, 46, 769–777.

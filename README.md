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
4. Places a letter next to each atom you list by number (the script shows you
   the numbers), choosing the spot farthest from bonds and other atoms.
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
3. **Put your molecule's SMILES in the `CONFIG` block** at the top of
   `nmr_assigned_figure.py`, with an empty `letters={}`.
4. **Run the script.** Because the letters are empty, it draws each molecule
   with every atom numbered, lists the atoms that carry hydrogens, and stops.
5. **Fill in the letters and peak labels** in `CONFIG` (see
   [Lettering the protons](#lettering-the-protons) below).
6. **Run the script again.** It shows each structure with `number:letter` on
   the atoms you lettered and asks:

   ```text
   Does each letter sit on the atom you meant? Make the figure? [Y/n]
   ```

   Press **Enter** to make the figure, or type **n** to stop and fix the
   letters.

```bash
python nmr_assigned_figure.py            # guided run (steps 4 and 6)
python nmr_assigned_figure.py --atoms    # numbered structures only
python nmr_assigned_figure.py --yes      # skip the question (e.g. re-running a finished figure)
```

### Running it in JupyterLab

JupyterLab opens a `.py` file in a text editor with no kernel, so **Run** is
greyed out there. Open a notebook in the same folder instead and run:

```python
%run nmr_assigned_figure.py
```

The numbered structures, the letter check and the finished figure all appear
under the cell, and the yes/no question appears as an input box. The same
`--atoms` and `--yes` options work, e.g. `%run nmr_assigned_figure.py --yes`.

If you see `No module named 'rdkit'`, run `%pip install rdkit` in a cell and
restart the kernel (**Kernel ▸ Restart Kernel**). On Anaconda, use
`%conda install -c conda-forge rdkit` if pip fails.

## Settings (`CONFIG`)

| Key | Meaning | Example |
|---|---|---|
| `csv` | MestReNova XY export | `"20240815_TC29_H_MeOD.1.fid.csv"` |
| `out` | Output file name (`.png`, `.pdf` or `.svg`) | `"GmMA_1H_NMR_assigned.png"` |
| `solvent_window` | ppm window to search for the solvent residual peak | `(3.30, 3.34)` |
| `solvent_true_ppm` | Where that residual should sit | `3.31` |
| `xlim` | Plotted range, high ppm first | `(6.5, 1.0)` |
| `clip_at` | Intensity at which tall peaks are cut off (`None` = no cut) | `150` |
| `molecules` | One entry per structure drawn above the spectrum (see [Lettering the protons](#lettering-the-protons)) | |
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

## Lettering the protons

Each molecule needs two things: its **SMILES** and a **`letters`** list that
says which atom gets which letter.

### Step 1: get the SMILES

The SMILES is a one-line text version of the structure. Easy ways to get it:

- **ChemDraw:** select the structure, then *Edit ▸ Copy As ▸ SMILES*.
- **MestReNova:** select the drawn structure, then *Copy Special ▸ SMILES*
  (wording varies by version).
- **PubChem:** search the compound; the SMILES is under *Names and Identifiers*.

Paste it into `smiles=` for that molecule. For example, GmMA is
`C=C(C)C(=O)OCC(O)CO`.

### Step 2: see the atom numbers

Leave `letters={}` empty and run the script (`%run nmr_assigned_figure.py` in
Jupyter). For each molecule it shows and saves `atom_numbers_1.png`,
`atom_numbers_2.png`, … with every atom numbered, and prints which atoms carry
hydrogens:

![Atom numbers for GmMA](example_atom_numbers.png)

```text
atom_numbers_1.png: GmMA (2,3-dihydroxypropyl methacrylate)
   atom  0  CH2
   atom  2  CH3
   atom  6  CH2
   atom  7  CH
   atom  8  OH
   atom  9  CH2
   atom 10  OH
```

Hydrogens aren't drawn, so **you letter the carbon (or O, N) that carries
them.** The printed list shows which atoms have hydrogens, so you only need to
think about those.

### Step 3: write the letters

In that molecule's entry, list `atom number: "letter"`:

```python
dict(
    smiles="C=C(C)C(=O)OCC(O)CO",
    letters={0: "a,b",   # vinyl =CH2: two different protons, so two letters
             2: "f",     # CH3
             6: "c",     # ester OCH2
             7: "d",     # CH
             9: "e"},    # CH2OH
    caption="GmMA (2,3-dihydroxypropyl methacrylate)",
    color="#1F4E9C",
    x_in=2.7,            # horizontal centre of the structure, inches from the left
)
```

Rules of thumb:

- **One letter per proton environment.** Protons that give the same peak share
  a letter. If a carbon's protons are different from each other (a vinyl
  `=CH2`, or diastereotopic CH₂ protons that give two peaks), write both
  letters, e.g. `"a,b"`.
- **Equivalent groups need only one letter.** In a symmetric molecule, letter
  one of them.
- **Leave out atoms you don't want lettered**, such as OH protons that exchange
  with the solvent.
- **Use the same letters in `peaks`.** Each letter on the structure should
  appear on its peak, e.g. `(3.874, "d", "main")`.
- **The numbers depend on the SMILES.** If you change the SMILES, run `--atoms`
  again, because the numbering may change.

### Step 4: check, then make the figure

Run the script again. Before drawing the figure it shows each structure with
`number:letter` on the lettered atoms (saved as `letter_check_1.png`, …) and
prints the same list, for example `atom  7  CH  ->  d`. If every letter is on
the atom you meant, press **Enter**; otherwise type **n**, fix `letters`, and
run again.

The script also warns you if you letter an atom that has no hydrogens, and
stops with a message if you give a number that doesn't exist.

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
| `example_atom_numbers.png` | Example of the `--atoms` picture used to choose letters |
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

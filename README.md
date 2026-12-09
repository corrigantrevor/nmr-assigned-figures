# nmr-assigned-figures

Publication-ready ¹H NMR figures with lettered proton assignments, from
MestReNova XY exports.

You give the script the spectrum, the structure and the solvent. It works out
the proton environments, picks and integrates the peaks, **proposes which letter
goes on which peak**, shows you the proposal, and lets you accept it or fix it
with a short command such as `c=4`. The figure is drawn with the structure on
top (protons lettered) and the matching letters on the peaks.

![Example: GmMA in CD3OD](example_GmMA_1H_NMR.png)

## Requirements

- Python 3.8 or later
- numpy, pandas, SciPy (1.9 or later), matplotlib, Pillow, RDKit

```bash
python -m pip install -r requirements.txt
```

In Jupyter, run `%pip install numpy pandas scipy matplotlib pillow rdkit` in a
cell and restart the kernel. On Anaconda, if pip fails for RDKit, use
`%conda install -c conda-forge rdkit`.

## Quick start

1. **Process in MestReNova**: phase, baseline-correct and reference the
   spectrum.
2. **Export the spectrum as XY text**: *File ▸ Save As…* and choose the
   ASCII/text XY option (wording varies a little between versions). Export the
   full spectral width with ppm as the x unit. You get two columns: ppm and
   intensity.
3. **Edit the four lines at the top of `nmr_assigned_figure.py`:**

   ```python
   CONFIG = dict(
       csv="20240815_TC29_H_MeOD.1.fid.csv",           # your export
       structure="C=C(C)C(=O)OCC(O)CO",                # SMILES, or a .mol file name
       name="GmMA (2,3-dihydroxypropyl methacrylate)",  # caption under the structure
       solvent="CD3OD",                                # CD3OD, DMSO, CDCl3 or D2O
       ...
   ```

4. **Run it:**

   ```bash
   python nmr_assigned_figure.py
   ```

   or, in a Jupyter notebook in the same folder:

   ```python
   %run nmr_assigned_figure.py
   ```

   (JupyterLab opens `.py` files in a text editor where **Run** is greyed out;
   run them from a notebook cell as above.)

   **Save the file (Ctrl+S, or Cmd+S on a Mac) after editing `CONFIG`.** `%run`
   reads the file from disk, so unsaved edits are ignored and you get the
   previous molecule again. In JupyterLab an unsaved file shows a dot (●) on
   its tab.

5. **Check the proposal and press Enter**, or type corrections (next section).

## What happens when you run it

### 1. The proposal

The script prints two tables and shows a proposal figure, with every peak
numbered in red (#1, #2, …) and the proposed letter above it:

![Proposal figure](example_proposal.png)

```text
Proton environments
  letter  protons                 nH   est. ppm  ->  peak
  a       CH2 (one of =CH2)        1     6.10   ->  #1
  b       CH2 (one of =CH2)        1     5.60   ->  #2
  c       CH2                      2     4.20   ->  #4
  d       CH                       1     4.05   ->  #5
  e       CH2                      2     3.60   ->  #7
  f       CH3                      3     1.80   ->  #9

Peaks
  peak   ppm    range          H (from integral)   label
  #1     6.14    6.24-6.07          1.03          a
  #2     5.63    5.73-5.52          1.08          b
  #3     4.83    5.00-4.71                        HDO (solvent)
  #4     4.18    4.33-4.03          1.94          c
  #5     3.88    4.03-3.79          0.90          d
  #6     3.72    3.79-3.67          0.50
  #7     3.59    3.67-3.45          1.86          e
  #8     3.31    3.38-3.22                        CD3OD (solvent)
  #9     1.95    2.09-1.81          3.16          f
  #10    1.24    1.28-1.19          0.11
```

- **Letters** go a, b, c … from high to low estimated shift. Protons that are
  equivalent by symmetry share a letter. The two protons of a terminal `=CH₂`
  get a letter each.
- **"H (from integral)"** is each peak's integral in protons. Compare it with
  `nH` to check an assignment at a glance.
- **Solvent and water peaks** are found and labelled in grey automatically.

### 2. Accept or correct

```text
Press Enter to accept and make the figure, or type one or more changes:
   c=3       put letter c on peak #3            (c=3,4 if it spans two peaks; c=- to drop it)
   5=*       label peak #5 with any text        (*, ◊, d′, ...)
   5=-       leave peak #5 unlabelled
   q         stop without making the figure
```

You can type several changes on one line, e.g. `6=e′ 10=*`. The tables and the
proposal figure update after each change; press Enter when it's right.

### 3. Legend

For each extra label you used (e.g. `*`), it asks what it stands for, e.g.
*ethyl acetate*. Press Enter to leave it out of the legend.

### 4. The figure, and your answers saved

The figure is saved under the `out` name, and your answers are saved next to
the CSV as `<csv name>.assignments.json`. Next time you run the same spectrum,
the script offers to reuse them, so a re-run after reprocessing is just
**Enter, Enter**. Delete that file to start over.

Add `--yes` to skip all questions and accept the proposal (or the saved
answers): `python nmr_assigned_figure.py --yes`.

## Settings

| Key | Meaning | Default / example |
|---|---|---|
| `csv` | MestReNova XY export | `"20240815_TC29_H_MeOD.1.fid.csv"` |
| `structure` | SMILES, or a `.mol` file saved from MestReNova or ChemDraw | `"C=C(C)C(=O)OCC(O)CO"` |
| `name` | Caption under the structure | `"GmMA (...)"` |
| `solvent` | `CD3OD`, `DMSO`, `CDCl3` or `D2O` (sets the referencing and the grey solvent labels) | `"CD3OD"` |
| `out` | Output file (`.png`, `.pdf` or `.svg`) | `"GmMA_1H_NMR_assigned.png"` |
| `xlim` | Plotted ppm range, high first; `None` = fitted to the labelled peaks | `None` or `(6.5, 1.0)` |
| `min_peak` | Ignore peaks smaller than this fraction of the largest | `0.02` |
| `label_exchangeable` | Also letter OH / NH protons | `False` |

### Getting the SMILES or MOL file

- **PubChem**: search the compound; the SMILES is under *Names and
  Identifiers*.
- **ChemDraw**: select the structure, then *Edit ▸ Copy As ▸ SMILES*.
- **MestReNova**: select the structure and save it as an MDL Molfile (`.mol`),
  then set `structure="GmMA.mol"`. If your version offers *Copy Special ▸
  SMILES*, that works too.

## How the proposal is made (and its limits)

- **Shift estimates** come from simple additivity rules (base values for CH₃,
  CH₂ and CH plus increments for neighbouring O, N, S, halogens, C=O, C=C, CN
  and aromatic rings). They are rough, typically within a few tenths of a ppm,
  which is enough to put the environments in the right order for most small
  molecules. They are not a substitute for an NMR predictor.
- **Peaks** are found as stretches of signal above the baseline, split at deep
  valleys, so separate multiplets stay separate and the lines of one multiplet
  stay together.
- **Matching** chooses, for each letter, the peak (or two neighbouring peaks,
  for a CH₂ whose two protons are split apart) that best fits both the
  estimated shift and the proton count, with no peak used twice.

Always check the proposal. It works best for small, clean monomers. It will need
correcting for overlapping multiplets, strongly shifted protons that the simple
rules don't cover, and samples that aren't what the structure says. That's why
it stops to ask.

## Figure size and format

- Built at a full journal page width (7.2 in) at 400 dpi. For one column, set
  `FIG_W = 3.5` near the top of the script.
- The structure is placed at 1:1 scale, so don't resize the image afterwards;
  that keeps every label the same legible size.
- If one peak (often a CH₃) towers over the rest, it's cut off so the smaller
  multiplets stay readable. Solvent peaks are cut off the same way.
- For vector output, give `out` a `.pdf` or `.svg` name.

## Files

| File | Purpose |
|---|---|
| `nmr_assigned_figure.py` | The script |
| `requirements.txt` | Python packages |
| `example_GmMA_1H_NMR.png` | Example figure (glycerol monomethacrylate in CD₃OD) |
| `example_proposal.png` | Example proposal figure, with peak numbers |
| `CITATION.cff` | How to cite this software |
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

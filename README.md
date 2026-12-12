# nmr-assigned-figures

Publication-ready ¹H NMR figures with lettered proton assignments, from
spectra exported from MestReNova as NMR CSV files.

**Web app:** [https://kh6chrhpgit4vd6jqpzvcf.streamlit.app/](https://kh6chrhpgit4vd6jqpzvcf.streamlit.app/)

You give the script the spectrum, the structure and the solvent. It works out
the proton environments, estimates their shifts, picks and integrates the peaks,
**proposes which letter goes on which peak**, shows you the proposal, and lets
you accept it or fix it with a short command such as `c=4`. Shift estimates come
from the free [nmrdb.org](https://www.nmrdb.org) 1H predictor by default; you
can instead use simple built-in rules (fully offline) or predicted shifts you
supply (e.g. from MestReNova). The figure is drawn with the structure on
top (protons lettered) and the matching letters on the peaks.

![Example: GmMA in CD3OD](example_GmMA_1H_NMR.png)

## Web page (no coding needed)

`app.py` puts the same script behind a point-and-click web page, for lab
members who don't use Python. It runs on Streamlit Community Cloud from this
repository, so users only need the link. On the page you:

1. **Upload the spectrum**: a Bruker experiment folder as it comes from the
   spectrometer (click *Browse files* and choose the folder), the same folder
   zipped, or a MestReNova NMR CSV file. From a Bruker folder the page reads
   the processed spectrum (`pdata/1`) and warns if the solvent you pick differs
   from the one the spectrometer recorded.
2. **Give the structure**: paste a SMILES or upload a `.mol` file, and pick the
   solvent.
3. **Choose the shift source**: nmrdb.org (default, quickest), a PROSPRE
   prediction file (the page shows the SMILES and settings to use at
   [prospre.ca](https://prospre.ca) and reads the CSV it gives you), the
   built-in rules, or your own shifts.
4. **Check the proposed letters**, fix any with the same short commands, and
   download the figure and the saved assignments.

To run the page on your own computer instead:

```bash
python -m pip install -r requirements.txt
streamlit run app.py
```

If you use PROSPRE predictions in published work, please cite: Z. Sajed
*et al.*, *Metabolites* **2024**, 14, 290 (doi:10.3390/metabo14050290).

## Requirements

- Python 3.8 or later
- numpy, pandas, SciPy (1.9 or later), matplotlib, Pillow, RDKit
- For the web page only: Streamlit (1.60 or later) and nmrglue (0.10 or later)
- Internet access the first time you run a structure, for the default nmrdb.org
  shift prediction (the answer is saved, and without internet the script falls
  back to its built-in rules; see [Shift estimates](#shift-estimates))

```bash
python -m pip install -r requirements.txt
```

In Jupyter, run `%pip install numpy pandas scipy matplotlib pillow rdkit` in a
cell and restart the kernel. On Anaconda, if pip fails for RDKit, use
`%conda install -c conda-forge rdkit`.

## Quick start

1. **Process in MestReNova**: phase, baseline-correct and reference the
   spectrum.
2. **Export the spectrum**: *File ▸ Save As…* and set *Save as type* to
   **NMR CSV File (\*.csv \*.txt)**. You get two columns: ppm and intensity.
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
Shift estimates from: built-in rules.

Proton environments
  letter  protons                 nH   est. ppm  ->  peak     expected splitting
  a       CH2 (one of =CH2)        1     6.10   ->  #1       s (no neighbour H)
  b       CH2 (one of =CH2)        1     5.60   ->  #2       s (no neighbour H)
  c       CH2                      2     4.20   ->  #4       d (1 neighbour H); its two H may differ
  d       CH                       1     4.05   ->  #5       quint (4 neighbour H), or tt if the sets differ
  e       CH2                      2     3.60   ->  #7       d (1 neighbour H); its two H may differ
  f       CH3                      3     1.80   ->  #9       s (no neighbour H)

Peaks
  peak   ppm    range          H (from integral)   label     splitting
  #1     6.14    6.24-6.07          1.03          a                s
  #2     5.63    5.73-5.52          1.08          b                s
  #3     4.83    5.00-4.71                        HDO (solvent)
  #4     4.18    4.33-4.03          1.94          c                m (8 lines)
  #5     3.88    4.03-3.80          0.90          d                quint, J 8.8 Hz
  #6     3.72    3.80-3.67          0.50                           m (6 lines)
  #7     3.59    3.67-3.45          1.86          e                d, J 7.2 Hz
  #8     3.31    3.33-3.29                        CD3OD (solvent)
  #9     1.95    2.09-1.81          3.16          f                s
  #10    1.24    1.28-1.19          0.11                           t, J 11.9 Hz

Overall assignment score: 90 (Good fit), set by the weakest part: letter d

Signals (whole spectrum): score 94 (Good fit). 6 proton environments expected from the structure, 8 sample peaks found; 6 of 6 environments have a peak to themselves.
  - Peaks #6, #10 carry no letter: an impurity, a second solvent or water, or an environment the structure doesn't show?

Scores (0-100; 100 = exactly at the estimated shift, integral and splitting)
  75-100 Good fit: within about 0.2 ppm of the estimate, integral within about 20%, splitting as expected
  50-74  Check: 0.2 to 0.3 ppm off, integral 20 to 33% off, or one line short or one too many
   0-49  Mismatch: more than 0.3 ppm off, integral off by more than a third, or a clearly different pattern
  letter  shift  integral  splitting  overall             closest rival
  a          99        99        100       99 (Good fit)   b, 28 points behind
  b          99        95        100       98 (Good fit)   a, 28 points behind
  c         100        99        100      100 (Good fit)   e, 31 points behind
  d          79        91        100       90 (Good fit)   c, 39.5 points behind
  e         100        96        100       98 (Good fit)   c, 31 points behind
  f          84        98        100       94 (Good fit)   e, 62.5 points behind
```

(This example was run with `shifts="rules"`. With the default nmrdb.org
prediction the first line reads `Shift estimates from: nmrdb.org prediction.`
and the `est. ppm` values differ a little; the assignment is the same.)

- **Letters** go a, b, c … from high to low estimated shift. Protons that are
  equivalent by symmetry share a letter. The two protons of a terminal `=CH₂`
  get a letter each.
- **"H (from integral)"** is each peak's integral in protons. Compare it with
  `nH` to check an assignment at a glance.
- **"expected splitting"** and **"splitting"** compare the pattern each letter
  should show (n+1 rule) with the pattern read from its peak. J values use the
  `mhz` setting.
- **Signals** check the whole spectrum (environments against peaks), and
  **Scores** rate each letter on shift, integral and splitting; see
  [How the proposal is made](#how-the-proposal-is-made-and-its-limits).
- **Solvent and water peaks** are found and labelled in grey automatically,
  from the values in Table 1 of G. R. Fulmer *et al.*, *Organometallics* 2010,
  **29**, 2176–2179:

  | Solvent (`solvent=`) | Residual peak(s), ppm | Water, ppm | Marked as water if its top is at |
  |---|---|---|---|
  | `CD3OD` | 3.31 | 4.87 | 4.70–5.00 |
  | `DMSO` (DMSO-d₆) | 2.50 | 3.33 | 3.28–3.38 |
  | `CDCl3` | 7.26 | 1.56 | 1.50–1.62 |
  | `D2O` | 4.79 (HDO) | – | – |
  | `Acetone-d6` | 2.05 | 2.84 | 2.78–2.90 |
  | `CD3CN` | 1.94 | 2.13 | 2.08–2.18 |
  | `C6D6` | 7.16 | 0.40 | 0.34–0.46 |
  | `CD2Cl2` | 5.32 | 1.52 | 1.46–1.58 |
  | `THF-d8` | 3.58, 1.72 | 2.46 | 2.40–2.52 |
  | `Toluene-d8` | 2.08, 6.97, 7.01, 7.09 | 0.43 | 0.37–0.49 |

  The spectrum is first re-referenced to the first residual peak listed. Water
  moves with temperature, the amount of water and what is dissolved, so its
  window is wider than the residual's; if your water peak sits outside it, label
  it yourself. In D₂O, where the only residual is that water peak, the script
  keeps the file's own reference (usually set to DSS or TSP when the spectrum
  was processed) and moves it only when the water peak is more than 0.25 ppm
  from 4.79, which means the reference itself is off. In a benchmark on 73 BMRB
  spectra in D₂O, forcing water to 4.79 moved half of them by more than
  0.03 ppm and lowered the share of letters placed right from 78% to 65%.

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
| `csv` | MestReNova NMR CSV export | `"20240815_TC29_H_MeOD.1.fid.csv"` |
| `structure` | SMILES, or a `.mol` file saved from MestReNova or ChemDraw | `"C=C(C)C(=O)OCC(O)CO"` |
| `name` | Caption under the structure | `"GmMA (...)"` |
| `solvent` | `CD3OD`, `DMSO`, `CDCl3`, `D2O`, `Acetone-d6`, `CD3CN`, `C6D6`, `CD2Cl2`, `THF-d8` or `Toluene-d8` (sets the referencing and the grey solvent labels) | `"CD3OD"` |
| `out` | Output file (`.png`, `.pdf` or `.svg`) | `"GmMA_1H_NMR_assigned.png"` |
| `xlim` | Plotted ppm range, high first; `None` = fitted to the labelled peaks | `None` or `(6.5, 1.0)` |
| `min_peak` | Ignore peaks smaller than this fraction of the largest | `0.02` |
| `label_exchangeable` | Also letter OH / NH protons | `False` |
| `shifts` | Where the shift estimates come from: `"nmrdb"`, `"rules"`, or a CSV file of your own predicted shifts (next section) | `"nmrdb"` |
| `mhz` | Spectrometer frequency, used only to give coupling constants (J) in Hz | `500` |
| `splitting` | Also read each peak's splitting pattern and use the n+1 rule as a cross-check (see below) | `True` |

## Shift estimates

The letters are ordered, and first matched to peaks, by **estimated** shifts.
Three sources are available through one setting; everything else works the same.

| `shifts=` | Source | Needs | Typical use |
|---|---|---|---|
| `"nmrdb"` (**default**) | Free nmrdb.org 1H predictor (cheminfo / Zakodium) | Internet the first time per structure | Standard choice |
| `"rules"` | Additivity rules in this script | Nothing | Fully offline, or confidential structures |
| `"my_shifts.csv"` | Shifts you predicted elsewhere (MestReNova, ChemDraw, PROSPRE, ...) | A CSV you fill in | Your preferred predictor |

The printout always says which source was actually used,
e.g. `Shift estimates from: nmrdb.org prediction.` If it says `built-in rules`
although you asked for `nmrdb`, the line above it explains why.

Whatever the source, **check the proposal**: predictors are trained on small
molecules in typical solvents, and a sample can contain things the structure
doesn't (solvents, side products).

### `shifts="nmrdb"` (default)

The script sends the structure (only the structure, as a SMILES; never your
spectrum) to the nmrdb.org prediction service
(`https://nmr-prediction.service.zakodium.com/v1/predict/proton`, the JSON
version of the predictor that [app.nmrium.com/predict](https://app.nmrium.com/predict)
shows in the browser), reads back a predicted shift for
each proton and matches each predicted proton to the same atom in your
structure. The answer is saved next to the CSV as `<csv name>.nmrdb.json` and
reused on later runs of the same structure, so it works offline after the first
run. Delete that file to ask again.

If the service can't be reached (no internet, a firewall or proxy), or its
answer can't be used, the script says why and **falls back to the built-in
rules**, so you still get a proposal. An answer that couldn't be used is kept as
`<csv name>.nmrdb.failed.json` for troubleshooting.

Don't use this option for structures you must keep confidential: set
`shifts="rules"`, or use a CSV from software that runs on your own computer.

If you use nmrdb.org predictions in published work, please cite the service:
D. Banfi, L. Patiny, *Chimia* **2008**, 62, 280–281, and the 1H prediction
method behind it: Y. Binev, M. M. Marques, J. Aires-de-Sousa, *J. Chem. Inf.
Model.* **2007**, 47, 2089–2097.

### `shifts="my_shifts.csv"`

1. Set `shifts="my_shifts.csv"` (any name) and run the script once. If the file
   doesn't exist yet, the script writes it for you, with one row per
   proton-bearing atom, plus `my_shifts.png`, a drawing of the structure with
   every atom numbered:

   ```text
   atom,element,H,ppm,note
   1,C,3,2.1,
   3,C,2,4.94,
   7,C,2,2.4,
   ...
   ```

   The `ppm` column starts out filled with the built-in estimates.
2. Replace the `ppm` values with your predicted shifts. Use the atom numbers in
   the picture (atom 1 is the first atom of your SMILES or `.mol` file). A
   terminal `=CH2` has two rows, one per proton. Rows you leave alone, or blank,
   fall back to the built-in rules.
3. Run again. The table shows `Shift estimates from: my_shifts.csv`.

**From MestReNova:** load the structure from the same `.mol` file you give the
script, run the 1H prediction, and copy the predicted shift of each atom into
the CSV. MestReNova normally numbers atoms in the order of the `.mol` file, but
compare its numbering with the numbered picture before copying. A minimal file
with just two columns, `atom,ppm`, also works; several rows for one atom are
read as its separate protons.

### Getting the SMILES or MOL file

- **PubChem**: search the compound; the SMILES is under *Names and
  Identifiers*.
- **ChemDraw**: select the structure, then *Edit ▸ Copy As ▸ SMILES*.
- **MestReNova**: select the structure and save it as an MDL Molfile (`.mol`),
  then set `structure="GmMA.mol"`. If your version offers *Copy Special ▸
  SMILES*, that works too.

## How the proposal is made (and its limits)

- **What RDKit does**: reads the structure, finds symmetry-equivalent atoms
  (so equivalent protons share a letter) and draws the molecule. RDKit does
  not predict shifts or assign peaks.
- **Shift estimates** come from the source set by `shifts`: by default the
  nmrdb.org predictor. Its predictions can still be off by a few tenths of a
  ppm (for ECT in DMSO, both CH₃ groups came out 0.2–0.35 ppm low), so the
  matching also uses peak order and integrals. The fallback, `"rules"`, is a
  set of simple additivity rules written for this script (base values for CH₃,
  CH₂ and CH plus increments for neighbouring O, N, S, halogens, C=O, C=C, CN
  and aromatic rings); it is rougher, but enough to put the environments in the
  right order for most small molecules.
- **Peaks** are found as stretches of signal above the baseline, split at deep
  valleys, so separate multiplets stay separate and the lines of one multiplet
  stay together. A multiplet that runs into the solvent residual or the water
  peak is split off from it.
- **Matching** chooses, for each letter, the peak (or two neighbouring peaks,
  for a CH₂ whose two protons are split apart) that best fits both the
  estimated shift and the proton count. It is solved as one optimisation over
  all letters (SciPy `milp`), so the letters are placed together rather than
  one at a time. Two or three letters may share one peak when their signals
  overlap: the peak's integral is then compared with their protons added
  together, and each extra letter on the peak adds a small cost (`SHARE_COST`),
  so a peak is shared only when the integral and the estimates both point that
  way. Otherwise no peak is used twice.
- **Splitting** (on by default; `splitting=False` turns it off) is the third
  clue. The script counts the resolved lines in each peak and names the
  pattern (s, d, t, q, quint, sext, sept, dd, dt, td, ddd, or m). From the
  structure it works out how each letter should split by the n+1 rule: the
  protons on neighbouring atoms (three bonds away) split it into n+1 lines if
  they all couple equally, and up to (n₁+1)(n₂+1)… lines if they don't.
  Equivalent protons don't split each other; OH and NH protons count only where
  they don't exchange (OH in DMSO, NH in DMSO or CDCl₃); small couplings (the
  two H of a =CH₂, allylic) can add lines but aren't required; and the two H of
  a CH₂ next to a stereocentre may differ. A peak whose line count doesn't fit
  adds a small penalty to that pairing, enough to settle a close call between
  two letters but not to overrule a clear shift and integral match. Peaks that
  hold two letters aren't checked, because the patterns overlap.
- **Signals** are checked for the spectrum as a whole, printed after the
  tables: the number of proton environments in the structure, the number of
  sample peaks, and how many environments have a peak to themselves. It lists
  any letter with no peak, any peak that carries two letters (fine if they
  overlap, otherwise one environment is missing its peak), any letter spread
  over two peaks, and any peak without a letter. It also gets a score from 0
  to 100, in the same colour bands as the letters (below): each environment
  earns full credit for a peak to itself, half credit when it shares a peak
  with another letter and none when it has no peak, and the average is scaled
  by the share of the sample's integral that carries a letter. 100 means every
  environment has its own peak and every sample peak has a letter. In tests on
  the five spectra below, every correct assignment scored 88 to 100, and still
  79 or more with an unlettered impurity of up to 10% of the integral; 85 of 86
  broken ones (a letter missing, a letter on the wrong peak, the wrong
  structure, or an impurity of 50%) scored under 75.
- **Overall assignment score** is the weakest part of the assignment: the
  lowest of the signals score and every letter's overall score, with what sets
  it. It is the lowest rather than the average so that one poor letter is
  never hidden by good ones. It is printed first, drawn at the top of the
  score chart, and shown on the web page right under the spectrum preview.
- **Scores** for the other three clues follow (and are drawn as
  `<out>_scores.png`, with the signal check at the top; on the web page as a
  chart): *Shift*, *Integral* and *Splitting*, each from 0 to 100, with an
  overall score (their average) and each letter's closest rival for its peak.
  100 means the peak sits exactly at the estimated shift, its integral exactly
  matches the letter's proton count, and its number of lines is exactly what
  the n+1 rule predicts. The bars are coloured by band:

  | Score | Band | Colour | What it usually means |
  |---|---|---|---|
  | 75–100 | Good fit | blue | within about 0.2 ppm of the estimate, integral within about 20%, splitting as expected |
  | 50–74 | Check | yellow | 0.2 to 0.3 ppm off, integral 20 to 33% off, or one line short or one too many |
  | 0–49 | Mismatch | red | more than 0.3 ppm off, integral off by more than a third, or a clearly different pattern |

  The bands were set by scoring every correct letter-peak pair, and every
  deliberately wrong one (each letter put on another letter's peak), in five
  test spectra (the GmMA spectrum here and four synthetic ones, with
  rule-based shifts). 18 of 19 correct pairs scored 75 or more overall; the
  other sat on a peak the program had cut in two, so its low score was a real
  warning. 50 of 62 wrong pairs scored under 50, 9 fell in the check band and
  3 scored 75 or more; those 3 were vinyl protons with almost the same shift,
  which the close-call comparison below is there to catch.

  Each letter's **Overall** bar, and the band after it, is coloured by a
  stricter rule that also asks whether another letter could just as well sit
  on its peak:

  | Letter band | Colour | Rule |
  |---|---|---|
  | Good fit | blue | scores 50 or more, has its peak to itself, and leads its closest rival by 20 points or more (`SURE`) |
  | Check | yellow | scores 50 or more, but shares its peak or another letter fits nearly as well |
  | Mismatch | red | scores under 50 |

  The overall assignment is blue only when every letter is blue, and red when
  any letter or the signal check is red. This rule comes from a benchmark on
  135 BMRB metabolomics spectra with nmrdb.org shifts, tuned on half of them
  and checked on the other half (69 spectra, 309 letters). A score of 75 or
  more alone was right for only 74 to 83% of letters, because two letters with
  similar shifts both score well wherever they go; the lead over the closest
  rival is what separates right from wrong. On the held-out half, 92% of blue
  letters were right (127 letters), against 74% of yellow ones, and 14 of 15
  spectra with every letter blue had every letter right. Red means a poor fit
  rather than a certain mistake: since overlapping signals can share a peak,
  few letters are red, and 6 of the 15 red letters on the held-out half were
  right.

  Where two letters could swap peaks and
  lose less than 10 points on average, the script shows them side by side as a
  close call, and it writes a *Check:* line for any letter whose peak doesn't
  show the expected splitting. The web page also lets you compare any two
  letters on any peak. The four clues are the standard ones for reading a ¹H spectrum:
  the number of signals (one per set of chemically different protons), the
  chemical shift, the integral (proportional to the number of protons) and the
  splitting (n+1 lines for n neighbouring protons); see D. L. Pavia,
  G. M. Lampman, G. S. Kriz and J. R. Vyvyan, *Introduction to Spectroscopy*,
  5th ed., Cengage Learning, Stamford, CT, 2015, chapters 5 and 7.

Always check the proposal. It works best for small, clean monomers. The
splitting check reads first-order patterns; second-order (roofed or
strongly coupled) multiplets and broad lines are read as `m` or with fewer
lines, which costs little. It will need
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
| `app.py` | The point-and-click web page (Streamlit) |
| `bruker_zip.py` | Reads a Bruker experiment folder or zip for the web page |
| `prospre_csv.py` | Reads a PROSPRE prediction file for the web page |
| `static/before.png`, `after.png` | Before-and-after pictures shown at the top of the web page (`static/before.png` is a MestReNova export) |
| `.streamlit/config.toml` | Lets the web page serve `static/before.png` at full size |
| `explainer.mp4` | One-minute overview video shown on the web page |
| `requirements.txt` | Python packages |
| `example_GmMA_1H_NMR.png` | Example figure (glycerol monomethacrylate in CD₃OD) |
| `example_proposal.png` | Example proposal figure, with peak numbers |
| `CITATION.cff` | How to cite this software |
| `LICENSE` | CC0 1.0 Universal public domain dedication |

Files the script writes next to your spectrum (not part of the repository):

| File | What it is |
|---|---|
| `<csv name>.assignments.json` | Your accepted assignments, offered again on the next run |
| `<csv name>.nmrdb.json` | Saved nmrdb.org prediction (with `shifts="nmrdb"`) |
| `<csv name>.nmrdb.failed.json` | An nmrdb.org answer that couldn't be used, for troubleshooting |
| `my_shifts.csv`, `my_shifts.png` | Shift template and numbered structure (with `shifts="my_shifts.csv"`) |
| `<out>_proposal.png` | The proposal figure with red peak numbers |

Saved assignments remember which `shifts` source they were made with, because
the letters follow the shift estimates. If you change `shifts`, the old
answers aren't offered; delete the `.assignments.json` file to start over.

## Citing

If you publish a figure made with this tool, please cite it:

T. J. Corrigan, *nmr-assigned-figures*, version 1.2.0 (2026), Zenodo,
[doi:10.5281/zenodo.25124255](https://doi.org/10.5281/zenodo.25124255).

GitHub's **Cite this repository** button gives the same citation from
`CITATION.cff`.

## License

[![CC0](https://licensebuttons.net/p/zero/1.0/88x31.png)](https://creativecommons.org/publicdomain/zero/1.0/)

To the extent possible under law, the author has waived all copyright and
related or neighboring rights to this work and dedicated it to the public
domain under [CC0 1.0 Universal](https://creativecommons.org/publicdomain/zero/1.0/).
See [LICENSE](LICENSE). You may copy, modify and use it for any purpose,
without asking permission; a citation is appreciated but not required.

## Acknowledgements

The lettering scheme for glycerol monomethacrylate follows Ratcliffe, Ryan &
Armes, *Macromolecules* **2013**, 46, 769–777. Structures are handled and drawn
with [RDKit](https://www.rdkit.org). The optional online predictions come from
[nmrdb.org](https://www.nmrdb.org) (cheminfo / Zakodium).

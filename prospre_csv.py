"""Read the CSV that the PROSPRE web page (prospre.ca) lets you download, and turn it
into {atom index in your structure: [ppm of each proton]}, the form the figure script uses.

PROSPRE numbers the atoms of the SMILES you paste, with hydrogens added after the
other atoms (RDKit's order). Its CSV layout isn't documented, so the reader is
tolerant: it looks for one column of atom numbers (plain numbers, or labels such
as "H12") and one column of shifts, and then tries the numberings that could be
meant (hydrogen or carbon, counted from 0 or 1). It keeps the one that fits the
structure, and refuses the file when none fits clearly.
"""
import io
import re

import pandas as pd
from rdkit import Chem

# the solvent names PROSPRE offers, for the app's solvent choices
SOLVENT = {"CD3OD": "methanol", "DMSO": "dimethyl sulfoxide", "CDCl3": "chloroform", "D2O": "water"}


def _num(v):
    m = re.search(r"\d+", str(v))
    return int(m.group()) if m else None


def _float(v):
    try:
        return float(str(v).strip())
    except ValueError:
        return None


def read_rows(data):
    """[(atom number, ppm)] from the CSV bytes."""
    text = data.decode("utf-8-sig", errors="replace")
    df = pd.read_csv(io.StringIO(text), sep=None, engine="python", dtype=str)
    if df.shape[1] < 2:
        raise ValueError("the file needs at least two columns (atom and shift)")
    names = {c: str(c).strip().lower() for c in df.columns}
    shift_col = next((c for c, n in names.items() if any(k in n for k in ("shift", "ppm", "delta", "δ"))), None)
    has_num = lambda c: df[c].dropna().map(lambda v: _num(v) is not None).all()
    atom_col = next((c for c, n in names.items() if any(k in n for k in ("atom", "hydrogen", "index", "label", "no"))
                     and c != shift_col and has_num(c)), None)
    if shift_col is None:       # the column whose values all look like 1H shifts
        for c in df.columns:
            vals = [_float(v) for v in df[c].dropna()]
            if vals and all(v is not None and -1 < v < 16 for v in vals) and any(v != int(v) for v in vals):
                shift_col = c
                break
    if atom_col is None:        # the first column with a number in every row
        atom_col = next((c for c in df.columns if c != shift_col and has_num(c)), None)
    if shift_col is None or atom_col is None:
        raise ValueError("couldn't tell which columns hold the atom numbers and the shifts")
    rows = []
    for a, s in zip(df[atom_col], df[shift_col]):
        a, s = _num(a), _float(s)
        if a is not None and s is not None:
            rows.append((a, s))
    if not rows:
        raise ValueError("no rows with an atom number and a shift")
    return rows


def _interpret(rows, molH, heavy_n, on_h, base):
    """{heavy atom index: [ppm]} for one reading of the numbers, and how well it fits."""
    per, bad = {}, 0
    for a, s in rows:
        i = a - base
        if not 0 <= i < molH.GetNumAtoms():
            bad += 1
            continue
        at = molH.GetAtomWithIdx(i)
        if on_h:
            if at.GetAtomicNum() != 1:
                bad += 1
                continue
            at = at.GetNeighbors()[0]
        elif at.GetAtomicNum() == 1 or at.GetTotalNumHs(includeNeighbors=True) == 0:
            bad += 1
            continue
        per.setdefault(at.GetIdx(), []).append(s)
    too_many = sum(max(0, len(v) - molH.GetAtomWithIdx(k).GetTotalNumHs(includeNeighbors=True))
                   for k, v in per.items())
    # atoms that are the same by symmetry should get the same shift
    ranks = list(Chem.CanonicalRankAtoms(Chem.RemoveHs(molH), breakTies=False))
    by_rank = {}
    for k, v in per.items():
        if k < heavy_n:
            by_rank.setdefault(ranks[k], []).append(sum(v) / len(v))
    spread = sum(max(v) - min(v) for v in by_rank.values() if len(v) > 1)
    return per, (bad + too_many) / len(rows), spread


def shifts_for(data, prospre_smiles, mol):
    """Map a PROSPRE CSV onto mol. prospre_smiles is exactly what was pasted into PROSPRE."""
    rows = read_rows(data)
    ref = Chem.MolFromSmiles(prospre_smiles)
    if ref is None:
        raise ValueError("the SMILES given to PROSPRE couldn't be read")
    refH = Chem.AddHs(ref)
    tries = []
    for on_h in (True, False):
        for base in (1, 0):
            per, misfit, spread = _interpret(rows, refH, ref.GetNumAtoms(), on_h, base)
            tries.append((misfit, spread, on_h, base, per))
    tries.sort(key=lambda t: (t[0], t[1]))
    best = tries[0]
    if best[0] > 0.05:
        raise ValueError("its atom numbers don't fit this structure. Paste exactly the SMILES "
                         "shown here into PROSPRE and download its CSV again")
    rival = tries[1]
    if rival[0] <= best[0] and rival[1] <= best[1] + 0.05 and rival[4] != best[4]:
        raise ValueError("its atom numbers could be read more than one way, so the shifts "
                         "can't be matched to atoms safely")
    match = mol.GetSubstructMatch(ref)
    if len(match) != ref.GetNumAtoms():
        raise ValueError("the structure given to PROSPRE isn't the one on this page")
    return {match[k]: v for k, v in best[4].items() if k < len(match)}

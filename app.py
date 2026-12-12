"""
Point-and-click version of nmr_assigned_figure.py.

Run on your own computer:   streamlit run app.py
Everything the figure needs comes from nmr_assigned_figure.py, unchanged, so
the command-line script and this page always give the same result.
"""
import contextlib
import hashlib
import io
import json
import tempfile
import threading
from pathlib import Path

import pandas as pd
import streamlit as st
from rdkit import Chem

import importlib

import bruker_zip
import prospre_csv
import nmr_assigned_figure as core

# A running page keeps the helper modules it first imported, even after an update brings new
# versions of them. Reload each once per server process, and again whenever its file changes,
# so app.py never calls an old copy.
for _mod in (bruker_zip, prospre_csv, core):
    _mtime = Path(_mod.__file__).stat().st_mtime
    if getattr(_mod, "_loaded_mtime", None) != _mtime:
        _mod = importlib.reload(_mod)
        _mod._loaded_mtime = _mtime

st.set_page_config(page_title="Assigned 1H NMR figure", layout="wide")
DRAW_LOCK = threading.Lock()        # the figure width is a setting shared by everyone using the page


# ----------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------
def workdir():
    """A private scratch folder for this browser tab (deleted when the server restarts)."""
    if "dir" not in st.session_state:
        st.session_state.dir = tempfile.mkdtemp(prefix="nmr_")
    return Path(st.session_state.dir)


def quiet(fn, *a, **k):
    """Run one of the script's functions and keep what it prints, to show on the page."""
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        out = fn(*a, **k)
    return out, buf.getvalue().strip()


@st.cache_data(show_spinner=False, max_entries=500)
def nmrdb_prediction(structure_key, molblock):
    """nmrdb.org prediction, asked once per structure and remembered for everyone using the page."""
    d = Path(tempfile.mkdtemp(prefix="nmrdb_"))
    mol = Chem.MolFromMolBlock(molblock)
    (pred, src), msg = quiet(core.predicted_shifts, mol, dict(csv=str(d / "x.csv"), shifts="nmrdb"))
    if src.startswith("built-in"):
        raise RuntimeError(msg or "nmrdb.org gave no usable answer")
    return pred, src


def parse_peaks(text, numbers):
    text = str(text or "").replace(" ", "").replace("#", "")
    if not text or text == "-":
        return [], None
    try:
        ns = [int(v) for v in text.split(",") if v]
    except ValueError:
        return [], f"'{text}' is not a peak number"
    bad = [n for n in ns if n not in numbers]
    return ([], f"there is no peak #{bad[0]}") if bad else (ns, None)


def draw(cfg, x, y, mol, envs, peaks, assign, labels, legend, out, numbers=False, one_column=False):
    with DRAW_LOCK:
        core.FIG_W = 3.5 if one_column else 7.2
        return core.draw_figure(cfg, x, y, mol, envs, peaks, assign, labels, legend, str(out),
                                show_numbers=numbers)


# ----------------------------------------------------------------------------
# step 1: inputs
# ----------------------------------------------------------------------------
st.title("Assigned ¹H NMR figure")
_here = Path(__file__).parent
if (_here / "static" / "before.png").exists() and (_here / "after.png").exists():
    # static/before.png is a MestReNova PDF export drawn at about 2600 px wide; it is served
    # as a static file so Streamlit doesn't shrink it, and the column widths follow the
    # two pictures' shapes so they stand at about the same height
    _c1, _c2, _c3, _ = st.columns([14, 1.2, 10, 2], vertical_alignment="center")
    _head = "<div style='text-align:center;font-weight:700;font-size:1.25rem;color:{}'>{}</div>"
    _c1.markdown(_head.format("#555", "MestReNova export"), unsafe_allow_html=True)
    _c1.markdown("<img src='app/static/before.png' alt='MestReNova export of the GmMA spectrum' "
                 "style='width:100%;height:auto'>", unsafe_allow_html=True)
    _c2.markdown("<div style='text-align:center'><svg width='56' height='40' viewBox='0 0 56 40'>"
                 "<path d='M4 20H40' stroke='#1F4E9C' stroke-width='8' stroke-linecap='round'/>"
                 "<path d='M34 6L52 20L34 34Z' fill='#1F4E9C'/></svg></div>", unsafe_allow_html=True)
    _c3.markdown(_head.format("#1F4E9C", "nmr-assigned-figures"), unsafe_allow_html=True)
    _c3.image(str(_here / "after.png"), width="stretch")
st.caption("Drop in your Bruker folder or MestReNova file, give the structure, check the proposed letters, "
           "then download a publication-ready figure. Nothing is kept after you close the page.")
if (_here / "explainer.mp4").exists():
    with st.expander("Watch the one-minute overview", expanded=False):
        st.video(str(_here / "explainer.mp4"))

with st.sidebar:
    st.header("1. Your sample")
    spec_kind = st.radio("Spectrum", ["Bruker folder", "One file (.zip, .csv, .txt)"], horizontal=True,
                         help="Bruker folder: the data folder just as the instrument delivers it. "
                              "One file: that folder zipped, or a MestReNova NMR CSV file.")
    if spec_kind == "Bruker folder":
        spec_file = st.file_uploader("Your Bruker data folder, as it came from the instrument",
                                     accept_multiple_files="directory",
                                     help="Click Browse files and pick the sample's folder (the one "
                                          "holding the numbered experiment folder, or that numbered "
                                          "folder itself). The spectrometer's own phasing and baseline "
                                          "are used.")
        st.caption("Click **Browse files** and choose the folder.")
    else:
        spec_file = st.file_uploader("Zipped Bruker folder, or a MestReNova NMR CSV file",
                                     type=["zip", "csv", "txt", "tsv"],
                                     help="MestReNova: File ▸ Save As…, with Save as type set to NMR CSV File (*.csv *.txt).")
    solvent = st.selectbox("NMR solvent", list(core.SOLVENTS), index=0,
                           format_func=lambda k: core.SOLVENTS[k]["name"],
                           help="Sets the residual peak used to reference the spectrum and the solvent "
                                "and water peaks marked in grey.")
    how = st.radio("Structure", ["Paste a SMILES", "Upload a .mol file"], horizontal=True)
    smiles, mol_file = "", None
    if how == "Paste a SMILES":
        smiles = st.text_input("SMILES", placeholder="e.g. C=C(C)C(=O)OCC(O)CO",
                               help="PubChem shows it under Names and Identifiers; in ChemDraw use "
                                    "Edit ▸ Copy As ▸ SMILES.")
    else:
        mol_file = st.file_uploader("Structure (.mol), saved from MestReNova or ChemDraw", type=["mol", "sdf"])
    name = st.text_input("Caption under the structure", placeholder="e.g. GmMA (2,3-dihydroxypropyl methacrylate)")

    with st.expander("More options"):
        source = st.radio("Shift estimates from",
                          ["nmrdb.org (recommended)", "PROSPRE (upload its CSV)", "Built-in rules (offline)",
                           "My own shifts (CSV)"],
                          help="nmrdb.org receives only the structure, never your spectrum. PROSPRE is "
                               "often more accurate but runs on its own web page, so you download its "
                               "CSV and upload it here. Use the built-in rules for structures you must "
                               "keep confidential.")
        shift_csv = prospre_file = None
        if source.startswith("PROSPRE"):
            prospre_file = st.file_uploader("PROSPRE's CSV of predicted shifts", type=["csv", "txt"])
            st.caption("No file yet? Steps appear on the right once your spectrum and structure are in.")
        if source.startswith("My own"):
            shift_csv = st.file_uploader("Your predicted shifts (atom, ppm)", type=["csv"])
            st.caption("No file yet? Leave this empty, and a template with numbered atoms appears below.")
        auto_x = st.checkbox("Fit the ppm range to the labelled peaks", value=True)
        xr = None
        if not auto_x:
            c1, c2 = st.columns(2)
            xr = (c1.number_input("From (ppm, high)", value=6.5, step=0.5),
                  c2.number_input("To (ppm, low)", value=1.0, step=0.5))
        min_peak = st.slider("Ignore peaks smaller than this share of the largest", 0.0, 0.2, 0.02, 0.005,
                             format="%.3f")
        exch = st.checkbox("Also letter OH / NH protons", value=False)
        use_split = st.checkbox("Check splitting patterns (n+1 rule)", value=True,
                                help="Reads each peak's multiplet (s, d, t, q …) and compares it with the "
                                     "splitting each letter should show from its neighbouring protons. "
                                     "It flags mismatches and settles close calls; you still decide.")
        mhz_in = st.number_input("Spectrometer frequency (MHz), for J in Hz", min_value=40, max_value=1200,
                                 value=500, step=100,
                                 help="Read from the Bruker folder when you upload one. For a MestReNova "
                                      "file, set it here; it only changes the J values shown, not the letters.")
        one_col = st.checkbox("One journal column wide (3.5 in) instead of full page (7.2 in)")
        answers_file = st.file_uploader("Reuse answers from last time (.assignments.json)", type=["json"])

if not spec_file or not (smiles.strip() or mol_file):
    st.info("**Start in the panel on the left:** add your spectrum file, pick the solvent and give the "
            "structure. The proposed assignment appears here.")
    with st.expander("Which spectrum file to use"):
        st.markdown("**Straight from the spectrometer:** choose *Bruker folder* and pick the sample's "
                    "folder just as the instrument delivered it (or upload it zipped under *One file*). "
                    "The spectrometer's own phasing and baseline are used.\n\n"
                    "**From MestReNova:**\n\n"
                    "1. Phase, baseline-correct and reference the spectrum.\n"
                    "2. Choose *File ▸ Save As…* and set *Save as type* to **NMR CSV File (\\*.csv \\*.txt)**.\n"
                    "3. Pick *One file* on the left and upload that file.")
    st.stop()

# ----------------------------------------------------------------------------
# step 2: run the script's own steps
# ----------------------------------------------------------------------------
wd = workdir()
spec_path = wd / "spectrum.csv"
is_folder = isinstance(spec_file, list)
spec_name = (spec_file[0].name.replace("\\", "/").lstrip("/").split("/")[0] if is_folder
             else Path(spec_file.name).stem)
if is_folder:
    spec_bytes = b"".join(sorted(f.name.encode() + f.getvalue() for f in spec_file))
else:
    spec_bytes = spec_file.getvalue()
if is_folder or spec_file.name.lower().endswith(".zip"):
    try:
        bx, by, b_solvent, b_label, b_mhz = (bruker_zip.read_folder(spec_file, with_mhz=True) if is_folder
                                             else bruker_zip.read(io.BytesIO(spec_bytes), with_mhz=True))
    except Exception as err:
        what = "folder" if is_folder else "zip"
        st.error(f"Couldn't find a processed Bruker spectrum in that {what}. Use the sample's folder "
                 f"from the instrument, the one that holds 'fid' and 'pdata' inside. ({err})")
        st.stop()
    pd.DataFrame({"ppm": bx, "I": by}).to_csv(spec_path, sep="\t", header=False, index=False)
    st.caption(f"Read the processed Bruker spectrum from {b_label}.")
    if b_solvent and b_solvent != solvent:
        st.warning(f"The spectrometer recorded the solvent as {b_solvent}, but {solvent} is picked "
                   "on the left. Change it there if that's a mistake.")
else:
    spec_path.write_bytes(spec_bytes)
    b_mhz = None
mhz = round(b_mhz) if b_mhz else mhz_in
if mol_file:
    struct_path = wd / "structure.mol"
    struct_path.write_bytes(mol_file.getvalue())
    structure = str(struct_path)
else:
    structure = smiles.strip()

mode = ("nmrdb" if source.startswith("nmrdb") else "prospre" if source.startswith("PROSPRE")
        else "rules" if source.startswith("Built") else "my_shifts.csv")
cfg = dict(csv=str(spec_path), structure=structure, name=name.strip(), solvent=solvent,
           xlim=xr, min_peak=min_peak, label_exchangeable=exch, shifts=mode, mhz=mhz, splitting=use_split)

try:
    (x, y), ref_msg = quiet(core.load_spectrum, str(spec_path), solvent)
except Exception as err:
    st.error(f"Couldn't read the spectrum file. It should have two columns, ppm and intensity. ({err})")
    st.stop()
if len(x) < 100:
    st.error("Couldn't read the spectrum file. It should have two columns, ppm and intensity, as "
             "MestReNova writes them in an NMR CSV file.")
    st.stop()
try:
    mol = core.load_structure(structure)
except Exception:
    st.error("Couldn't read the structure. Check the SMILES (or the .mol file) and try again.")
    st.stop()

notes = [ref_msg]
if ref_msg.startswith("Solvent residual not found"):
    st.warning(f"The {core.SOLVENTS[solvent]['name']} residual peak wasn't found near "
               f"{core.SOLVENTS[solvent]['ref']:.2f} ppm, so the spectrum keeps its own referencing and "
               "the solvent and water peaks may not be marked. Check that the right solvent is picked.")
if mode == "nmrdb":
    try:
        with st.spinner("Asking nmrdb.org for a ¹H prediction (only the structure is sent)…"):
            predicted, src = nmrdb_prediction(Chem.MolToSmiles(mol) + "|" + Chem.MolToMolBlock(mol),
                                              Chem.MolToMolBlock(mol))
    except Exception as err:
        predicted, src = {}, "built-in rules"
        why = str(err).split("not used:")[-1].split("Falling back")[0].split(" (")[0].strip().rstrip(".")
        st.warning(f"nmrdb.org couldn't be used this time ({why}), so the built-in rules were used "
                   "instead. Check the letters carefully, or try again later.")
elif mode == "prospre":
    prospre_smiles = smiles.strip() if smiles.strip() else Chem.MolToSmiles(mol)
    predicted, src = {}, "built-in rules"
    if prospre_file:
        try:
            predicted = prospre_csv.shifts_for(prospre_file.getvalue(), prospre_smiles, mol)
            src = "PROSPRE prediction"
        except Exception as err:
            st.warning(f"Couldn't use that PROSPRE file: {err}. Using the built-in rules for now.")
    with st.expander("How to get the PROSPRE file", expanded=not predicted):
        st.markdown(
            "1. Open [PROSPRE](https://prospre.ca) in a new tab.\n"
            "2. Paste this SMILES exactly as shown (copy it with the button at its right):")
        st.code(prospre_smiles, language=None)
        st.markdown(
            f"3. Pick **{prospre_csv.SOLVENT.get(solvent, solvent)}** as the solvent and **TMS** as the "
            "reference, then press Predict.\n"
            "4. Download the predicted shifts as a CSV and upload it under *More options* on the left.")
        if len(prospre_smiles) >= 256:
            st.warning("PROSPRE accepts SMILES shorter than 256 characters, so it may refuse this one.")
    if not prospre_file:
        st.info("Using the built-in rules until the PROSPRE file is uploaded. PROSPRE takes a few "
                "extra steps; nmrdb.org, the default, is quicker and needs no file.")
elif mode == "rules":
    predicted, src = {}, "built-in rules"
else:
    p = wd / "my_shifts.csv"
    if shift_csv:
        p.write_bytes(shift_csv.getvalue())
        (predicted, src), msg = quiet(core.predicted_shifts, mol, dict(cfg, shifts=str(p)))
        notes.append(msg)
    else:
        p.unlink(missing_ok=True)
        pic, _ = quiet(core.write_shift_template, mol, p, cfg)
        st.warning("Fill in this template with your predicted shifts (use the atom numbers in the picture), "
                   "then upload it under More options. Using the built-in rules for now.")
        c1, c2 = st.columns([1, 2])
        c1.download_button("Download the template", p.read_bytes(), "my_shifts.csv", "text/csv")
        c2.image(str(pic), width=420)
        predicted, src = {}, "built-in rules"

if src.startswith("built-in"):
    cfg["shifts"] = "rules"         # saved answers record the source actually used
envs = core.environments(mol, exch, predicted)
try:
    peaks = core.find_peaks(x, y, solvent, min_peak)
except Exception:
    peaks = []
if not peaks or not envs:
    st.error("No peaks or no protons to label were found. Check the file and the structure.")
    st.stop()
if use_split:
    core.peak_multiplets(x, y, peaks, mhz)
    core.expected_splitting(mol, envs, solvent)
proposal, scale = core.propose(envs, peaks)
numbers = {p["n"] for p in peaks}
by_n = {p["n"]: p for p in peaks}

# start a fresh set of answers whenever the inputs change
key = hashlib.sha1(spec_bytes + json.dumps([structure, solvent, min_peak, exch, mode, src, use_split],
                                           default=str).encode()).hexdigest()[:12]
if st.session_state.get("key") != key or st.session_state.get("answers_name") != getattr(answers_file, "name", None):
    assign, labels, legend = proposal, {}, {}
    if answers_file:
        saved_path = core.saved_path(cfg)
        saved_path.write_bytes(answers_file.getvalue())
        got, msg = quiet(core.load_saved, cfg, peaks, envs)
        if got:
            assign, labels, legend = got
            st.success("Loaded your saved answers.")
        else:
            st.warning(msg or "Those saved answers don't fit this spectrum; starting from the proposal.")
    st.session_state.update(key=key, answers_name=getattr(answers_file, "name", None),
                            start=(assign, labels, legend), ver=st.session_state.get("ver", 0) + 1)
assign0, labels0, legend0 = st.session_state.start
ver = st.session_state.ver

# ----------------------------------------------------------------------------
# step 3: check and correct
# ----------------------------------------------------------------------------
st.markdown(f"**Shift estimates from:** {src}  ·  " + "  ·  ".join(n for n in notes if n))
left, right = st.columns([5, 4])

with right:
    st.subheader("2. Check the letters")
    st.caption("Each letter is a set of protons in the structure. Change **Peak #** to move a letter "
               "(e.g. 4, or 3,4 if it spans two peaks; leave blank to drop it). Compare **nH** with "
               "**H from integral** in the peak table to check a match.")
    letters_df = pd.DataFrame([dict(Letter=e["letter"], Protons=e["what"], nH=e["nH"], **{"Est. ppm": e["est"]},
                                    **{"Peak #": ",".join(map(str, assign0.get(e["letter"], [])))},
                                    **({"Expected splitting": core.describe_expected(e)} if use_split else {}))
                               for e in envs])
    letters_ed = st.data_editor(letters_df, hide_index=True, width="stretch", key=f"letters{ver}",
                                disabled=["Letter", "Protons", "nH", "Est. ppm", "Expected splitting"])

    assign, problems = {}, []
    for _, r in letters_ed.iterrows():
        ns, err = parse_peaks(r["Peak #"], numbers)
        if err:
            problems.append(f"Letter {r['Letter']}: {err}")
        elif ns:
            assign[r["Letter"]] = ns
    lettered = {n: L for L, ns in assign.items() for n in ns}

    st.subheader("3. Other labels (optional)")
    st.caption(f"Solvent peaks marked automatically in {core.SOLVENTS[solvent]['name']}: "
               f"{core.solvent_peaks_text(solvent)} (Fulmer et al., *Organometallics* 2010, 29, 2176). "
               + (f"Water moves with temperature, the amount of water and what is dissolved; a peak whose top "
                  f"is at {ww[0]:.2f}–{ww[1]:.2f} ppm is marked as water, so mark it by hand if it sits "
                  f"outside that. " if (ww := core.water_window(solvent)) else "") +
               "To mark an impurity or another solvent, type a symbol such as * or ◊ next to its "
               "peak, and what it stands for. A peak that has a letter keeps the letter.")
    peaks_df = pd.DataFrame([dict(**{"Peak #": p["n"], "ppm": round(p["centre"], 2),
                                     "Range": f"{p['hi']:.2f}–{p['lo']:.2f}",
                                     "H from integral": None if p["solvent"] else round(p["area"] / scale, 2),
                                     **({"Splitting": core.describe_observed(p)} if use_split else {}),
                                     "Letter": "solvent" if p["solvent"] else "",
                                     "Your label": labels0.get(p["n"], "")}) for p in peaks])
    peaks_ed = st.data_editor(peaks_df, hide_index=True, width="stretch", key=f"peaks{ver}",
                              disabled=["Peak #", "ppm", "Range", "H from integral", "Splitting", "Letter"])
    peaks_ed["Letter"] = [("solvent" if by_n[n]["solvent"] else ",".join(
        L for L, ns in assign.items() if n in ns)) for n in peaks_ed["Peak #"]]

    labels = {}
    for _, r in peaks_ed.iterrows():
        t = str(r["Your label"] or "").strip()
        if t and int(r["Peak #"]) not in lettered:
            labels[int(r["Peak #"])] = t
    symbols = sorted(set(labels.values()))
    legend = {}
    if symbols:
        st.caption("What does each label stand for? (leave blank to keep it out of the legend)")
        for s in symbols:
            v = st.text_input(f"'{s}' means", value=legend0.get(s, ""), key=f"leg{ver}_{s}")
            if v.strip():
                legend[s] = v.strip()

    for L, ns in assign.items():
        for n in ns:
            if by_n[n]["solvent"]:
                problems.append(f"Letter {L} is on peak #{n}, which is the solvent.")
    for msg in problems:
        st.warning(msg)
    if st.button("Undo my changes (back to the proposal)"):
        st.session_state.update(start=(proposal, {}, {}), ver=ver + 1)
        st.rerun()

def score_bar(v, width=90, name=None):
    """A score as a bar coloured by band (good, check, mismatch), with the number. name picks the
    band (a letter's or the whole assignment's); without it, the score's own band."""
    v = int(round(v))
    name = name or core.band(v)
    col = core.band_named(name)
    return (f"<div style='display:flex;align-items:center;gap:6px' title='{name}'>"
            f"<div style='flex:0 0 {width}px;height:12px;background:{col}2E;border-radius:3px'>"
            f"<div style='width:{max(v, 3)}%;height:100%;background:{col};border-radius:3px'></div></div>"
            f"<span style='font-variant-numeric:tabular-nums'>{v}</span></div>")


# the scores, worked out before the preview so the overall score can sit right under it
rows = core.score_rows(envs, peaks, assign, scale)
sig = core.signal_count(envs, peaks, assign)
sig_notes = core.signal_notes(sig, envs)
sig_score = core.signal_score(sig, peaks)
total, set_by = core.assignment_score(rows, sig_score)
total_band = core.assignment_band(rows, sig_score)

with left:
    st.subheader("Preview")
    st.caption("Red numbers are the peak numbers used in the tables; they are not on the final figure.")
    prev = draw(cfg, x, y, mol, envs, peaks, assign, labels, legend, wd / "preview.png", numbers=True,
                one_column=one_col)
    st.image(prev, width="stretch")
    st.markdown(
        "<div style='display:flex;align-items:center;gap:12px;flex-wrap:wrap'>"
        "<b>Overall assignment score</b>" + score_bar(total, 160, total_band) +
        f"<b style='color:{core.band_named(total_band)}'>{total_band}</b></div>",
        unsafe_allow_html=True)
    st.caption(f"The overall score is the weakest part of the assignment, here {set_by}: the lowest of "
               "the signals score and every letter's overall score, so one poor letter is never hidden "
               "by good ones. Its colour is blue only when every letter is blue, and red when any letter or the "
               "signal check is red. The details are under Checks below.")

# ----------------------------------------------------------------------------
# checks: the number of signals for the whole spectrum, then the other three clues per letter
# ----------------------------------------------------------------------------
st.divider()
st.subheader("Checks: the four textbook clues")
st.markdown(
    "A ¹H spectrum is read with four clues. The number of signals is checked for the whole spectrum, "
    "and the other three are scored for each letter:\n"
    "- **Signals:** each set of chemically different protons gives its own peak, so the count of peaks "
    "should match the count of proton environments in the structure.\n"
    "- **Shift:** where a peak sits (ppm) shows the protons' surroundings; nearby electronegative atoms, "
    "double bonds and rings move it downfield.\n"
    "- **Integral:** the area under a peak is proportional to how many protons make it.\n"
    "- **Splitting:** a peak splits into n+1 lines when n equivalent protons sit on the neighbouring "
    "carbons (the n+1 rule).\n\n"
    "Source: Pavia, D. L.; Lampman, G. M.; Kriz, G. S.; Vyvyan, J. R. *Introduction to Spectroscopy*, "
    "5th ed.; Cengage Learning: Stamford, CT, 2015; Chapters 5 and 7.")
st.markdown("<div style='display:flex;align-items:center;gap:12px;flex-wrap:wrap'>"
            "<b>Signals (whole spectrum)</b>" + score_bar(sig_score, 120) +
            f"<b style='color:{core.band_colour(sig_score)}'>{core.band(sig_score)}</b></div>",
            unsafe_allow_html=True)
st.caption("The signals score gives each proton environment full credit for a peak to itself, half "
           "credit when it shares a peak with another letter and none when it has no peak, then scales "
           "the average by the share of the sample's integral that carries a letter. It uses the score "
           "bands below: in tests every correct assignment scored 79 or more (with up to 10% "
           "impurity), and 85 of 86 broken ones scored under 75.")
m1, m2, m3 = st.columns(3)
m1.metric("Proton environments in the structure", sig["expected"])
m2.metric("Sample peaks in the spectrum", sig["found"],
          help="Solvent peaks are left out.")
m3.metric("Environments with a peak to themselves", f"{sig['own_peak']} of {sig['expected']}")
if len(sig_notes) == 1:
    st.success("Every environment has its own peak, and every sample peak has a letter.")
else:
    st.warning("\n".join(f"- {n}" for n in sig_notes[1:]))
st.markdown("**Scores for each letter**")
st.markdown("**What the scores mean.** 100 means the peak sits exactly at the estimated shift, its "
            "integral exactly matches the letter's proton count, and its number of lines is exactly what "
            "the n+1 rule predicts. The bars change colour by band:\n" +
            "\n".join(f"- <span style='display:inline-block;width:0.9em;height:0.9em;border-radius:2px;"
                      f"background:{col};vertical-align:-0.1em'></span> **{lo}–{hi} {name}:** {what}."
                      for name, lo, hi, col, what in core.BANDS) +
            "\n\nThe **Overall** column is coloured by the letter's own band, which also asks whether "
            "another letter could just as well sit on its peak:\n" +
            "\n".join(f"- <span style='display:inline-block;width:0.9em;height:0.9em;border-radius:2px;"
                      f"background:{col};vertical-align:-0.1em'></span> **{name}:** {what}."
                      for name, col, what in core.LETTER_BANDS) +
            "\n\nThe letter bands come from a benchmark on BMRB spectra with nmrdb.org shifts: a high "
            "score alone was right only about 3 times in 4, because two letters with similar shifts both "
            "score well wherever they go; a clear lead over the closest rival is what marks a right letter.",
            unsafe_allow_html=True)
st.caption("**Shift** is how close the peak is to the estimate, "
           "**Integral** how close its integral is to the letter's protons, and **Splitting** whether its "
           "number of lines fits the n+1 rule. **Overall** is the average of the three. "
           "**Closest rival** is the letter that would fit that peak next best, and how many points the "
           "current letter is ahead of it or behind it.")


def score_table(table, score_cols, bands=None):
    """An HTML table whose score cells are bars coloured by band (good, check, mismatch), with the number.
    bands: optional {column: [band name per row]} to colour that column by a band other than the score's."""
    import html as _h
    if not table:
        return
    cols = list(table[0])
    th = "".join(f"<th style='text-align:left;padding:4px 8px;font-weight:600'>{_h.escape(str(c))}</th>"
                 for c in cols)
    body = []
    for i, row in enumerate(table):
        tds = []
        for c in cols:
            v = row[c]
            if c in score_cols:
                if v is None or (isinstance(v, float) and v != v):
                    cell = "<span style='opacity:0.6'>n/a</span>"
                else:
                    cell = score_bar(v, name=(bands or {}).get(c, [None] * len(table))[i])
            else:
                cell = _h.escape("" if v is None else str(v))
            tds.append(f"<td style='padding:4px 8px;white-space:nowrap'>{cell}</td>")
        body.append("<tr style='border-top:1px solid rgba(128,128,128,0.25)'>" + "".join(tds) + "</tr>")
    st.markdown("<div style='overflow-x:auto'><table style='border-collapse:collapse;font-size:0.9em;"
                f"width:100%'><thead><tr>{th}</tr></thead><tbody>{''.join(body)}</tbody></table></div>",
                unsafe_allow_html=True)


score_tbl = [dict(Letter=r["letter"], Peak=", ".join(f"#{n}" for n in r["peaks"]) or "none",
                              **{k: r["scores"][k] for k in core.RULES}, Overall=r["overall"],
                              **{"Closest rival": (f"{r['rival']} ({r['lead']:g} behind)" if r["rival"] and r["lead"] >= 0 else
                                                  f"{r['rival']} ({-r['lead']:g} ahead)" if r["rival"] else "")},
                              **{"Splitting seen vs expected": r["detail"]["Splitting"]})
             for r in rows]
if not use_split:
    for d in score_tbl:
        d.pop("Splitting"); d.pop("Splitting seen vs expected")
score_table(score_tbl, set(core.RULES) | {"Overall"}, bands={"Overall": [r["band"] for r in rows]})
if use_split:
    for f in core.splitting_flags(rows):
        st.warning(f)
calls = core.close_calls(envs, peaks, assign, scale)


def side_by_side(scores, n):
    by = {p["n"]: p for p in peaks}
    table = []
    for k in list(core.RULES) + ["Overall"]:
        if k == "Splitting" and not use_split:
            continue
        row = {"Clue": k}
        for L, r in scores.items():
            row[f"{L}: score"] = r["overall"] if k == "Overall" else r["scores"][k]
            row[f"{L}: why"] = "" if k == "Overall" else r["detail"][k]
        table.append(row)
    score_table(table, {c for c in table[0] if c.endswith(": score")})


if calls:
    st.markdown(f"**Close calls** (the lead is under {core.CLOSE} points, or the rival would fit "
                "better; worth a second look):")
    for c in calls:
        st.markdown(f"Peak #{c['peak']}: {core.lead_text(c)}")
        side_by_side({c["letter"]: c["mine"], c["rival"]: c["theirs"]}, c["peak"])
with st.expander("Compare any two letters on one peak"):
    sample_n = [p["n"] for p in peaks if not p["solvent"]]
    k1, k2, k3 = st.columns(3)
    cmp_n = k1.selectbox("Peak", sample_n, format_func=lambda n: f"#{n} ({by_n[n]['centre']:.2f} ppm)")
    let = [e["letter"] for e in envs]
    l1 = k2.selectbox("Letter", let, index=0)
    l2 = k3.selectbox("Against", let, index=min(1, len(let) - 1))
    side_by_side(core.compare(envs, peaks, scale, list(dict.fromkeys([l1, l2])), cmp_n), cmp_n)
with DRAW_LOCK:
    chart_png = core.draw_score_chart(rows, calls, str(wd / "scores.png"),
                                      signals=sig_notes, signal_score=sig_score,
                                      overall=(total, set_by))

# ----------------------------------------------------------------------------
# step 4: the finished figure
# ----------------------------------------------------------------------------
st.divider()
st.subheader("4. Download")
stem = (name.split("(")[0].strip() or spec_name).replace(" ", "_") + "_1H_NMR_assigned"
fig_png = draw(cfg, x, y, mol, envs, peaks, assign, labels, legend, wd / "figure.png", one_column=one_col)
c1, c2, c3, c4, c5 = st.columns(5)
c1.download_button("Figure (PNG, 400 dpi)", Path(fig_png).read_bytes(), f"{stem}.png", "image/png",
                   type="primary")
for col, ext, mime in ((c2, "pdf", "application/pdf"), (c3, "svg", "image/svg+xml")):
    f = draw(cfg, x, y, mol, envs, peaks, assign, labels, legend, wd / f"figure.{ext}", one_column=one_col)
    col.download_button(f"Figure ({ext.upper()}, vector)", Path(f).read_bytes(), f"{stem}.{ext}", mime)
core.save(cfg, peaks, assign, labels, legend)
c4.download_button("My answers (to reuse next time)", core.saved_path(cfg).read_bytes(),
                   f"{spec_name}.assignments.json", "application/json",
                   help="Upload this under More options next time, and your letters come back.")
c5.download_button("Score chart (PNG)", Path(chart_png).read_bytes(), f"{stem}_scores.png", "image/png",
                   help="The scores for each letter, for your notebook or to show a colleague.")
with st.expander("See the finished figure"):
    st.image(fig_png, width="stretch")
if mode == "nmrdb" and src.startswith("nmrdb"):
    st.caption("If you publish with nmrdb.org predictions, please cite: D. Banfi, L. Patiny, Chimia 2008, 62, "
               "280–281; and Y. Binev, M. M. Marques, J. Aires-de-Sousa, J. Chem. Inf. Model. 2007, 47, "
               "2089–2097.")
_cff = _here / "CITATION.cff"
_ver = next((ln.split(":", 1)[1].strip() for ln in (_cff.read_text().splitlines() if _cff.exists() else [])
             if ln.startswith("version:")), "")
st.caption("If you publish a figure made here, please cite this tool: T. J. Corrigan, nmr-assigned-figures"
           + (f", version {_ver}" if _ver else "") + ", Zenodo, https://doi.org/10.5281/zenodo.25124255 "
           "(code: https://github.com/corrigantrevor/nmr-assigned-figures)")

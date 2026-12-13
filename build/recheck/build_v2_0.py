"""Build ExCorr 2.0 from three blocks, every value read against the paper that prints it.

    python -I -X utf8 build_v1_2.py --out release/v2_0/_excorr_block     (the ExCorr block, rebuilt first)
    python -I -X utf8 build_v2_0.py [--out DIR]

Blocks (`source_block`):
- excorr_v1        rows of ExCorr as released, corrected by the full-text recheck (results/*.json, PROTOCOL.md)
- excorr_added     values added during that recheck (the labelled method's value of a rechecked row)
- cordata          measurements CORDATA pointed to, read against their paper (results_cordata/*.json)
- mined            values of the papers behind the Mendeley dataset (Gong, Zhang & Ma 2026, 10.17632/wm65mb6p29.2):
                   mined from the paper by Haiku, every table checked by an Opus agent (mendeley/opus/<run>/,
                   OPUS_PROTOCOL.md). Mendeley's own rows are never the source of a value.

The ExCorr block comes unchanged from build_v1_2.py (all its columns stay in `_excorr_block/`, keyed by sample_id);
this script maps it and the mined block to one lean table, adds derived columns (tools/v2_harmonize.py) and writes
the statistics, the consolidated Mendeley error list and a build stamp. No row of ExCorr is deleted.
"""
import ast
import hashlib
import html
import unicodedata
import zipfile
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import rdkit

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "tools"))
from v2_harmonize import alloy_family, compound_identity, conc_convert, medium_parse, mol_info  # noqa: E402
import coating_rows_mined  # noqa: E402  (rules for application / substrate_kind of the mined rows)
import gong_lenient  # noqa: E402  (lenient rating of the entries of the Gong collection)
import miles_writer  # noqa: E402  (MILES strings of the valid values; MILES_ENCODING_NOTES.md, "Writer")

REPO = HERE.parent      # root of the build tree: the folder that holds recheck/, screen/ and stereo/
SCREEN = REPO / "screen"
# --out is required: a build never lands in release/v2_0 by default
assert "--out" in sys.argv, "give the output folder: build_v2_0.py --out DIR"
OUT = Path(sys.argv[sys.argv.index("--out") + 1])
XB = HERE / "release" / "v2_0" / "_excorr_block"       # an input (built by build_v1_2.py), whatever --out says
OPUS = HERE / "mendeley" / "opus"
# coating pass of 2026-11-23 (mendeley/COATING_PROTOCOL.md): values with a film formed beforehand, a compound in a
# coating or in concrete, vapour-phase tests; and the classes of rows that were in the dataset already
COAT = HERE / "mendeley" / "coating"
APPS = {"in_solution", "pre_formed_film", "in_coating", "in_matrix", "vapour_phase"}
KINDS = {"bare_metal", "coated_metal", "embedded", "non_metal", "galvanic_couple"}
IN = {"accepted", "corrected", "included", "added"}
NEW_RUNS = {"n01", "n02", "n01x", "n03x"}         # runs of the block mined_search (literature search of 2026-11-20)
MINED = ["mined", "mined_search"]
# rows whose paper was not available ("untested") are not for use; they stay in the table with
# their verdict but are outside the default filter (before: inside).
KEEP = {"confirmed", "corrected", "added_from_source", "unverifiable", "mined_checked"}
DOI_PREFIX = re.compile(r"^https?://(dx\.)?doi\.org/", re.I)


def num(s):
    return pd.to_numeric(s, errors="coerce")


def txt(v):
    return "" if v is None or (isinstance(v, float) and np.isnan(v)) else str(v)


# ---------------------------------------------------------------------------------------------- ExCorr block
x = pd.read_parquet(XB / "excorr_corrected_v1_2.parquet")
x = x.replace({None: ""})
ex = pd.DataFrame({"sample_id": x.sample_id})
ex["source_block"] = np.where(x.cordata_mid != "", "cordata",
                              np.where(x.sample_id.str.contains("-A"), "excorr_added", "excorr_v1"))
ex["verdict"] = x.verdict
ex["check_level"] = num(x.check_level)
ex["duplicate_of"] = x.duplicate_of
ex["ie_quantity"] = x.ie_quantity
ex["source_ref"] = np.where(x.recheck_paper != "", "results/" + x.recheck_paper, "")
ex.loc[x.cordata_mid != "", "source_ref"] = "results_" + x.recheck_paper[x.cordata_mid != ""]
ex["locator"] = x.recheck_locator
ex["value_status"] = x.recheck_verdict
ex["changes"] = x.recheck_changes
ex["paper_inconsistent"] = ""
ex["suspicions"] = x.suspicions
ex["inferred_fields"] = x.inferred_fields
ex["inferred_reason"] = x.inferred_reason
ex["inferred_assessed"] = np.where(x.cordata_mid != "", "yes", "no")
ex["value_from_figure"] = x.value_from_figure
ex["method_label_risk"] = x.method_label_risk
ex["cordata_mid"] = x.cordata_mid
ex["mendeley_data_ids"] = ""
ex["compound_index"] = x["index"]
ex["IUPAC"] = x.IUPAC
ex["CAS"] = x.CAS
ex["SMILES"] = x.SMILES
ex["BaseMaterial"] = x.BaseMaterial
ex["Alloy"] = x.Alloy
ex["substrate_as_reported"] = x.substrate_as_reported
for c in ("material_designation", "material_temper", "material_form", "material_composition",
          "material_processing", "material_heat_treatment", "surface_abrasion", "surface_polish",
          "surface_cleaning", "material_json"):
    ex[c] = ""
ex["surface_finish_excorr"] = x["surface finish"]
ex["surface_treatment_excorr"] = x["surface treatment "]
# method labels of the ExCorr blocks in the words of the mined block: the same method
# under two names. The label as ExCorr had it stays in _excorr_block/.
METHOD_SAME = {"gravimetry": "weight loss", "polarization resistance": "linear polarization resistance"}
ex["Method"] = x.Method.replace(METHOD_SAME)
method_relabelled = {k: int((x.Method == k).sum()) for k in METHOD_SAME}
ex["AggressiveComponent"] = x.AggressiveComponent
ex["pH"] = num(x.pH)
ex["Temperatue_Celsius"] = num(x.Temperatue_Celsius)
ex["duration_h"] = num(x.duration_h)
ex["conc_value"] = ""
ex["conc_unit"] = ""
ex["Operating_Concentration_mM"] = num(x.Operating_Concentration_mM)
ex["Operating_Concentration_ppm"] = num(x.Operating_Concentration_ppm)
ex["other_condition"] = x.ExperimentalDetails
for c in ("aeration", "stirring", "reference_electrode"):
    ex[c] = ""
ex["electrolyte_volume_mL"] = np.nan
ex["exposed_area_cm2"] = np.nan
ex["IE"] = num(x.IE)
ex["reference_value"] = x["reference value (in absence of inhibitor)"]
ex["inhibited_value"] = x["experimental value (in presence of inhibitor)"]
ex["DOI"] = x.DOI.map(lambda s: DOI_PREFIX.sub("", str(s).strip()))
# ExCorr 1 holds some DOIs that are cut off ("10.1016" for 29 papers) or misspelled. Where the row was read against
# a paper, the DOI of that paper's result file is the right one (the cut-off DOI
# made one "paper" out of 29).
DOI_OK = re.compile(r"^10\.\d{4,9}/\S+$")
_rdoi = {}


def result_doi(paper):
    if paper not in _rdoi:
        _rdoi[paper] = ""
        for folder in ("results", "results_cordata"):
            for name in (paper, paper + ".json"):
                f = HERE / folder / name
                if f.is_file():
                    _rdoi[paper] = str(json.loads(f.read_text(encoding="utf-8")).get("doi") or "").strip()
    return _rdoi[paper]


_d0 = ex.DOI.copy()
# full-width characters in a DOI ("（" in 10.1016/S0254-0584（03）00204-9) are written as ASCII
ex["DOI"] = ex.DOI.map(lambda s: unicodedata.normalize("NFKC", s))
doi_nfkc = int((ex.DOI != _d0).sum())
ex["DOI"] = ex.DOI.str.replace(r"^doi:\s*", "", regex=True, case=False).str.replace(r"^0\.(\d{4}/)", r"10.\1", regex=True)
_fix = ~ex.DOI.str.match(DOI_OK) & ~ex.DOI.str.startswith("http") & (x.recheck_paper != "")
for _i in ex.index[_fix]:
    _r = result_doi(x.recheck_paper[_i])
    if DOI_OK.match(_r):
        ex.at[_i, "DOI"] = _r
doi_repaired = int((ex.DOI != _d0).sum())
doi_malformed = sorted(set(ex.DOI[(ex.DOI != "") & ~ex.DOI.str.match(DOI_OK) & ~ex.DOI.str.startswith("http")]))
# a DOI is not case-sensitive: where the rows of one paper spell it in two ways, the spelling of most rows is used
# (two spellings with as many rows: the one that sorts first)
_n = ex.DOI[ex.DOI != ""].value_counts()
_sp = {}
for _s in sorted(_n.index, key=lambda t: (-_n[t], t)):
    _sp.setdefault(_s.lower(), _s)
_new = ex.DOI.map(lambda t: _sp.get(t.lower(), t))
doi_respelled = int((ex.DOI != _new).sum())
ex["DOI"] = _new
ex["References"] = x.References
ex["Year"] = num(x.Year.str.extract(r"(\d{4})")[0])  # "2011a" -> 2011
# publication dates from the Crossref records of the ExCorr recheck (recheck/crossref_cache.json): (year, month, day)
CR_DATE = {}
for _rec in json.loads((HERE / "crossref_cache.json").read_text(encoding="utf-8")).values():
    _msg = (_rec or {}).get("message") or {}
    _dp = ((_msg.get("issued") or {}).get("date-parts") or [[None]])[0]
    if _msg.get("DOI") and _dp and _dp[0]:
        CR_DATE[_msg["DOI"].lower()] = tuple(int(v) for v in _dp[:3])
# a row of ExCorr without a year: the year of the Crossref record of its DOI, else the year in its
# reference string ("{Ravichandran; 2005#1652}"); the citation year of ExCorr is kept where it is filled
_ny = ex.Year.isna()
_fy = [CR_DATE.get(str(dd).lower(), (None,))[0] for dd in ex.DOI]
_ry = num(ex.References.astype(str).str.extract(r"(?<!\d)((?:19|20)\d{2})(?!\d)")[0])
ex.loc[_ny, "Year"] = [f if f else r for f, r in zip(np.array(_fy, dtype=object)[_ny.values], _ry[_ny].values)]
ex["Year"] = num(ex.Year)
year_filled = int((_ny & ex.Year.notna()).sum())
ex["Journal"] = x.Journal
ex["p_value_ok"] = num(x.p_value_ok)
ex["p_identity_ok"] = num(x.p_identity_ok)
# text in a numeric field of the ExCorr block is not dropped silently
lost = {c: int(((x[s] != "") & num(x[s]).isna()).sum())
        for c, s in (("IE", "IE"), ("pH", "pH"), ("T", "Temperatue_Celsius"), ("duration", "duration_h"),
                     ("mM", "Operating_Concentration_mM"), ("ppm", "Operating_Concentration_ppm"), ("Year", "Year"))}

# ---------------------------------------------------------------------------------------------- mined block
runs = sorted(p.name for p in OPUS.iterdir() if (p / "final_values.csv").exists())
fv, mats, sets, mrows, msets = [], [], [], [], []
for r in runs:
    R = OPUS / r
    fv.append(pd.read_csv(R / "final_values.csv", dtype=str, keep_default_na=False).assign(run=r))
    if (R / "mendeley_rows.csv").stat().st_size > 5:
        mrows.append(pd.read_csv(R / "mendeley_rows.csv", dtype=str, keep_default_na=False).assign(run=r))
    for name, acc in (("materials.csv", mats), ("setup.csv", sets), ("mendeley_material.csv", msets)):
        if (R / name).exists() and (R / name).stat().st_size > 5:
            acc.append(pd.read_csv(R / name, dtype=str, keep_default_na=False).assign(run=r))
fv = pd.concat(fv, ignore_index=True).fillna("")
mats = pd.concat(mats, ignore_index=True).fillna("")
sets = pd.concat(sets, ignore_index=True).fillna("")
mrows = pd.concat(mrows, ignore_index=True).fillna("")
msets = pd.concat(msets, ignore_index=True).fillna("")
# a paper checked in the pilot run b1-5 and again in a later run: the later run counts
later = set(fv[fv.run != "b1-5"].slug)
drop_pilot = sorted(set(fv[(fv.run == "b1-5") & fv.slug.isin(later)].slug))
for d in (fv, mats, sets, mrows, msets):
    d.drop(d[(d.run == "b1-5") & d.slug.isin(later)].index, inplace=True)
assert not fv.duplicated(["slug", "id"]).any(), "a value id twice"
mv = fv[fv.status.isin(IN)].sort_values(["slug", "id"]).reset_index(drop=True)
# a value-level decision overrides a group reject in the merge. Known and intended: two text values of
# acmm-10-2017-1856 (m11). Anything else is a value that slipped past its group's reject (m08 acmm-01-2014-1344,
# 59 coating values, fixed 2026-11-19).
slipped = mv[(mv.why != "") & ~((mv.slug == "10.1108_acmm-10-2017-1856") & mv.id.isin(["X-01", "X-02"]))]
assert slipped.empty, f"values kept inside a rejected group: {slipped[['run', 'slug', 'id', 'why']].values.tolist()[:10]}"

# values of the coating pass: left out by the Opus stage because the compound was not in the test solution, read
# again by Sonnet 5.5 agents (tools/md_coating.py). They keep the id of the value they were, in a series of their own.
cv = pd.read_csv(COAT / "final_values.csv", dtype=str, keep_default_na=False)
assert not cv.duplicated(["slug", "id"]).any(), "a coating value id twice"
assert set(cv.application) <= APPS and set(cv.substrate_kind) <= KINDS
taken = set(zip(mv.slug, mv.id))
assert not [k for k in zip(cv.slug, cv.id) if k in taken], "a coating value that is in the dataset already"
cv = cv.sort_values(["slug", "id"]).reset_index(drop=True)
# sample ids K<paper>-<value>: once given, an id stays with its value (coating/k_ids.csv); a value that is new gets
# the next free number of its paper, a new paper the next free paper number. Ids of values that left are not reused.
KF = COAT / "k_ids.csv"
_k = pd.read_csv(KF, dtype=str, keep_default_na=False) if KF.exists() else pd.DataFrame(columns=["slug", "id", "kid"])
assert not _k.kid.duplicated().any() and not _k.duplicated(["slug", "id"]).any(), "k_ids.csv: an id or a value twice"
kid_of = {(r.slug, r.id): r.kid for r in _k.itertuples()}
_kp = {r.slug: int(r.kid[1:5]) for r in _k.itertuples()}
_kn = {}
for r in _k.itertuples():
    _kn[r.slug] = max(_kn.get(r.slug, 0), int(r.kid[6:]))
k_new = []
for _s, _i in zip(cv.slug, cv.id):
    if (_s, _i) not in kid_of:
        if _s not in _kp:
            _kp[_s] = max(_kp.values(), default=0) + 1
        _kn[_s] = _kn.get(_s, 0) + 1
        kid_of[(_s, _i)] = f"K{_kp[_s]:04d}-{_kn[_s]:03d}"
        k_new.append(dict(slug=_s, id=_i, kid=kid_of[(_s, _i)]))
if k_new:
    pd.concat([_k, pd.DataFrame(k_new)], ignore_index=True).to_csv(KF, index=False, encoding="utf-8")
cv["kid"] = [kid_of[k] for k in zip(cv.slug, cv.id)]
assert not cv.kid.duplicated().any()
# the blank is what the rule of the pass turns on (it must differ from the test in the compound alone): keep it
cv["other_condition"] = [("; ".join(t for t in (o.strip(), f"blank: {b.strip()}" if b.strip() else "") if t))
                         for o, b in zip(cv.other_condition, cv.blank)]
cv["why"] = ""
cv["changed"] = ""
cv["application_dose"] = cv.dose
mv = pd.concat([mv.assign(kid="", application="", substrate_kind="", coating="", application_dose=""),
                cv[[c for c in cv.columns if c in set(mv.columns) | {"kid", "application", "substrate_kind", "coating",
                                                                      "application_dose"}]]],
               ignore_index=True).fillna("")

# citation: the DOI the paper was fetched by, title and journal from Crossref, authors from the Mendeley table
plan = pd.read_csv(SCREEN / "mendeley_papers.csv")
plan["slug"] = plan.resolved_doi.astype(str).str.lower().str.replace(r'[/:<>;"|?*]', "_", regex=True)
plan = plan.dropna(subset=["resolved_doi"]).drop_duplicates("slug").set_index("slug")
# the papers of the new runs: citation from Crossref (tools/new_papers_meta.py)
new_meta = pd.read_csv(HERE / "mendeley" / "new_papers_meta.csv").set_index("slug")
# a paper of the new runs that Mendeley also points to keeps its line of the Mendeley paper table
new_meta = new_meta[~new_meta.index.isin(plan.index)]
plan = pd.concat([plan, new_meta.drop(columns="families")])
md = pd.read_parquet(HERE / "mendeley" / "source" / "mendeley.parquet")
auth = md.dropna(subset=["Reference.Title"]).drop_duplicates("Reference.Title").set_index("Reference.Title")["Reference.Authors"]
# year and author family names from the Crossref records the DOIs were resolved with, where Mendeley has none
cr_year, cr_fam = {}, {}
for rec in json.loads((SCREEN / "crossref_mendeley_title_cache.json").read_text(encoding="utf-8")).values():
    for it in rec.get("items") or []:
        if it.get("doi"):
            cr_year.setdefault(it["doi"].lower(), it.get("year"))
            cr_fam.setdefault(it["doi"].lower(), ", ".join(it.get("families") or []))
cr_fam.update({str(d).lower(): f for d, f in zip(new_meta.resolved_doi, new_meta.families.fillna(""))})
missing = sorted(set(mv.slug) - set(plan.index))
assert not missing, f"no DOI for {missing[:5]}"
# per paper: the agent's note and summary (retractions are noted there)
pnote = {}


def run_outs(r):
    """(slug, answer) of a run: from its out folder, or from the run's archive when the folder is packed away."""
    if (OPUS / r / "out").is_dir():
        for f in (OPUS / r / "out").glob("*.json"):
            yield f.stem, json.loads(f.read_text(encoding="utf-8"))
        return
    seen = set()      # the first archive is the complete one; the second fills in what it lacks
    for a in (HERE / "mendeley" / "_archives_local" / f"opus_{r}.zip", HERE / "mendeley" / "_archives" / f"opus_{r}.zip"):
        if a.exists():
            with zipfile.ZipFile(a) as z:
                for n in z.namelist():
                    if f"/{r}/out/" in "/" + n and n.endswith(".json") and Path(n).stem not in seen:
                        seen.add(Path(n).stem)
                        yield Path(n).stem, json.loads(z.read(n).decode("utf-8"))


for r in runs:
    for stem, o in run_outs(r):
        if r == "b1-5" and stem in later:
            continue
        pnote[stem] = " | ".join(t for t in (txt(o["paper"].get("note")), txt(o.get("summary"))) if t)
RETRACT = re.compile(r"\bretract|\bwithdrawn\b", re.I)
# material entry of a value: (slug, material number); several entries share a label only in one value
mat_of = {(m.slug, m.material): m for m in mats.itertuples()}
# setup of a value: the paper's setup entry that names the value's method, when exactly one does
setup_of = {}
for s, g in sets.groupby("slug"):
    for u in g.itertuples():
        for meth in [t.strip() for t in u.methods.split(",") if t.strip()]:
            setup_of.setdefault((s, meth), []).append(u)
# Mendeley rows that point to a value (the agent's verdict or the IE match)
md_of = {}
for r in mrows[mrows.value != ""].itertuples():
    md_of.setdefault((r.slug, r.value), []).append(r.data_id)

# values of the coating pass without a material number: the paper's only entry, else the entry whose label is the
# value's substrate, else the base metal read from the substrate's words
_mats_of = {}
for _m in mats.itertuples():
    _mats_of.setdefault(_m.slug, []).append(_m)
BASE_WORDS = [(r"brass|bronze|copper|\bcu\b", "Cu"), (r"galvani[sz]ed|\bzinc\b|\bzn\b", "Zn"),
              (r"steel|\biron\b|\bfe\b|armco", "Fe"), (r"alumin|\baa\s?\d|\bal\b", "Al"),
              (r"magnesium|\baz\d|\bmg\b|\bwe43", "Mg"), (r"nickel|\bni\b", "Ni"), (r"\btin\b|\bsn\b", "Sn"),
              (r"silver|\bag\b", "Ag"), (r"titanium|\bti\b", "Ti"), (r"\bcobalt\b|\bco\b", "Co"), (r"\blead\b|\bpb\b", "Pb")]


def material_guess(slug, substrate):
    """(material entry or None, base metal) for a value without a material number."""
    ms = _mats_of.get(slug, [])
    if len(ms) == 1:
        return ms[0], ms[0].base
    sub = substrate.strip().lower()
    hit = [m for m in ms if sub and sub in [t.strip().lower() for t in str(m.labels).split("|")]]
    if len(hit) == 1:
        return hit[0], hit[0].base
    for pat, base in BASE_WORDS:
        if re.search(pat, sub):
            return None, base
    return None, ""


rows = []
# sample ids: the Mendeley papers are numbered on their own (M), the papers of the new runs apart (N)
old_slugs = sorted(set(mv.slug[~mv.run.isin(NEW_RUNS) & (mv.kid == "")]))
new_slugs = sorted(set(mv.slug[mv.run.isin(NEW_RUNS) & (mv.kid == "")]))
assert not set(old_slugs) & set(new_slugs), "a paper in an old and a new run"
pid = {**{s: ("M", k) for k, s in enumerate(old_slugs, 1)}, **{s: ("N", k) for k, s in enumerate(new_slugs, 1)}}
seq = {}
for v in mv.itertuples():
    if not v.kid:
        seq[v.slug] = seq.get(v.slug, 0) + 1
    m = mat_of.get((v.slug, v.material.split("|")[0])) if v.material else None
    base = m.base if m is not None else ""
    if m is None and v.kid:
        m, base = material_guess(v.slug, v.substrate)
    us = setup_of.get((v.slug, v.method), [])
    u = us[0] if len(us) == 1 else None
    try:
        inf = ast.literal_eval(v.inferred) if v.inferred not in ("", "[]") else []
    except (ValueError, SyntaxError):
        inf = []
    p = plan.loc[v.slug]
    title = txt(p.crossref_title_best) or txt(p.mendeley_title)
    rows.append({
        "sample_id": v.kid or f"{pid[v.slug][0]}{pid[v.slug][1]:04d}-{seq[v.slug]:03d}",
        "source_block": "mined_search" if v.run in NEW_RUNS else "mined", "verdict": "mined_checked",
        "check_level": 3, "duplicate_of": "", "ie_quantity": "percent_efficiency_as_reported",
        "source_ref": (f"mendeley/_archives/coating_pass.zip:coating_pass/out/{v.slug}.json#{v.id}" if v.kid
                       else f"mendeley/opus/{v.run}/out/{v.slug}.json#{v.id}"), "locator": v.where,
        "application": v.application, "substrate_kind": v.substrate_kind, "coating": v.coating,
        "application_dose": v.application_dose,
        "value_status": v.status, "changes": v.changed, "paper_inconsistent": txt(v.paper_inconsistent),
        "suspicions": "", "inferred_fields": "; ".join(i["field"] for i in inf),
        "inferred_reason": " | ".join(f"{i['field']}: {i['reason']}" for i in inf), "inferred_assessed": "yes",
        "value_from_figure": "yes" if re.search(r"\bfig", v.where, re.I) and not re.search(r"\btable\b", v.where, re.I) else "",
        "method_label_risk": "", "cordata_mid": "", "mendeley_data_ids": ";".join(md_of.get((v.slug, v.id), [])),
        "compound_index": "", "IUPAC": v.compound_name, "CAS": "", "SMILES": v.smiles,
        "BaseMaterial": base, "Alloy": (m.designation if m is not None and m.designation else v.substrate),
        "substrate_as_reported": v.substrate,
        "material_designation": m.designation if m is not None else "", "material_temper": m.temper if m is not None else "",
        "material_form": m.form if m is not None else "",
        "material_composition": (f"{m.composition} ({m.comp_unit}, {m.comp_basis})".replace(" (, )", "")
                                 if m is not None and m.composition else ""),
        "material_processing": m.processing if m is not None else "",
        "material_heat_treatment": m.heat_treatment if m is not None else "",
        "surface_abrasion": m.abrasion if m is not None else "", "surface_polish": m.polish if m is not None else "",
        "surface_cleaning": m.cleaning if m is not None else "", "material_json": m.json if m is not None else "",
        "surface_finish_excorr": "", "surface_treatment_excorr": "",
        "Method": v.method, "AggressiveComponent": v.electrolyte, "pH": v.pH, "Temperatue_Celsius": v.temperature_C,
        "duration_h": v.duration_h, "conc_value": v.conc_value, "conc_unit": v.conc_unit,
        "Operating_Concentration_mM": np.nan, "Operating_Concentration_ppm": np.nan,
        "other_condition": v.other_condition,
        "aeration": u.aeration if u is not None else "", "stirring": u.stirring if u is not None else "",
        "reference_electrode": u.reference_electrode if u is not None else "",
        "electrolyte_volume_mL": u.electrolyte_volume_mL if u is not None else "",
        "exposed_area_cm2": u.exposed_area_cm2 if u is not None else "",
        "IE": v.ie_percent, "reference_value": "", "inhibited_value": "",
        "DOI": str(p.resolved_doi), "References": title,
        "Year": p.year if pd.notna(p.year) else cr_year.get(str(p.resolved_doi).lower()), "Journal": txt(p.crossref_journal) or txt(p.mendeley_journal),
        "p_value_ok": np.nan, "p_identity_ok": np.nan,
        "_slug": v.slug, "_run": ("coating:" + v.run) if v.kid else v.run, "_setup": u is not None,
        "_authors": txt(auth.get(txt(p.mendeley_title), "")) or cr_fam.get(str(p.resolved_doi).lower(), "")})
mi = pd.DataFrame(rows)
for c in ("pH", "Temperatue_Celsius", "duration_h", "IE", "electrolyte_volume_mL", "exposed_area_cm2", "Year"):
    mi[c] = num(mi[c])

ex["_slug"] = ""
ex["_authors"] = ""
ex["_run"] = ""
ex["_setup"] = False
d = pd.concat([ex, mi], ignore_index=True)
assert not d.sample_id.duplicated().any()
# a measurement that two blocks hold (a paper of ExCorr 1 that the mined block read again): one row is marked as
# the duplicate of the other (cross_block_duplicates.csv: sample_id, duplicate_of, reason) and leaves the default filter
XD = pd.read_csv(HERE / "cross_block_duplicates.csv", dtype=str, keep_default_na=False)
_ids = set(d.sample_id.astype(str))
assert set(XD.sample_id) <= _ids and set(XD.duplicate_of) <= _ids, "cross_block_duplicates.csv names rows the build does not have"
_xd = XD.set_index("sample_id").duplicate_of
_m = d.sample_id.astype(str).isin(_xd.index)
assert (d.loc[_m, "duplicate_of"] == "").all()
d.loc[_m, "duplicate_of"] = d.loc[_m, "sample_id"].astype(str).map(_xd).values
_both = d[d.DOI != ""].assign(_l=d.DOI.str.lower()).groupby("_l").source_block.agg(set)
_both = sorted(k for k, v in _both.items() if v & set(MINED) and v - set(MINED))
print("DOIs in a mined block and in the ExCorr block:", _both)

# BaseMaterial "other": BaseMaterial is the class of a material in the experiments, so a
# metal substrate gets its element symbol, the main element by mass. "other" stays for substrates that are not a
# metal or whose metal the row does not tell. Keyed by substrate_as_reported (every such string of the table).
BASE_OF_OTHER = {
    "99.99% pure cobalt coupon": "Co", "Co (99.99% purity)": "Co", "Co electrode (99.99 % pure)": "Co", "cobalt coupon": "Co",
    "Mo disk (purity 99.95%)": "Mo", "Mo film 200 nm DC-sputtered on Si": "Mo", "molybdenum electrode": "Mo",
    "pure silver (coupled with copper)": "Ag", "pure silver (uncoupled)": "Ag", "silver": "Ag",
    "silver (99.99%) electrode, referred to in the paper as silver strip": "Ag",
    "silver (Ag), pure silver rod 99.99%": "Ag", "low-temperature sintered AgNP paste": "Ag",   # sintered Ag nanoparticles
    "pure indium": "In", "vanadium": "V", "lithium": "Li", "electrolytic manganese": "Mn",
    "Al2Cu intermetallic phase": "Cu",            # 53.4 wt% Cu (row's composition); Al is the main element by atoms
    "LaFe11Co0.7Si1.3 compound": "Fe",            # about 73 wt% Fe by the formula
    "U8A steel with Al-Ti-Cr diffusion coating": "Fe",   # U8A tool steel; the diffusion layer is formed in the steel
}
# stay "other": Pyrex glass and natural pyrite (non-metals); the AlCrSiN-coated WC-Co hardmetal (a carbide cermet);
# Ni-Co electrodeposits whose Ni/Co ratio per bath (30/70 to 70/30) the row does not give; "metal not stated"
_bo = (d.BaseMaterial == "other") & d.substrate_as_reported.isin(BASE_OF_OTHER)
d.loc[_bo, "BaseMaterial"] = d.loc[_bo, "substrate_as_reported"].map(BASE_OF_OTHER)
base_other_set = int(_bo.sum())
# a base metal that the printed composition contradicts: set by substrate string, and the build
# stops if a printed weight-percent composition names another element above 50 % than BaseMaterial
BASE_BY_SUBSTRATE = {"Cu-65Ni alloy": "Ni"}       # 10.1007/s10800-005-4741-6: "Ni 65 (wt%, stated)"
_bs = d.substrate_as_reported.isin(BASE_BY_SUBSTRATE)
base_by_substrate_set = int((_bs & (d.BaseMaterial != d.substrate_as_reported.map(BASE_BY_SUBSTRATE))).sum())
d.loc[_bs, "BaseMaterial"] = d.loc[_bs, "substrate_as_reported"].map(BASE_BY_SUBSTRATE)


def _main_element(comp):
    """The element above 50 wt% of a printed composition ("Cu 31.3, Ni 65.4 (wt%, stated)", "Ti 1, Al bal"), or ""."""
    s = str(comp or "")
    if not s or re.search(r"at\s?%|atomic", s) or not re.search(r"wt|%", s):
        return ""
    vals = {}
    for el, v in re.findall(r"([A-Z][a-z]?)\s+(\d+(?:\.\d+)?)(?![\d.])", s):
        vals[el] = max(vals.get(el, 0.0), float(v))
    bal = re.findall(r"([A-Z][a-z]?)\s+(?:bal|balance|rest|remainder)\b", s)
    if bal and 100 - sum(vals.values()) > 50:
        return bal[0]
    top = [e for e, v in vals.items() if v > 50]
    return top[0] if top else ""


# Material pass of the ExCorr blocks (2026-11-25; tools/md_matpass.py, mendeley/MATERIAL_PASS_PROTOCOL.md): the
# papers of excorr_v1, excorr_added and cordata read once more for their material and setup entries, in the format of
# the mined block, with a link from each row to its material and setup entry (row_links.csv; rows "material only" are
# rows the dataset took out, linked all the same). The build writes the entries into the rows in the form the mined
# block writes them. A column the reading leaves empty keeps what the row had; BaseMaterial and Alloy are never
# taken from the reading. A row whose linked entry has another base metal than the row gets nothing from the reading
# and goes on the review list (material_pass_review_v2_0.csv), as do the rows the reading answers "differs" or
# "unclear" on the material. Folder: mendeley/material_pass/, or --matpass DIR; without it the build runs as before.
MATPASS = Path(sys.argv[sys.argv.index("--matpass") + 1]) if "--matpass" in sys.argv else HERE / "mendeley" / "material_pass"
MP_FILES = ("materials.csv", "setup.csv", "row_links.csv", "papers.csv", "row_checks.csv", "doubts.csv", "row_fixes.csv",
            "row_review.csv", "setup_overrides.csv")
# entries not written to their rows: a review article whose "material" is a study it quotes
MP_NO_ENTRY = {"10.1007_s11998-021-00547-0": "review article without experiments of its own; the entry is taken from a study it quotes (audit of the reading, E4)"}
MP_MAT_COLS = ("material_designation", "material_temper", "material_form", "material_composition", "material_processing",
               "material_heat_treatment", "surface_abrasion", "surface_polish", "surface_cleaning", "material_json")
MP_SET_COLS = ("aeration", "stirring", "reference_electrode", "electrolyte_volume_mL", "exposed_area_cm2")
EX_BLOCKS = ["excorr_v1", "excorr_added", "cordata"]
mp_on = (MATPASS / "row_links.csv").exists()
mp_mats = mp_sets = mp_review = None
mp_counts = {}
if mp_on:
    mp_mats = pd.read_csv(MATPASS / "materials.csv", dtype=str, keep_default_na=False)
    mp_sets = pd.read_csv(MATPASS / "setup.csv", dtype=str, keep_default_na=False)
    # corrections of setup entries after the audits (setup_overrides.csv: slug, setup, field, old_value, new_value,
    # reason), e.g. a vessel size entered as the electrolyte volume; the merged answers stay as read
    if (MATPASS / "setup_overrides.csv").exists():
        _so = pd.read_csv(MATPASS / "setup_overrides.csv", dtype=str, keep_default_na=False)
        for o in _so.itertuples():
            _m = (mp_sets.slug == o.slug) & (mp_sets.setup == o.setup)
            assert _m.sum() == 1 and (mp_sets.loc[_m, o.field] == o.old_value).all(), f"setup_overrides.csv: {o.slug} {o.setup} {o.field}"
            mp_sets.loc[_m, o.field] = o.new_value
            mp_sets.loc[_m, "note"] = mp_sets.loc[_m, "note"] + f" [{o.field}: {o.old_value} cleared: {o.reason}]"
    mp_links = pd.read_csv(MATPASS / "row_links.csv", dtype=str, keep_default_na=False)
    mp_chk = pd.read_csv(MATPASS / "row_checks.csv", dtype=str, keep_default_na=False)
    assert not mp_links.sample_id.duplicated().any(), "material pass: a row linked twice"
    assert not mp_mats.duplicated(["slug", "material"]).any() and not mp_sets.duplicated(["slug", "setup"]).any()
    _blk = d.set_index("sample_id").source_block
    assert mp_links.sample_id.isin(_blk.index).all(), "material pass: a link to a row the build does not have"
    assert mp_links.sample_id.map(_blk).isin(EX_BLOCKS).all(), "material pass: a link to a row outside the ExCorr blocks"
    _mk = {(m.slug, m.material): m for m in mp_mats.itertuples()}
    _sk = {(u.slug, u.setup): u for u in mp_sets.itertuples()}
    _setno = lambda s: str(int(float(s))) if s else ""         # noqa: E731  ("1.0" in the links, "1" in setup.csv)
    assert all((s_, m_) in _mk for s_, m_ in zip(mp_links.slug, mp_links.material)), "material pass: a link to no material"
    assert all((s_, _setno(u_)) in _sk for s_, u_ in zip(mp_links.slug, mp_links.setup) if u_), "material pass: a link to no setup"
    _pos = pd.Series(d.index, index=d.sample_id.astype(str))
    _rev, _filled_m, _filled_s = [], [], []
    _mchk = mp_chk[mp_chk.check == "material"].set_index("sample_id")
    for lk in mp_links.itertuples():
        i = _pos[lk.sample_id]
        m = _mk[(lk.slug, lk.material)]
        u = _sk[(lk.slug, _setno(lk.setup))] if lk.setup else None
        ans = _mchk.answer.get(lk.sample_id, "")
        if lk.slug in MP_NO_ENTRY:
            _rev.append({"sample_id": lk.sample_id, "DOI": lk.DOI, "BaseMaterial": d.at[i, "BaseMaterial"],
                         "Alloy": d.at[i, "Alloy"], "material_check": ans, "entry_base": m.base,
                         "entry_labels": m.labels, "entry_designation": m.designation,
                         "what_the_build_did": "nothing written: " + MP_NO_ENTRY[lk.slug]})
            continue
        if m.base != d.at[i, "BaseMaterial"]:
            _rev.append({"sample_id": lk.sample_id, "DOI": lk.DOI, "BaseMaterial": d.at[i, "BaseMaterial"],
                         "Alloy": d.at[i, "Alloy"], "material_check": ans, "entry_base": m.base,
                         "entry_labels": m.labels, "entry_designation": m.designation,
                         "what_the_build_did": "nothing written: the entry has another base metal"})
            continue
        vals = {"material_designation": m.designation, "material_temper": m.temper, "material_form": m.form,
                "material_composition": (f"{m.composition} ({m.comp_unit}, {m.comp_basis})".replace(" (, )", "")
                                         if m.composition else ""),
                "material_processing": m.processing, "material_heat_treatment": m.heat_treatment,
                "surface_abrasion": m.abrasion, "surface_polish": m.polish, "surface_cleaning": m.cleaning,
                "material_json": m.json}
        if u is not None:
            vals.update({"aeration": u.aeration, "stirring": u.stirring, "reference_electrode": u.reference_electrode,
                         "electrolyte_volume_mL": num(pd.Series([u.electrolyte_volume_mL])).iloc[0],
                         "exposed_area_cm2": num(pd.Series([u.exposed_area_cm2])).iloc[0]})
            d.at[i, "_setup"] = True
            _filled_s.append(i)
        for c, v in vals.items():
            if (isinstance(v, str) and v != "") or (not isinstance(v, str) and pd.notna(v)):
                d.at[i, c] = v
        _filled_m.append(i)
        if ans in ("differs", "unclear"):
            _rev.append({"sample_id": lk.sample_id, "DOI": lk.DOI, "BaseMaterial": d.at[i, "BaseMaterial"],
                         "Alloy": d.at[i, "Alloy"], "material_check": ans, "entry_base": m.base,
                         "entry_labels": m.labels, "entry_designation": m.designation,
                         "what_the_build_did": "entry written (same base metal); Alloy kept"})
    # the reading's own proposals on BaseMaterial / Alloy, for the review list
    _prop = mp_chk[(mp_chk.check == "material") & mp_chk.field.isin(["BaseMaterial", "Alloy"])]
    mp_review = pd.DataFrame(_rev, columns=["sample_id", "DOI", "BaseMaterial", "Alloy", "material_check", "entry_base",
                                            "entry_labels", "entry_designation", "what_the_build_did"])
    mp_review["reading_proposes"] = mp_review.sample_id.map(
        _prop.assign(p=_prop.field + ": " + _prop.old_value + " -> " + _prop.new_value).groupby("sample_id").p.agg("; ".join)).fillna("")
    _fm = d.index.isin(_filled_m)
    _fs = d.index.isin(_filled_s)
    _fc = _fm & (d.material_composition != "")
    mp_counts = {b: {"rows": int((d.source_block == b).sum()),
                     "material": int((_fm & (d.source_block == b)).sum()),
                     "material_papers": int(d.DOI[_fm & (d.source_block == b)].str.lower().nunique()),
                     "composition": int((_fc & (d.source_block == b)).sum()),
                     "composition_papers": int(d.DOI[_fc & (d.source_block == b)].str.lower().nunique()),
                     "setup": int((_fs & (d.source_block == b)).sum()),
                     "setup_papers": int(d.DOI[_fs & (d.source_block == b)].str.lower().nunique())} for b in EX_BLOCKS}
    print("material pass:", MATPASS, "| rows linked", len(mp_links), "| rows given the material entry", int(_fm.sum()),
          "| setup entry", int(_fs.sum()), "| review list", len(mp_review), "| counts", mp_counts)
else:
    print("material pass: no folder", MATPASS, "- the ExCorr blocks keep empty material and setup columns")

assert not (d.source_block.isin(MINED) & (d.BaseMaterial == "")).any(), "a mined row without a base metal"
_me = d.material_composition.map(_main_element)
_contra = d[(_me != "") & (_me != d.BaseMaterial)]
assert _contra.empty, ("a printed composition names another main element than BaseMaterial: "
                       f"{_contra[['sample_id', 'substrate_as_reported', 'material_composition']].values.tolist()[:5]}")

# journal names: HTML entities decoded ("&amp;"), white space collapsed, a few
# abbreviations and the two titles of Materials and Corrosion written out; then, among spellings that differ only in
# case and punctuation, the spelling of most rows (ties: the one that sorts first).
JOURNAL_ALIAS = {
    "Werkstoffe Und Korrosion-Materials and Corrosion": "Materials and Corrosion",
    "Materials and Corrosion-Werkstoffe Und Korrosion": "Materials and Corrosion",
    "Corros. Sci": "Corrosion Science", "Corros. Sci.": "Corrosion Science",
    "Int. J. Electrochem. Sci": "International Journal of Electrochemical Science",
    "Int. J. Electrochem. Sci.": "International Journal of Electrochemical Science",
    "International Journal of Electrochemcal Science": "International Journal of Electrochemical Science",
    "J. Mater. Environ. Sci": "Journal of Materials and Environmental Science",
    "Int. J. Corros. Scale Inhib": "International Journal of Corrosion and Scale Inhibition",
}
_j0 = d.Journal.fillna("").astype(str)
_j = _j0.map(lambda s: re.sub(r"\s+", " ", html.unescape(s)).strip())
_j = _j.map(lambda s: JOURNAL_ALIAS.get(s, s))
_jkey = _j.map(lambda s: re.sub(r"[^a-z0-9]", "", s.lower().replace("&", "and")))
_jn = _j[_j != ""].value_counts()
_jbest = {}
for _s in sorted(_jn.index, key=lambda t: (-_jn[t], t)):
    _jbest.setdefault(re.sub(r"[^a-z0-9]", "", _s.lower().replace("&", "and")), _s)
d["Journal"] = [_jbest.get(k, s) for s, k in zip(_j, _jkey)]
journal_changed = int((d.Journal != _j0).sum())
journal_names = (_j0[_j0 != ""].nunique(), d.Journal[d.Journal != ""].nunique())

# value_from_figure for the ExCorr blocks: the recheck located some values only in a
# figure but did not set the flag. Same rule as for the mined rows: the locator names a figure and no table. CORDATA
# rows carry the flag from their reading already.
_xf = (d.source_block.isin(["excorr_v1", "excorr_added"]) & (d.value_from_figure != "yes")
       & d.locator.fillna("").str.contains(r"\bfig", case=False) & ~d.locator.fillna("").str.contains(r"\btables?\b", case=False)
       # not a search log, not a value printed in the text
       & ~d.locator.fillna("").str.contains(r"^(?:whole article )?searched|^sec(?:tion)?\b[^;]*\btext\b", case=False))
d.loc[_xf, "value_from_figure"] = "yes"
figure_flag_added = int(_xf.sum())

# Row corrections of the material pass (part 2, 2026-11-25): row_fixes.csv of the material-pass folder, written by
# tools/matpass_fixes.py from row_checks.csv by the rules set after an independent check of the reading. The build stops if
# a row's value is no longer the old value of its line. A changed value is noted in `changes`; a rule ending in
# "_inferred" marks the field in inferred_fields / inferred_reason (the line's evidence); other_condition lines append
# the reader's words (co-solvent, medium component); ie_computed lines set that flag (below). Rows of the three ExCorr
# blocks that the pass read for their conditions get inferred_assessed = yes.
rf_counts, rf_iec, rf_assessed = {}, set(), 0
if mp_on and (MATPASS / "row_fixes.csv").exists():
    RF = pd.read_csv(MATPASS / "row_fixes.csv", dtype=str, keep_default_na=False)
    _rfi = {s: i for i, s in zip(d.index, d.sample_id.astype(str))}
    assert set(RF.sample_id) <= set(_rfi), "row_fixes.csv names rows the build does not have"
    assert not RF.duplicated(["sample_id", "field"]).any(), "row_fixes.csv: a row and field twice"
    RF_NUM = {"Temperatue_Celsius", "duration_h", "pH", "IE"}
    RF_TXT = {"reference_value", "locator", "value_from_figure"}
    assert set(RF.field) <= RF_NUM | RF_TXT | {"other_condition", "ie_computed"}, set(RF.field)
    for r in RF.itertuples():
        i = _rfi[r.sample_id]
        changed = False
        if r.field in RF_NUM:
            cur = d.at[i, r.field]
            old = float(r.old_value) if r.old_value != "" else np.nan
            assert (pd.isna(cur) and pd.isna(old)) or (pd.notna(cur) and pd.notna(old) and abs(cur - old) < 1e-9), \
                f"row_fixes.csv: {r.sample_id} {r.field} is {cur}, not {r.old_value}"
            new = float(r.new_value) if r.new_value != "" else np.nan
            changed = not ((pd.isna(new) and pd.isna(old)) or (pd.notna(new) and pd.notna(old) and abs(new - old) < 1e-9))
            d.at[i, r.field] = new
        elif r.field in RF_TXT:
            assert txt(d.at[i, r.field]) == r.old_value, f"row_fixes.csv: {r.sample_id} {r.field} is not '{r.old_value}'"
            changed = r.new_value != r.old_value
            d.at[i, r.field] = r.new_value
        elif r.field == "other_condition":
            old = txt(d.at[i, "other_condition"]).strip()
            assert "with synergist" not in r.evidence.lower()
            if r.evidence not in old:
                d.at[i, "other_condition"] = "; ".join(t for t in (old, r.evidence) if t)
        elif r.field == "ie_computed":
            rf_iec.add(r.sample_id)
        if changed:
            d.at[i, "changes"] = "; ".join(t for t in (txt(d.at[i, "changes"]).strip(),
                                                       f"material pass 2026-11-25: {r.field} {r.old_value or '(empty)'} -> "
                                                       f"{r.new_value or '(empty)'} ({r.rule})") if t)
        if r.rule.endswith("_inferred"):
            fl = [t for t in txt(d.at[i, "inferred_fields"]).split("; ") if t]
            if r.field not in fl:
                d.at[i, "inferred_fields"] = "; ".join(fl + [r.field])
            reason = f"{r.field}: {r.evidence}"
            old = txt(d.at[i, "inferred_reason"]).strip()
            if reason not in old:
                d.at[i, "inferred_reason"] = " | ".join(t for t in (old, reason) if t)
        k = (r.field, r.rule)
        rf_counts[k] = rf_counts.get(k, 0) + int(changed or r.rule.endswith("_inferred") or r.field in ("other_condition", "ie_computed"))
    _read = set(mp_chk.sample_id[mp_chk.check == "temperature"])
    _ra = d.sample_id.astype(str).isin(_read) & d.source_block.isin(EX_BLOCKS)
    rf_assessed = int((_ra & (d.inferred_assessed != "yes")).sum())
    d.loc[_ra, "inferred_assessed"] = "yes"
    print("material pass row_fixes:", len(RF), "lines; applied per field and rule:", rf_counts,
          "| rows newly inferred_assessed:", rf_assessed, "| rows of the ExCorr blocks not read for their conditions:",
          int((d.source_block.isin(EX_BLOCKS) & ~_ra).sum()))

# final corrections (tools/final_corrections.py, decisions of 2026-11-23 to 2026-11-25): `set` clears or changes a
# field here, before the derived columns; `out` takes a row out of the default filter further down.
FCDIR = Path(sys.argv[sys.argv.index("--fc") + 1]) if "--fc" in sys.argv else HERE      # --fc: a test with another list
FC = pd.read_csv(FCDIR / "final_corrections.csv", dtype=str, keep_default_na=False)
_miss = sorted(set(FC.sample_id) - set(d.sample_id.astype(str)))
assert not _miss, f"final_corrections.csv names rows the build does not have: {_miss[:5]}"
_at = {s: i for i, s in zip(d.index, d.sample_id.astype(str))}
assert set(FC.action) <= {"out", "set", "append"}, set(FC.action)
# the DOI of a row of the ExCorr block before the repair of cut-off DOIs above: a list written on a table without the
# repair names that DOI. Such a line is accepted (it names the same row of the same source), counted and reported; a
# rerun of tools/final_corrections.py on the new table writes the repaired DOI, and at the fixed point the count is 0.
_dbr = dict(zip(ex.sample_id.astype(str), _d0.str.lower()))
fc_doi_before_repair = 0
for r in FC.itertuples():      # a line must still name the row it was written for (ids of a re-merged run can move)
    i = _at[r.sample_id]
    if r.DOI.lower() != str(d.at[i, "DOI"]).lower():
        assert r.DOI.lower() == _dbr.get(r.sample_id), f"final_corrections.csv: {r.sample_id} is another paper now"
        fc_doi_before_repair += 1
    ie = d.at[i, "IE"]
    assert (r.IE == "" and pd.isna(ie)) or (r.IE != "" and abs(float(r.IE) - float(ie)) < 1e-6), \
        f"final_corrections.csv: {r.sample_id} has another IE now"
for r in FC[FC.action == "set"].itertuples():
    assert r.field in ("conc_value", "conc_unit", "SMILES", "IUPAC", "Method", "Operating_Concentration_mM"), r.field
    if r.field == "Operating_Concentration_mM":     # an ExCorr row's concentration; ppm follows from MW
        assert d.at[_at[r.sample_id], "source_block"] in EX_BLOCKS
        d.at[_at[r.sample_id], r.field] = float(r.value)
        d.at[_at[r.sample_id], "Operating_Concentration_ppm"] = np.nan
        continue
    d.at[_at[r.sample_id], r.field] = r.value
    if r.field == "conc_value":      # the ExCorr block carries its concentration in these two columns
        d.at[_at[r.sample_id], "Operating_Concentration_mM"] = np.nan
        d.at[_at[r.sample_id], "Operating_Concentration_ppm"] = np.nan
for r in FC[FC.action == "append"].itertuples():
    assert r.field in ("other_condition", "changes", "paper_inconsistent", "inferred_fields", "inferred_reason"), r.field
    old = txt(d.at[_at[r.sample_id], r.field]).strip()
    if r.value not in old:
        d.at[_at[r.sample_id], r.field] = "; ".join(t for t in (old, r.value) if t)

# application, substrate_kind, coating. Default: the compound is in the test solution and the
# specimen is a bare metal. Other classes come from (1) the coating pass (set above), (2) rules on the text of the
# mined rows (tools/coating_rows_mined.py),
# (3) the agents' look at the papers of ExCorr 1, CORDATA and the literature search that mention coatings, films,
# concrete, vapour-phase tests or couples (tools/md_coating_rows.py, by sample_id).
for c in ("application", "substrate_kind", "coating", "application_dose"):
    d[c] = d[c].fillna("").astype(str)
_from_pass = d.application != ""
d.loc[~_from_pass, "application"] = "in_solution"
d.loc[~_from_pass, "substrate_kind"] = "bare_metal"
_h = coating_rows_mined.classify(d[(d.source_block == "mined") & ~_from_pass])
for c in ("application", "substrate_kind", "coating"):
    d.loc[_h.index, c] = _h[c]
_rc = pd.read_csv(COAT / "rows_classes.csv", dtype=str, keep_default_na=False)
# classes set after the audit of 2026-11-25 (rows the rules or the agents had wrong); they win
_rc = pd.concat([_rc, pd.read_csv(COAT / "rows_classes_audit.csv", dtype=str, keep_default_na=False)], ignore_index=True)
_rc = _rc.drop_duplicates("sample_id", keep="last").set_index("sample_id")
_missing = sorted(set(_rc.index) - set(d.sample_id.astype(str)))
assert not _missing, f"rows_classes.csv names rows the build does not have: {_missing[:5]}"
_i = d.index[d.sample_id.astype(str).isin(_rc.index)]
for c, s in (("application", "application"), ("substrate_kind", "substrate_kind"), ("coating", "coating"),
             ("application_dose", "dose")):
    d.loc[_i, c] = d.loc[_i, "sample_id"].astype(str).map(_rc[s]).values
# galvanised steel and tinplate: a specimen stands as zinc (tin) when the test is on the
# intact layer; where the steel is exposed, or the paper does not let one tell, it stays a coated metal
# (tools/coating_galvanised.py; the base material of these rows is the metal of the layer already).
_gs = pd.read_csv(COAT / "galvanised_surface.csv", dtype=str, keep_default_na=False)
# verdicts added or changed by the audit of 2026-11-25 (rows the pass had missed, "unclear" that the paper settles)
_gs = pd.concat([_gs, pd.read_csv(COAT / "galvanised_surface_audit.csv", dtype=str, keep_default_na=False)], ignore_index=True)
_gs = _gs[~_gs.sample_id.str.contains("#")].drop_duplicates("sample_id", keep="last").set_index("sample_id")
_miss = sorted(set(_gs.index) - set(d.sample_id.astype(str)))
assert not _miss, f"galvanised_surface.csv names rows the build does not have: {_miss[:5]}"
_i = d.index[d.sample_id.astype(str).isin(_gs.index)]
_surf = d.loc[_i, "sample_id"].astype(str).map(_gs.surface)
_keep = d.loc[_i, "substrate_kind"].isin(["coated_metal", "bare_metal"])      # couples and embedded specimens stay
_ok = _i[(_surf == "intact").values & _keep.values]
_c = _i[(_surf != "intact").values & _keep.values]
d.loc[_ok, "substrate_kind"] = "bare_metal"
d.loc[_c, "substrate_kind"] = "coated_metal"
# the specimen is steel with a metallic layer, not the bulk metal: said in `coating` for every such row, also where
# the layer is intact and the row counts as the metal of the layer, and in the flag layer_on_steel
_note = {"intact": "metallic layer on steel, intact in the test: the row counts as the metal of the layer, the "
                   "specimen is not the bulk metal",
         "damaged": "metallic layer on steel, not intact in the test", "unclear": "metallic layer on steel, not shown to be intact in the test"}
for _j in (_ok, _c):
    d.loc[_j, "coating"] = (d.loc[_j, "sample_id"].astype(str).map(_gs.layer).str.strip().str.rstrip(";.") + "; "
                            + d.loc[_j, "sample_id"].astype(str).map(_gs.surface).map(_note))
d["_layer_on_steel"] = d.sample_id.astype(str).isin(_gs.index)
# the concentration columns mean the concentration in the test medium and nothing else. A row of
# the dataset that is not in_solution carries its printed concentration (a bath, an admixture, a source of vapour)
# in application_dose; the values of the coating pass came with a dose already.
_ns = d.index[(d.application != "in_solution")]
conc_moved = 0
for _j in _ns:
    printed = " ".join(t for t in (txt(d.at[_j, "conc_value"]).strip(), txt(d.at[_j, "conc_unit"]).strip()) if t)
    if not printed:
        printed = " and ".join(f"{d.at[_j, c]:g} {u}" for c, u in (("Operating_Concentration_mM", "mM"),
                                                                 ("Operating_Concentration_ppm", "ppm")) if pd.notna(d.at[_j, c]))
    if not printed:
        continue
    conc_moved += 1
    if not d.at[_j, "application_dose"].strip():
        d.at[_j, "application_dose"] = f"{printed} (the concentration entered for the row; not in the test medium)"
    d.at[_j, "conc_value"] = ""
    d.at[_j, "conc_unit"] = ""
    d.at[_j, "Operating_Concentration_mM"] = np.nan
    d.at[_j, "Operating_Concentration_ppm"] = np.nan
assert set(d.application) <= APPS and set(d.substrate_kind) <= KINDS

# ---------------------------------------------------------------------------------------------- derived columns
info = {s: mol_info(s) for s in d.SMILES.unique()}
for c in ("canonical_SMILES", "inchikey", "inchikey_skeleton", "MW", "net_charge", "inhibitor_class"):
    d[c] = d.SMILES.map(lambda s: info[s][c])
d["MW"] = num(d.MW)
d["net_charge"] = num(d.net_charge)
# Stereochemistry (2026-12-02). The configuration that is known or assumed is written into the structure column
# itself, which is named isomeric_SMILES from this build on (the canonical SMILES of RDKit with its stereo marks;
# canonical_SMILES before), and `inchikey` follows it. There is no stereo column: the markers are scope flags
# (STEREO_FLAGS), status and basis per row are in the side table stereo_v2_0.csv. The assignments come from the table
# of the stereo work (stereo/: stereo_flags.py, stereo_resolve.py, stereo_run.py, stereo_manual.py,
# stereo_assume.py; STEREO_PROTOCOL.md), by sample_id. That table was written on the structures of this build's
# rows: a row whose canonical SMILES differs stops the build, and so does an assignment that is not a stereoisomer
# of the row's structure.
from rdkit import Chem  # noqa: E402

STEREO = REPO / "stereo"
_st = pd.read_csv(STEREO / "stereo_final_v2_0.csv", dtype=str, keep_default_na=False).set_index("sample_id")
assert set(d.sample_id.astype(str)) == set(_st.index), "stereo_final_v2_0.csv does not have the rows of this build"
_st = _st.reindex(d.sample_id.astype(str).values)
_can = d.canonical_SMILES.fillna("").astype(str).values
assert (_st.canonical_SMILES.values == _can).all(), "stereo_final_v2_0.csv was written on other structures"
STEREO_VALUES = ["none_possible", "specified", "assumed", "mixture", "assumed_mixture", "not_stated", "unclear", "no_structure"]
assert set(_st.stereo_status) <= set(STEREO_VALUES), set(_st.stereo_status) - set(STEREO_VALUES)
# no flag for none_possible and specified; a row without a structure has the flag no_structure already. No flag name
# is part of another one, so that a substring test on scope_flags finds one flag only.
STEREO_FLAGS = {"assumed": "stereo_assumed", "mixture": "stereo_mixture", "assumed_mixture": "stereo_presumed_mixture",
                "not_stated": "stereo_not_stated", "unclear": "stereo_unclear"}


def _flat(s):
    m = Chem.MolFromSmiles(s)
    Chem.RemoveStereochemistry(m)
    return Chem.MolToSmiles(m)


_new = _st.stereo_SMILES.values
_iso = {}
for _a, _b in sorted(set(zip(_can[_new != ""], _new[_new != ""]))):
    _ia, _ib = mol_info(_a), mol_info(_b)
    assert _ib["canonical_SMILES"] and _flat(_a) == _flat(_b), f"stereo table: {_b} is not a stereoisomer of {_a}"
    assert all(_ia[k] == _ib[k] for k in ("inchikey_skeleton", "MW", "net_charge", "inhibitor_class")), (_a, _b)
    assert _ia["inchikey"].split("-")[0] == _ib["inchikey"].split("-")[0], (_a, _b)
    _iso[(_a, _b)] = (_ib["canonical_SMILES"], _ib["inchikey"])
d["_smiles_recorded"] = _can
d["_stereo_status"] = _st.stereo_status.values
d["_stereo_basis"] = _st.stereo_basis.values
d["_stereo_entry"] = _st.stereo_entry.values
# a configuration set by an assumption: every `assumed` row, and the rows that stay open elsewhere (a mixture, not
# stated, unclear) but carry an assumed element. They get the flag stereo_assumed next to the flag of their status.
d["_stereo_assumed"] = (_st.stereo_status.values == "assumed") | (_st.stereo_assumed_part.values == "1")
# centres that are a mixture (stated or presumed) while a double bond of the same structure stays open: the status
# is not_stated or unclear, and the row gets the mixture flag next to that one
assert set(_st.stereo_mixture_part) <= {"", "stated", "presumed"}
d["_stereo_mix_part"] = _st.stereo_mixture_part.values
_key_before = d.inchikey.values.copy()
d.rename(columns={"canonical_SMILES": "isomeric_SMILES"}, inplace=True)
d["isomeric_SMILES"] = [_iso[(a, b)][0] if b else a for a, b in zip(_can, _new)]
d["inchikey"] = [_iso[(a, b)][1] if b else k for a, b, k in zip(_can, _new, _key_before)]
assert ((d.inchikey == "") == (_key_before == "")).all(), "the stereo step changed which rows have an InChIKey"
stereo_written = int((d.isomeric_SMILES != d["_smiles_recorded"]).sum())
stereo_key_changed = int((d.inchikey != _key_before).sum())
# compound identity for counting and for split groups: metals
# disconnected, the largest fragment's first InChIKey block, plus the metals other than the alkali metals
_ci = {s: compound_identity(s) for s in d.SMILES.unique()}
d["compound_key"] = d.SMILES.map(lambda s: _ci[s][0])
d["active_metal"] = d.SMILES.map(lambda s: _ci[s][1])
# a structure without an InChIKey (no_structure; e.g. complexes drawn with dative bonds "->", for which RDKit writes
# no InChI) gets no compound key either, so that the key never names a row outside the valid values for that reason
compound_key_dropped = int(((d.compound_key != "") & (d.inchikey == "")).sum())
d.loc[d.inchikey == "", "compound_key"] = ""
assert not ((d.compound_key == "") & (d.inchikey != "")).any(), "a structure with an InChIKey but no compound key"

# concentration in both units. Mined rows: from the printed value and unit. ExCorr rows: from the column that is
# filled (mM first), the other one through the molar mass.
cm, cp, cb = [], [], []
for r in d.itertuples():
    mw = r.MW if pd.notna(r.MW) and r.MW > 0 else None
    if r.source_block in MINED:
        a, b, basis = conc_convert(r.conc_value, r.conc_unit, mw)
    else:
        a = r.Operating_Concentration_mM if pd.notna(r.Operating_Concentration_mM) else None
        b = r.Operating_Concentration_ppm if pd.notna(r.Operating_Concentration_ppm) else None
        basis = "molar" if a is not None else ("mass" if b is not None else "no_value")
        if a is None and b is not None and mw:
            a = b / mw
        if b is None and a is not None and mw:
            b = a * mw
    cm.append(a)
    cp.append(b)
    cb.append(basis)
d["conc_mM"] = pd.Series(cm, dtype=float).round(8)
d["conc_ppm"] = pd.Series(cp, dtype=float).round(6)
d["conc_basis"] = cb
sel = d.source_block.isin(MINED)
d.loc[sel & d.conc_basis.eq("molar"), "Operating_Concentration_mM"] = d.conc_mM
d.loc[sel & d.conc_basis.isin(["mass", "percent_wv", "percent_w_density1", "percent_unstated_density1"]),
      "Operating_Concentration_ppm"] = d.conc_ppm

med = {s: medium_parse(s) for s in d.AggressiveComponent.unique()}
d["medium_family"] = d.AggressiveComponent.map(lambda s: med[s][0])
d["medium_conc_M"] = d.AggressiveComponent.map(lambda s: med[s][1]).astype(float)
d["medium_conc_basis"] = d.AggressiveComponent.map(lambda s: med[s][2])
d["medium_mixed"] = d.AggressiveComponent.map(lambda s: med[s][3])
# alloy_family: a coarse family read from the substrate strings (tools/v2_harmonize.py; plain misassignments
# corrected on 2026-11-25). The class of a material for the experiments is its base metal (BaseMaterial).
d["alloy_family"] = [alloy_family(b, a, s, g) for b, a, s, g in
                     zip(d.BaseMaterial, d.Alloy, d.substrate_as_reported, d.material_designation)]

# flags for the open scope questions: a user of the data, or a later decision, can
# filter on them. They do not change a value.
flags = [[] for _ in range(len(d))]


def flag(mask, name):
    for i in np.flatnonzero(np.asarray(mask)):
        flags[i].append(name)


flag(d.IE < 0, "negative_ie")
flag((d.conc_basis == "no_value") & (d.application == "in_solution"), "no_concentration")
flag(d.conc_basis == "unit_not_convertible", "conc_unit_not_convertible")
flag(d.inchikey == "", "no_structure")
flag(d.net_charge.fillna(0) != 0, "charged_smiles")
flag(d.paper_inconsistent != "", "paper_inconsistent")
flag(sel & d.Method.isin(["other", ""]), "method_other")
flag(sel & d.other_condition.str.startswith("steel embedded in concrete"), "steel_in_concrete")
# retracted papers are out. Their rows stay in the table, flagged, outside the default filter.
# The list recheck/retracted.csv (DOI, where the notice was seen) decides, for every block; a retraction that an
# agent noted for a mined paper and the list lacks stops the build.
RETRACTED = set(pd.read_csv(HERE / "retracted.csv", dtype=str, keep_default_na=False).DOI.str.lower())
_noted = {str(plan.resolved_doi[s]).lower() for s in set(d._slug[sel]) if RETRACT.search(pnote.get(s, ""))}
assert _noted <= RETRACTED, f"retraction noted by an agent but not in retracted.csv: {sorted(_noted - RETRACTED)}"
no_answer = sorted(set(mv.slug[mv.kid == ""]) - set(pnote))
assert not no_answer, f"mined papers without an agent's answer file (retractions could be missed): {no_answer[:5]}"
d["_retracted"] = d.DOI.str.lower().isin(RETRACTED)
flag(d["_retracted"], "retraction_noted")
flag(d["_layer_on_steel"], "layer_on_steel")
flag(sel & (d.IUPAC + " " + d.other_condition).str.contains(r"expired|tablet|syrup|capsule|ampoule", case=False),
     "drug_product")
# added 2026-11-23: polymers and values with a second additive are flagged.
# Both flags are name-based and want a look by a chemist: POLYMER also marks coordination polymers and ethoxylates.
POLYMER = re.compile(r"\bpoly|polymer|oligomer|chitosan|cellulose|dextran|dextrin|glucomannan|starch|\bgum\b|pectin|alginate|alginic|"
                     r"carrageenan|\bPEG\b|\bPVP\b|\bPVA\b|lignin|gelatin|xanthan|\bguar\b|inulin|hyaluron|protein|casein|albumin", re.I)
# 2026-12-02 (found by the stereo run): three rows of the ExCorr block are polymers under the systematic name of
# PubChem's fragment, which the name pattern does not read (chitosan: locators "CS-1 = 10 ppm" and "Chitosan 7,5g/L";
# alginic acid: "Alginic acid 0,05M"). They get both flags like the rows named Chitosan.
POLYMER_ROWS = {"0417-00", "0417-01", "0417-02", "0417-03", "0417-04", "0417-05", "0422-00"}  # 0417-01..04: untested rows of the same structure
assert POLYMER_ROWS <= set(d.sample_id.astype(str)), "POLYMER_ROWS names rows the build does not have"
_polymer_rows = d.sample_id.astype(str).isin(POLYMER_ROWS)
flag(d.IUPAC.fillna("").astype(str).str.contains(POLYMER) | _polymer_rows, "polymer_name")
flag(d.other_condition.fillna("").astype(str).str.contains("with synergist", case=False), "second_additive")
# polymers without a defined chain length are out. polymer_review.csv lists the names that read
# like polymers with a proposal (out / keep / review) and a column for the chemist's decision; a filled decision
# wins over the proposal. Only "out" leaves the default filter.
_pr = pd.read_csv(HERE / "polymer_review.csv", dtype=str, keep_default_na=False)
_out = set(_pr.name[np.where(_pr.decision.str.strip() != "", _pr.decision.str.strip(), _pr.proposal) == "out"])
d["_polymer_out"] = d.IUPAC.fillna("").astype(str).isin(_out) | _polymer_rows
flag(d["_polymer_out"], "polymer_undefined")
_fo = FC[FC.action == "out"].drop_duplicates("sample_id").set_index("sample_id").rule
d["_final_out"] = d.sample_id.astype(str).isin(_fo.index)
for _r in sorted(set(_fo)):
    flag(d.sample_id.astype(str).map(_fo).eq(_r), f"out_{_r}")
flag(d.value_from_figure == "yes", "value_from_figure")
flag(d.method_label_risk != "", "method_label_risk")
# efficiencies that the source does not print and that were computed: in the ExCorr
# blocks the recheck names the computation in the locator ("IE computed with Eq. 7", "IE not printed, derived with
# Eq. 10", "jcorr 0.59 vs blank 1.08", "anodic current 1.2e-4 vs NaCl 3.6e-3") or in the IE entry of `changes`
# ("= 100(1 - 132/(1448+254))", "IE = 1 - V/V_blank"); in the mined blocks the efficiency is listed in
# `inferred_fields` (`ie_percent`: the 107 values of the Delft screen, computed from its polarisation resistances).
_xb = d.source_block.isin(["excorr_v1", "excorr_added", "cordata"])
_loc = d.locator.fillna("").astype(str)
_iech = d.changes.fillna("").astype(str).str.extract(r"(IE: [^\]]*\])", expand=False).fillna("")
_iec = (_xb & ~_loc.str.contains(r"^(?:whole article )?searched", case=False)
        & (_loc.str.contains(r"IE computed|computed with|derived with|IE not printed|efficiency not printed|reproduced by Table",
                             case=False)
           | _loc.str.contains(r"\d[\d.e+-]*\s*(?:\S+\s*){0,2}\)?\s*vs\.?\s+(?:the\s+)?(?:blank|nacl|standard|uninhibited|[\d.]+)",
                               case=False)
           | _iech.str.contains(r"comput|100 ?\(1 ?-|IE ?= ?\(?1 ?-|vs\.? (?:the )?(?:blank|standard|nacl)", case=False)))
_iec |= d.inferred_fields.fillna("").astype(str).str.contains(r"\bie_percent\b")
# material pass (part 2): efficiencies the reading finds computed, not printed (row_fixes.csv, field ie_computed)
_iec_mp = d.sample_id.astype(str).isin(rf_iec)
assert not (_iec_mp & _iec).any(), "row_fixes.csv: ie_computed for a row that has the flag already"
_iec |= _iec_mp
flag(_iec, "ie_computed")
# editorial notices other than retractions (recheck/editorial_notices.csv: DOI, type, notice_DOI). The rows stay in
# the default filter; the flag names the type of the notice.
EDN = pd.read_csv(HERE / "editorial_notices.csv", dtype=str, keep_default_na=False)
assert set(EDN.type) <= {"expression_of_concern"}, set(EDN.type)
assert not set(EDN.DOI.str.lower()) & RETRACTED, "a DOI in editorial_notices.csv and in retracted.csv"
for _t, _g in EDN.groupby("type"):
    flag(d.DOI.str.lower().isin(set(_g.DOI.str.lower())), _t)
flag(d["_stereo_assumed"], "stereo_assumed")
flag((d["_stereo_status"] == "mixture") | (d["_stereo_mix_part"] == "stated"), "stereo_mixture")
flag((d["_stereo_status"] == "assumed_mixture") | (d["_stereo_mix_part"] == "presumed"), "stereo_presumed_mixture")
flag(d["_stereo_status"] == "not_stated", "stereo_not_stated")
flag(d["_stereo_status"] == "unclear", "stereo_unclear")
d["scope_flags"] = [";".join(f) for f in flags]

# Mined rows that repeat in every field (7 in all) are left alone: the agents already took table duplicates out,
# and what is left are replicate runs the paper prints (e.g. the centre points of a response-surface design).
# value_ok: a valid value of any application class (the old meaning of default_filter).
_valid_but_retraction = (d.verdict.isin(KEEP) & (d.duplicate_of == "") & ~d["_polymer_out"] & ~d["_final_out"]
                         & (d.ie_quantity == "percent_efficiency_as_reported") & (d.inchikey != "") & d.IE.notna())
d["value_ok"] = _valid_but_retraction & ~d["_retracted"]
# default_filter: one compound dissolved in the test medium, on a bare metal.
# Rows with a second additive leave it (they stay value_ok): the mined blocks never took mixtures, so the scope is
# the same in every block.
d["_second_additive"] = d.scope_flags.str.split(";").map(lambda f: "second_additive" in f)
d["default_filter"] = (d.value_ok & (d.application == "in_solution") & (d.substrate_kind == "bare_metal")
                       & ~d["_second_additive"])
# Values that two papers print alike: a duplicate publication, or a table quoted without saying so.
# Candidates share compound_key, base metal, medium family,
# concentration (log10 mM to 0.01) and the efficiency rounded to a whole number, for efficiencies strictly between 0
# and 99.9. A candidate counts for a pair of papers where
# - the two efficiencies agree at the precision of the coarser of the two values (a whole number is taken as printed
#   to the unit; some papers print one table rounded and another not), but never finer than 0.1; where they agree
#   only after rounding to a whole number (one paper prints 76, the other 76.5), the method must agree too;
# - the two rows do not contradict each other in temperature (more than 3 K apart) or in the strength of the medium
#   (more than 5 % apart; an empty field contradicts nothing).
# A pair with at least three such values is a repeat. The method is not compared for exact matches, because the
# agents of two papers can label one printed value differently. The domain is every valid value including those of
# retracted papers. Which paper is the earlier: the publication year (Crossref or Mendeley record of the paper, else
# the year of its rows); in the same year the publication date (Mendeley date or Crossref record, to the day where
# both have one), else the year and month in an Elsevier PII DOI; where nothing decides, the DOI that sorts first is
# taken as the earlier and the pair says "undecided". The rows of the later paper are marked: `repeats_values_of`
# names the earliest paper they repeat, the flag is `repeats_other_paper`.
_u = d[_valid_but_retraction & (d.IE > 0) & (d.IE < 99.9) & d.conc_mM.notna() & (d.conc_mM > 0) & (d.DOI != "")]


def _decimals(x):
    s = f"{round(float(x), 3):.3f}".rstrip("0")
    return len(s.split(".")[1]) if "." in s else 0


def _round_half_up(x, nd):
    f = 10 ** nd
    return np.floor(x * f + 0.5 + 1e-9) / f


_k = pd.DataFrame({"paper": _u.DOI.str.lower(), "T": _u.Temperatue_Celsius, "mc": _u.medium_conc_M, "IE": _u.IE,
                   "meth": _u.Method,
                   "key": (_u.compound_key + "|" + _u.BaseMaterial + "|" + _u.medium_family + "|"
                           + np.log10(_u.conc_mM).round(2).astype(str) + "|"
                           + np.floor(_u.IE + 0.5 + 1e-9).astype(int).astype(str))}, index=_u.index)
_k = _k[_k.key.map(_k.groupby("key").paper.nunique()) > 1]


def _compatible(r, s):
    if pd.notna(r.T) and pd.notna(s.T) and abs(r.T - s.T) > 3:
        return False
    if pd.notna(r.mc) and pd.notna(s.mc) and abs(r.mc - s.mc) > 0.05 * max(r.mc, s.mc):
        return False
    nd = min(_decimals(r.IE), _decimals(s.IE), 1)      # never finer than 0.1 (the rule of the first version)
    if _round_half_up(r.IE, nd) != _round_half_up(s.IE, nd):
        return False
    same_at_01 = _round_half_up(r.IE, 1) == _round_half_up(s.IE, 1)
    return same_at_01 or r.meth == s.meth


_pairs, _hits = {}, {}         # (paper a, paper b) -> shared keys; (paper a, paper b) -> row indices of each side
for _key, _g in _k.groupby("key"):
    _rs = list(_g.itertuples())
    for _r in _rs:
        for _s in _rs:
            if _r.paper < _s.paper and _compatible(_r, _s):
                # a shared value: the key and the value of the first paper (two values of one paper that fall in one
                # whole-number bucket count twice)
                _pairs.setdefault((_r.paper, _s.paper), set()).add((_key, round(float(_r.IE), 1)))
                _hits.setdefault((_r.paper, _s.paper), set()).update([_r.Index, _s.Index])

# the date of a paper: (year, month, day) as far as known
_MD = {}
for _dd, _dt in zip(plan.resolved_doi.astype(str).str.lower(), plan.get("mendeley_date", pd.Series(dtype=str)).astype(str)):
    _m = re.match(r"^(\d{4})(?:-(\d{2}))?(?:-(\d{2}))?$", _dt.strip())
    if _m:
        _MD.setdefault(_dd, tuple(int(v) for v in _m.groups() if v))
_row_year = d[d.DOI != ""].assign(_l=d.DOI.str.lower()).groupby("_l").Year.agg(
    lambda s: s.dropna().mode().min() if s.notna().any() else np.nan)
_mined_year = d[sel & (d.DOI != "")].assign(_l=d.DOI.str.lower()).groupby("_l").Year.min()


def _pdate(p):
    """(year, (month, day) or None, source of the month): the year from the mined rows (Mendeley/Crossref), else
    Crossref, else the Mendeley date, else the rows; the month from the Mendeley date or Crossref."""
    cands = [CR_DATE.get(p), _MD.get(p)]
    y = _mined_year.get(p, np.nan)
    if pd.isna(y):
        y = next((c[0] for c in cands if c), _row_year.get(p, np.nan))
    md = next((c[1:] for c in (_MD.get(p), CR_DATE.get(p)) if c and len(c) > 1 and c[0] == y), None)
    return (None if pd.isna(y) else int(y)), md


_PII = re.compile(r"^10\.1016/j\.[a-z0-9]+\.(\d{4})\.(\d{2})\.\d+$")


def _order(a, b):
    """(earlier, later, basis)."""
    (ya, ma), (yb, mb) = _pdate(a), _pdate(b)
    if ya is not None and yb is not None and ya != yb:
        return (a, b, "year") if ya < yb else (b, a, "year")
    if ya is not None and ya == yb and ma and mb:
        n = min(len(ma), len(mb))
        if ma[:n] != mb[:n]:
            return (a, b, "publication date") if ma[:n] < mb[:n] else (b, a, "publication date")
    pa, pb = _PII.match(a), _PII.match(b)
    if pa and pb and pa.groups() != pb.groups() and (ya is None or yb is None or ya == yb):
        return (a, b, "Elsevier PII") if pa.groups() < pb.groups() else (b, a, "Elsevier PII")
    return a, b, "undecided (DOI order)"


# decisions read in the papers (recheck/repeat_pair_decisions.csv: earlier, later, extra rows of the later paper that
# repeat values the rule cannot see, evidence): they fix the order of a pair and add rows; a decided pair the rule does
# not find stops the build
RPD = pd.read_csv(HERE / "repeat_pair_decisions.csv", dtype=str, keep_default_na=False)
_dec = {frozenset((r.earlier.lower(), r.later.lower())): r for r in RPD.itertuples()}
_ids_at = dict(zip(d.sample_id.astype(str), d.index))
_rep = {}                      # row index -> candidate earlier papers
repeat_pairs = []
_found = set()
for (_a, _b), _keys in sorted(_pairs.items()):
    if len(_keys) < 3 and frozenset((_a, _b)) not in _dec:      # a decided pair counts with fewer shared values
        continue
    _early, _late, _basis = _order(_a, _b)
    _dr = _dec.get(frozenset((_a, _b)))
    if _dr is not None:
        _found.add(frozenset((_a, _b)))
        _early, _late, _basis = _dr.earlier.lower(), _dr.later.lower(), "decided (repeat_pair_decisions.csv)"
        _extra = [s for s in _dr.extra_later_rows.split(";") if s]
        assert all(s in _ids_at and d.at[_ids_at[s], "DOI"].lower() == _late for s in _extra), \
            f"repeat_pair_decisions.csv: rows not of {_late}: {_extra}"
        for _s in _extra:
            _rep.setdefault(_ids_at[_s], set()).add(_early)
        _keys = set(_keys) | {("listed", _s) for _s in _extra}
    repeat_pairs.append(dict(earlier=_early, later=_late, shared_values=len(_keys),
                             year_earlier=_pdate(_early)[0] or "", year_later=_pdate(_late)[0] or "", order=_basis))
    for _i in _hits[(_a, _b)]:
        if _k.at[_i, "paper"] == _late:
            _rep.setdefault(_i, set()).add(_early)
# Values outside the window of the search (IE <= 0 or IE >= 99.9) do not establish a pair, because unrelated papers
# share such values by chance. Inside an established pair they are repeats like the others: a row of the later paper
# with such a value, the same key and compatible conditions as a row of the earlier paper is marked too.
_uw = d[_valid_but_retraction & d.IE.notna() & ~((d.IE > 0) & (d.IE < 99.9)) & d.conc_mM.notna() & (d.conc_mM > 0)
        & (d.DOI != "")]
_kw = pd.DataFrame({"paper": _uw.DOI.str.lower(), "T": _uw.Temperatue_Celsius, "mc": _uw.medium_conc_M, "IE": _uw.IE,
                    "meth": _uw.Method,
                    "key": (_uw.compound_key + "|" + _uw.BaseMaterial + "|" + _uw.medium_family + "|"
                            + np.log10(_uw.conc_mM).round(2).astype(str) + "|"
                            + np.floor(_uw.IE + 0.5 + 1e-9).astype(int).astype(str))}, index=_uw.index)
_el = {(p["earlier"], p["later"]) for p in repeat_pairs}
_n_window = 0
for _key, _g in _kw.groupby("key"):
    if _g.paper.nunique() < 2:
        continue
    _rs = list(_g.itertuples())
    for _r in _rs:
        for _s in _rs:
            if (_r.paper, _s.paper) in _el and _compatible(_r, _s):      # _r of the earlier, _s of the later paper
                if _r.paper not in _rep.get(_s.Index, set()):
                    _n_window += 1
                _rep.setdefault(_s.Index, set()).add(_r.paper)
print("repeated values outside the search window (IE <= 0 or >= 99.9), marked inside established pairs:", _n_window)
assert set(_dec) <= _found, f"repeat_pair_decisions.csv names pairs the rule does not find: {[sorted(p) for p in set(_dec) - _found]}"
_doi_of = {t.lower(): t for t in d.DOI[d.DOI != ""]}
_later_of = {(p["earlier"], p["later"]) for p in repeat_pairs}
# among the earlier papers a row repeats, one that is itself the later paper of another of them does not count
for _i, _ps in _rep.items():
    _keep = {p for p in _ps if not any((q, p) in _later_of for q in _ps)}
    _rep[_i] = _keep or _ps
_rank ={p["earlier"]: i for i, p in enumerate(sorted(repeat_pairs, key=lambda p: (_pdate(p["earlier"])[0] or 9999,
                                                                                  _pdate(p["earlier"])[1] or (99,),
                                                                                  p["earlier"])))}
d["repeats_values_of"] = ""
for _i, _ps in _rep.items():
    d.at[_i, "repeats_values_of"] = _doi_of[min(_ps, key=lambda t: _rank[t])]
for _i in np.flatnonzero((d.repeats_values_of != "").values):
    flags[_i].append("repeats_other_paper")
d["scope_flags"] = [";".join(f) for f in flags]
d["ref_authors"] = np.where(sel, d._authors, "")
d["mined_run"] = d._run
COLS = ["sample_id", "source_block", "verdict", "check_level", "value_ok", "default_filter", "duplicate_of", "scope_flags",
        "ie_quantity", "IUPAC", "CAS", "SMILES", "isomeric_SMILES", "inchikey", "inchikey_skeleton", "compound_key",
        "active_metal", "MW", "net_charge", "inhibitor_class", "compound_index",
        "BaseMaterial", "Alloy", "alloy_family", "substrate_as_reported", "material_designation", "material_temper",
        "material_form", "material_composition", "material_processing", "material_heat_treatment",
        "surface_abrasion", "surface_polish", "surface_cleaning", "surface_finish_excorr", "surface_treatment_excorr",
        "Method", "AggressiveComponent", "medium_family", "medium_conc_M", "medium_conc_basis", "medium_mixed", "pH",
        "Temperatue_Celsius", "duration_h", "conc_value", "conc_unit", "Operating_Concentration_mM",
        "Operating_Concentration_ppm", "conc_mM", "conc_ppm", "conc_basis", "other_condition",
        "application", "substrate_kind", "coating", "application_dose", "aeration", "stirring",
        "reference_electrode", "electrolyte_volume_mL", "exposed_area_cm2",
        "IE", "reference_value", "inhibited_value",
        "DOI", "References", "ref_authors", "Year", "Journal", "repeats_values_of",
        "source_ref", "locator", "value_status", "changes", "paper_inconsistent", "suspicions", "inferred_fields",
        "inferred_reason", "inferred_assessed", "value_from_figure", "method_label_risk", "cordata_mid",
        "mendeley_data_ids", "mined_run", "p_value_ok", "p_identity_ok", "material_json"]
out = d[COLS].copy()
out["Year"] = out.Year.astype("Int64")
out["check_level"] = out.check_level.astype("Int64")
out["net_charge"] = out.net_charge.astype("Int64")
# MILES (2026-11-25): written by tools/miles_writer.py from the final values of the row, after every correction,
# never by hand; the last column; empty where the writer gives none (rows outside the default filter, BaseMaterial
# not a metal)
# Only for rows of the default filter: the notation has no field for a film, a coating, a matrix, a
# vapour phase, a second additive, a coated specimen or a couple, so for the other valid rows the string would
# describe another test (no compound for films and coatings, the compound alone for a mixture). The writer selects by
# its column value_ok; it is given default_filter in that column.
_miles, _miles_notes = miles_writer.miles_strings(out.assign(value_ok=out.default_filter))
out["MILES"] = _miles.fillna("").astype(str).values
miles_cov = miles_writer.coverage(_miles_notes, out.source_block)
OUT.mkdir(parents=True, exist_ok=True)
out.to_parquet(OUT / "excorr_v2_0.parquet", index=False)
out.drop(columns=["material_json"]).to_csv(OUT / "excorr_v2_0.csv", index=False, encoding="utf-8")  # JSON: parquet only

# ---------------------------------------------------------------------------------------------- side tables
# Which rows each count uses: `ok` = value_ok (every valid value, of any application class), `use` = default_filter
# (one compound dissolved in the test medium, on a bare metal). The molecule table lists the structures of the valid
# values with both counts; the paper table counts all rows, the valid ones and the default ones.
ok = out[out.value_ok]
use = out[out.default_filter]
mol = ok.groupby("inchikey").agg(
    isomeric_SMILES=("isomeric_SMILES", "first"),
    name=("IUPAC", lambda s: s[s != ""].mode().iat[0] if (s != "").any() else ""),
    inchikey_skeleton=("inchikey_skeleton", "first"), compound_key=("compound_key", "first"),
    active_metal=("active_metal", "first"), MW=("MW", "first"), inhibitor_class=("inhibitor_class", "first"),
    n_values=("sample_id", "size"), n_default=("default_filter", "sum"), n_papers=("DOI", "nunique"),
    bases=("BaseMaterial", lambda s: ";".join(sorted(set(s) - {""}))),
    blocks=("source_block", lambda s: ";".join(sorted(set(s))))).reset_index()
mol.to_csv(OUT / "molecules_v2_0.csv", index=False, encoding="utf-8")
mol.to_parquet(OUT / "molecules_v2_0.parquet", index=False)
pap = out.groupby("DOI").agg(
    title=("References", "first"), authors=("ref_authors", "first"), year=("Year", "first"), journal=("Journal", "first"),
    blocks=("source_block", lambda s: ";".join(sorted(set(s)))), n_rows=("sample_id", "size"),
    n_value_ok=("value_ok", "sum"), n_default=("default_filter", "sum"),
    n_compounds=("compound_key", lambda s: s[s != ""].nunique()),
    repeats_values_of=("repeats_values_of", lambda s: ";".join(sorted(set(s) - {""}))),
    bases=("BaseMaterial", lambda s: ";".join(sorted(set(s) - {""})))).reset_index()
# The reference field of the ExCorr 1 and CORDATA blocks holds the author list, not the title. For the papers held
# only through those blocks the title, and the authors, come from Crossref (recheck/paper_titles.csv, written by
# tools/paper_titles.py); the author list of the block is kept as `authors` where Crossref gives none.
_pt = HERE / "paper_titles.csv"
if _pt.exists():
    _t = pd.read_csv(_pt, dtype=str, keep_default_na=False)
    _t = _t[_t.status == "ok"].drop_duplicates("DOI").set_index("DOI")
    _not_mined = ~pap.blocks.str.contains("mined") & pap.DOI.str.lower().isin(_t.index)
    _low = pap.DOI.str.lower()
    pap["authors"] = np.where(_not_mined, [(_t.authors.get(k, "") or r) for k, r in zip(_low, pap.title)], pap.authors)
    pap["title"] = np.where(_not_mined, _low.map(_t.title), pap.title)
    print("papers of the ExCorr 1 and CORDATA blocks with a title from Crossref:", int(_not_mined.sum()), "of",
          int((~pap.blocks.str.contains("mined")).sum()))
pap.to_csv(OUT / "papers_v2_0.csv", index=False, encoding="utf-8")
pd.DataFrame(repeat_pairs, columns=["earlier", "later", "shared_values", "year_earlier", "year_later", "order"]).to_csv(
    OUT / "repeated_values_pairs_v2_0.csv", index=False, encoding="utf-8")
# material and setup entries of all blocks (material pass of 2026-11-25): one table each, materials_v2_0.csv and
# setup_v2_0.csv (before: materials_mined_v2_0.csv, setup_mined_v2_0.csv, mined block only). `reading` says which
# reading wrote the entry (mined: the Opus stage of the mined blocks; material_pass: the reading of the ExCorr blocks),
# `blocks` the source blocks of the rows of that paper in that reading. The entries of the material pass keep their
# numbers (`material`, `setup`), which row_links.csv of the material pass names per row.
_blocks_mined = d[d.source_block.isin(MINED)].groupby("_slug").source_block.agg(lambda s: ";".join(sorted(set(s))))
_m_all = [mats.assign(DOI=mats.slug.map(plan.resolved_doi), reading="mined", blocks=mats.slug.map(_blocks_mined).fillna(""))]
_s_all = [sets.assign(DOI=sets.slug.map(plan.resolved_doi), reading="mined", blocks=sets.slug.map(_blocks_mined).fillna(""))]
if mp_on:
    _lb = mp_links.assign(b=mp_links.sample_id.map(d.set_index("sample_id").source_block))
    _blocks_mp = _lb.groupby("slug").b.agg(lambda s: ";".join(sorted(set(s))))
    _m_all.append(mp_mats.drop(columns=["composition_full"], errors="ignore").assign(reading="material_pass", blocks=mp_mats.slug.map(_blocks_mp).fillna("")))
    _s_all.append(mp_sets.assign(reading="material_pass", blocks=mp_sets.slug.map(_blocks_mp).fillna("")))
    mp_review.to_csv(OUT / "material_pass_review_v2_0.csv", index=False, encoding="utf-8")
mats_all = pd.concat(_m_all, ignore_index=True).fillna("")
sets_all = pd.concat(_s_all, ignore_index=True).fillna("")
mats_all = mats_all[["reading", "blocks", "DOI"] + [c for c in mats_all.columns if c not in ("reading", "blocks", "DOI")]]
sets_all = sets_all[["reading", "blocks", "DOI"] + [c for c in sets_all.columns if c not in ("reading", "blocks", "DOI")]]
mats_all.to_csv(OUT / "materials_v2_0.csv", index=False, encoding="utf-8")
sets_all.to_csv(OUT / "setup_v2_0.csv", index=False, encoding="utf-8")
# the Mendeley error list over all runs: every Mendeley row of a checked paper with its outcome
mrows = mrows.assign(DOI=mrows.slug.map(plan.resolved_doi))
# count as an error only what is clearly one. `outcome` is the agents' rating; `outcome_lenient`
# is the one the paper and the list of errors use (tools/gong_lenient.py).
mrows = gong_lenient.lenient(mrows, gong_lenient.inferred_map(fv))
mrows.to_csv(OUT / "mendeley_rows_all.csv", index=False, encoding="utf-8")
mrows[mrows.outcome_lenient == "wrong"].to_csv(OUT / "mendeley_errata_all.csv", index=False, encoding="utf-8")
(OUT / "mendeley_rating_v2_0.txt").write_text(gong_lenient.stats(mrows) + "\n", encoding="utf-8")
msets.assign(DOI=msets.slug.map(plan.resolved_doi)).to_csv(OUT / "mendeley_material_all.csv", index=False, encoding="utf-8")
# every value the agents took out, with the reason (for the record; not part of the dataset)
fv[~fv.status.isin(IN)].assign(DOI=lambda t: t.slug.map(plan.resolved_doi)).to_csv(
    OUT / "mined_values_not_included.csv", index=False, encoding="utf-8")


# ---------------------------------------------------------------------------------------------- statistics
def md_table(t):
    t = t.reset_index()
    o = ["| " + " | ".join(str(c) for c in t.columns) + " |", "|" + "---|" * len(t.columns)]
    o += ["| " + " | ".join(str(v) for v in r) + " |" for r in t.itertuples(index=False)]
    return "\n".join(o)


def vc(s, n=15):
    return md_table(s.replace("", "(empty)").value_counts().head(n).rename("rows").to_frame())


fl = use.scope_flags.str.split(";").explode()
_why_not_default = pd.Series(np.select(
    [ok.application != "in_solution", ok.substrate_kind != "bare_metal",
     ok.scope_flags.str.split(";").map(lambda f: "second_additive" in f)],
    ["application not in_solution", "substrate not bare_metal", "second additive"], "in the default filter"), index=ok.index,
    name="reason")


def _counts(t):
    return t.groupby("source_block").agg(rows=("sample_id", "size"), papers=("DOI", "nunique"),
                                         structures=("inchikey", "nunique"), compounds=("compound_key", "nunique"))


S = ["# ExCorr 2.0: statistics", "",
     f"Rows {len(out)}. Valid values (`value_ok`: verdict kept, no duplicate, a percent efficiency, a structure, not "
     f"retracted, no undefined polymer, not taken out by the final corrections) {len(ok)}, of every application class. "
     f"In the default filter (`default_filter`: `value_ok`, compound in the test solution, bare metal, no second "
     f"additive) {len(use)}. Papers (DOIs) {out.DOI[out.DOI != ''].nunique()} in all, {ok.DOI.nunique()} with a valid "
     f"value, {use.DOI.nunique()} in the default filter. Default filter: structures (InChIKey) {use.inchikey.nunique()}, "
     f"compounds (`compound_key`) {use.compound_key.nunique()}, skeletons (`inchikey_skeleton`) "
     f"{use.inchikey_skeleton.nunique()}. Rows that repeat the values of an earlier paper (`repeats_values_of`): "
     f"{int((use.repeats_values_of != '').sum())} in the default filter, in {len(repeat_pairs)} pairs of papers.", "",
     "Each table says which rows it counts: all rows, the valid values (`value_ok`) or the default filter.", "",
     "## All rows: block and verdict", "",
     md_table(pd.crosstab(out.source_block, out.verdict, margins=True)), "",
     "## Valid values: rows, papers, structures and compounds by block", "", md_table(_counts(ok)), "",
     "## Default filter: rows, papers, structures and compounds by block", "", md_table(_counts(use)), "",
     "## Valid values: why a row is not in the default filter (the first reason that applies)", "",
     md_table(pd.crosstab(_why_not_default, ok.source_block, margins=True)), "",
     "## Valid values: application and kind of substrate", "",
     md_table(pd.crosstab(ok.application, ok.substrate_kind, margins=True)), "",
     "## Default filter: base metal by block", "", md_table(pd.crosstab(use.BaseMaterial.replace("", "(empty)"), use.source_block, margins=True)), "",
     "## Default filter: base metal, the class of a material (rows, papers, compounds)", "",
     md_table(use.groupby(use.BaseMaterial.replace("", "(empty)")).agg(
         rows=("sample_id", "size"), papers=("DOI", "nunique"), compounds=("compound_key", "nunique"))
         .sort_values("rows", ascending=False)), "",
     "## Default filter: alloy family (derived from the substrate strings)", "", vc(use.alloy_family, 50), "",
     "## Default filter: method", "", vc(use.Method, 20), "",
     "## Default filter: active metal of the compound (`active_metal`, empty for organic compounds and alkali salts)", "",
     vc(use.active_metal[use.active_metal != ""], 25), "",
     "## All rows: flags that take a row out of the valid values", "",
     vc(out.scope_flags.str.split(";").explode()[lambda t: t.str.match(r"out_|retraction_noted|polymer_undefined")], 20), "",
     "## Default filter: medium family (derived)", "", vc(use.medium_family, 30), "",
     "## Default filter: inhibitor class", "", vc(use.inhibitor_class), "",
     "## Default filter: filled condition fields", "",
     md_table(pd.DataFrame({c: [int(use[c].notna().sum()), f"{use[c].notna().mean():.1%}"] for c in
                            ("IE", "conc_mM", "conc_ppm", "Temperatue_Celsius", "duration_h", "pH", "medium_conc_M")},
                           index=["filled", "share"]).T), "",
     "## Default filter: concentration basis", "", vc(use.conc_basis), "",
     "## Default filter: scope flags (a row can carry several)", "", vc(fl[fl != ""], 30), "",
     "## Default filter: scope flags by block (a row can carry several)", "",
     md_table(pd.crosstab(fl[fl != ""].values, use.source_block.loc[fl[fl != ""].index].values,
                          rownames=["flag"], colnames=["block"], margins=True)), "",
     "## Default filter: IE distribution", "",
     md_table(use.groupby("source_block").IE.describe().round(2)), "",
     "## Default filter: rows per year", "",
     md_table(pd.crosstab((use.Year // 5 * 5).astype("Int64").astype(str).rename("5-year bin from"), use.source_block, margins=True)), "",
     "## Mined block: Opus outcome of the miner's values", "",
     md_table(pd.crosstab(fv.status, fv.why.replace("", "-")).T.assign(total=lambda t: t.sum(axis=1)).sort_values("total", ascending=False).head(25)), "",
     "## Mendeley rows of the checked papers", "",
     f"{len(mrows)} rows in {mrows.slug.nunique()} papers. As rated by the agents: {mrows.outcome.value_counts().to_dict()}", "",
     f"Rated leniently (tools/gong_lenient.py; the rating the list of errors uses): {mrows.outcome_lenient.value_counts().to_dict()}", "",
     "Wrong fields, lenient rating (a row can have several):", "",
     vc(mrows[mrows.outcome_lenient == "wrong"].fields_lenient.str.split(",").explode(), 20), "",
     f"Material sets {len(msets)}: {msets.verdict.value_counts().to_dict()}", ""]
assert (d.sample_id.values == out.sample_id.values).all()
_ss = pd.Series(d["_stereo_status"].values, index=out.index)
_sv = pd.DataFrame({"rows": _ss.value_counts(), "valid": _ss[out.value_ok].value_counts(),
                    "default filter": _ss[out.default_filter].value_counts()}).reindex(STEREO_VALUES).fillna(0).astype(int)
_sf = {k: f"`{STEREO_FLAGS[k]}`" if k in STEREO_FLAGS else "none" for k in STEREO_VALUES}
_sf["no_structure"] = "none (`no_structure` is set)"
stereo_counts = "\n".join(["| status in `stereo_v2_0.csv` | flag in `scope_flags` | rows | valid | default filter |", "|---|---|---|---|---|"]
                          + [f"| `{k}` | {_sf[k]} | {r.rows} | {r.valid} | {r['default filter']} |" for k, r in _sv.iterrows()])
stereo_assumed_open = int((d["_stereo_assumed"] & (d["_stereo_status"] != "assumed")).sum())
S += ["", "## Stereochemistry", "", stereo_counts, "",
      f"Rows with the flag `stereo_assumed`: {int(d['_stereo_assumed'].sum())}, of them {stereo_assumed_open} with a second "
      "stereo flag (an assumed element in a structure that stays open elsewhere).", ""]
(OUT / "STATS_v2_0.md").write_text("\n".join(S), encoding="utf-8")
# side tables of the stereo step: per row with a stereo element (stereo_v2_0.csv) and per paper, structure and name
# (stereo_entries_v2_0.csv, as written by stereo/stereo_resolve.py; its canonical_SMILES is SMILES_as_recorded here)
_stt = pd.DataFrame({"sample_id": out.sample_id.values, "stereo_status": _ss.values,
                     "configuration_assumed": np.where(d["_stereo_assumed"].values, "yes", ""),
                     "stereo_basis": d["_stereo_basis"].values, "stereo_entry": d["_stereo_entry"].values,
                     "isomeric_SMILES": out.isomeric_SMILES.fillna("").values,
                     "SMILES_as_recorded": d["_smiles_recorded"].values})
_mixflag = {"stated": "stereo_mixture", "presumed": "stereo_presumed_mixture", "": ""}
_want = [";".join(x for x in (("stereo_assumed" if a else ""), _mixflag[m], ("" if s == "assumed" else STEREO_FLAGS.get(s, ""))) if x)
         for a, m, s in zip(d["_stereo_assumed"].values, d["_stereo_mix_part"].values, _ss.values)]
stereo_mix_open = int((d["_stereo_mix_part"] != "").sum())
assert (pd.Series(_want, index=out.index) == out.scope_flags.str.split(";").map(
    lambda f: ";".join(x for x in f if x.startswith("stereo_")))).all(), "stereo flags and stereo table disagree"
_stt = _stt[~_stt.stereo_status.isin(["none_possible", "no_structure"])]
_stt.to_csv(OUT / "stereo_v2_0.csv", index=False, encoding="utf-8", lineterminator="\n")
# the entries table with the column names of this layout; the structures in the canonical form of this build
_ent = pd.read_csv(STEREO / "stereo_entries_v2_0.csv", dtype=str, keep_default_na=False)
assert list(_ent.columns) == ["entry", "DOI", "canonical_SMILES", "name", "rows", "stereo_SMILES", "stereo_status",
                              "stereo_basis", "stereo_evidence"], list(_ent.columns)
_ent["stereo_SMILES"] = [mol_info(s)["canonical_SMILES"] or s for s in _ent.stereo_SMILES]
_ent.rename(columns={"canonical_SMILES": "SMILES_as_recorded", "stereo_SMILES": "isomeric_SMILES"}).to_csv(
    OUT / "stereo_entries_v2_0.csv", index=False, encoding="utf-8", lineterminator=chr(10))

nb = use.source_block.value_counts()
nk = ok.source_block.value_counts()
BLOCK_ORDER = ["excorr_v1", "excorr_added", "cordata", "mined", "mined_search"]
# rows and papers per block with a material entry, a printed composition, a setup entry (all blocks alike)
_has = pd.DataFrame({"material entry": d.material_json.fillna("") != "", "printed composition": d.material_composition.fillna("") != "",
                     "setup entry": d._setup.astype(bool)})
MATSET = md_table(pd.DataFrame({
    f"{k} ({w})": [(int((_has[k] & (d.source_block == b)).sum()) if w == "rows" else
                    int(d.DOI[_has[k] & (d.source_block == b)].str.lower().nunique())) for b in BLOCK_ORDER]
    for k in _has.columns for w in ("rows", "papers")}, index=pd.Index(BLOCK_ORDER, name="block")).assign(
    **{"rows": [int((d.source_block == b).sum()) for b in BLOCK_ORDER]})[
    ["rows"] + [f"{k} ({w})" for k in _has.columns for w in ("rows", "papers")]])
_mc = miles_cov.T
_mc_rows = ["all"] + [b for b in BLOCK_ORDER if b in _mc.index]
MILES_COV = md_table(pd.DataFrame(
    {"rows": _mc.loc[_mc_rows, "rows"].astype(int), "with a string": _mc.loc[_mc_rows, "string"].astype(int),
     **{f"{lab} (share)": (_mc.loc[_mc_rows, f"{f}_share"] * 100).round(1).astype(str) + " %" for f, lab in
        (("ID", "ID"), ("EC", "EC"), ("ELm_smiles", "medium SMILES"), ("ELm_M", "medium molarity"),
         ("ELi_M", "compound molarity"), ("ET", "ET"), ("IM", "IM"), ("RE", "RE"), ("SE", "SE"))}},
    index=pd.Index(_mc_rows, name="block")))
_rr = MATPASS / "row_review.csv"
RR_PERSON = int((pd.read_csv(_rr, dtype=str, keep_default_na=False).needs_person == "yes").sum()) if mp_on and _rr.exists() else 0
README = f"""# ExCorr 2.0

Built by `build_v2_0.py` (inputs by hash in `BUILD_STAMP_v2_0.txt`). {len(out)} rows; {len(ok)} valid values
(`value_ok`) from {ok.DOI.nunique()} papers; {len(use)} of them in the default filter, from {use.DOI.nunique()} papers,
with {use.inchikey.nunique()} distinct structures and {use.compound_key.nunique()} compounds (`compound_key`). Numbers
and tables: `STATS_v2_0.md`.

ExCorr, CORDATA and the collection of Gong et al. were used to find papers; the values were then read from the
papers by language models where the paper was available, and a row that was read carries a locator. Rows whose
paper was not available are marked `untested` and are not valid values. How to read the dataset:
`DATASET_GUIDE.md` in the repository. What the last rounds of corrections did: `FINAL_CORRECTIONS.md`.

## Which rows to use

- `value_ok`: a valid value of any application class: verdict usable, no duplicate, a percent efficiency, a
  parsable structure, the paper not retracted, no polymer without a defined chain length, not taken out by the final
  corrections (flags `out_*`).
- `default_filter`: `value_ok`, and one compound dissolved in the test medium on a bare metal
  (`application == "in_solution"`, `substrate_kind == "bare_metal"`, no flag `second_additive`). This is the
  classical inhibitor test and the scope that every block shares. Films formed beforehand, coatings, vapour-phase
  tests, steel in concrete, coated specimens and values measured with a second additive are valid values outside it.
- Rows flagged `repeats_other_paper` stay in both: the values were published before. Leave them out of anything
  that counts papers as independent (the experiments of the paper do).

## Blocks (`source_block`)

| block | rows | value_ok | default filter | what |
|---|---|---|---|---|
| `excorr_v1` | {int((out.source_block == 'excorr_v1').sum())} | {int(nk.get('excorr_v1', 0))} | {int(nb.get('excorr_v1', 0))} | rows of ExCorr as released, corrected by the full-text recheck (`recheck/PROTOCOL.md`). Rows the paper does not hold stay, with verdict `not_in_source`, `excluded_recheck` or `duplicate` |
| `excorr_added` | {int((out.source_block == 'excorr_added').sum())} | {int(nk.get('excorr_added', 0))} | {int(nb.get('excorr_added', 0))} | values added during that recheck: the labelled method's value of a rechecked row |
| `cordata` | {int((out.source_block == 'cordata').sum())} | {int(nk.get('cordata', 0))} | {int(nb.get('cordata', 0))} | measurements CORDATA holds and ExCorr lacked, read against their paper (`recheck/PROTOCOL_CORDATA.md`) |
| `mined` | {int((out.source_block == 'mined').sum())} | {int(nk.get('mined', 0))} | {int(nb.get('mined', 0))} | values of {len(old_slugs)} papers behind the Mendeley dataset (Gong, Zhang & Ma 2026, 10.17632/wm65mb6p29.2), mined from the paper and checked table by table by Opus agents (`mendeley/OPUS_PROTOCOL.md`), and {int(out.sample_id.astype(str).str.startswith('K').sum())} values of the coating pass (ids `K...`: a film formed beforehand, a compound in a coating or a matrix, vapour-phase tests; `mendeley/COATING_PROTOCOL.md`). One paper is also in the ExCorr block; its rows there are marked as duplicates (`cross_block_duplicates.csv`) |
| `mined_search` | {int((out.source_block == 'mined_search').sum())} | {int(nk.get('mined_search', 0))} | {int(nb.get('mined_search', 0))} | values of {len(new_slugs)} sources found by a literature search on 2026-11-20 (`screen/new_papers_2026-11-20.csv`: recent papers, among them the magnesium group at Helmholtz-Zentrum Hereon), mined and checked the same way (runs n01, n02). Two sources are read by script: Song et al. 2025 (10.1016/j.corsci.2025.112903, 218 compounds on AZ31, the table of its supplement; run n01x) and the Delft AA2024-T3 screen (dataset 10.4121/4de7f57f-b694-4cf1-b8a5-69c10e865568.v1, 107 compounds; run n03x). The Delft efficiencies are computed from the polarisation resistances of the dataset, IE = 100 (1 - Rp,blank / Rp), and carry `ie_percent` in `inferred_fields` and the flag `ie_computed` |

The first three blocks are the rebuild of release v1_2 with every paper read since (`_excorr_block/`, all v1_2
columns, keyed by `sample_id`).

## Files

| file | what |
|---|---|
| `excorr_v2_0.parquet` / `.csv` | one row per value (the CSV lacks `material_json`); the last column is `MILES` |
| `molecules_v2_0.csv` | one row per structure (InChIKey) of the valid values, with `compound_key`, `active_metal`, the number of valid values (`n_values`) and of default-filter values (`n_default`) |
| `stereo_v2_0.csv`, `stereo_entries_v2_0.csv` | the stereochemistry step (see "Stereochemistry"): per row with a stereo element its status, the basis and the structure as recorded; per paper, structure and name the basis and the quoted evidence |
| `papers_v2_0.csv` | one row per DOI: all rows, valid values (`n_value_ok`), default-filter values (`n_default`), compounds among the valid values, the earlier papers it repeats |
| `repeated_values_pairs_v2_0.csv` | pairs of papers that print at least three values alike (earlier paper, later paper, shared values, years, and what decided which is the earlier: `year`, `publication date`, `Elsevier PII`, or `undecided (DOI order)`) |
| `materials_v2_0.csv`, `setup_v2_0.csv` | material entries (designation, composition, processing, heat treatment, surface preparation) and test setups per paper, all blocks: `reading` = `mined` (the Opus stage of the mined blocks) or `material_pass` (the reading of the ExCorr blocks' papers, numbered entries); `blocks` = the blocks of the paper's rows in that reading{"" if mp_on else " (material pass not in this build: mined entries only)"} |
| `material_pass_review_v2_0.csv` | rows of the ExCorr blocks whose material the material pass reads as another metal or another alloy, or as unclear: what the build did, and what the reading proposes for `BaseMaterial` / `Alloy` (not applied) |
| `mendeley_rows_all.csv`, `mendeley_errata_all.csv`, `mendeley_material_all.csv` | the Mendeley error list: every Mendeley row of the {mrows.slug.nunique()} checked papers with its outcome, the wrong ones, and the material verdicts |
| `mined_values_not_included.csv` | every mined value the agents took out, with the reason |
| `_excorr_block/` | not written by this build: the input `recheck/release/v2_0/_excorr_block/` (the ExCorr block with all its provenance columns, `changes_v1_2.csv`, `CHANGELOG_v1_2.md`) |
| `STATS_v2_0.md`, `BUILD_STAMP_v2_0.txt` | statistics; input hashes |

## Columns

Printed values keep ExCorr's column names: `IUPAC` (the compound name as printed), `SMILES`, `BaseMaterial`, `Alloy`,
`Method`, `AggressiveComponent`, `pH`, `Temperatue_Celsius` (the old spelling), `duration_h`,
`Operating_Concentration_mM`, `Operating_Concentration_ppm`, `IE`, `DOI`, `References`, `Year`, `Journal`.

| column | meaning |
|---|---|
| `sample_id` | ExCorr ids as before (`0019-00`, `0019-A001`, `CD01234`); mined rows `M<paper>-<value>`, literature search `N<paper>-<value>`, values of the coating pass `K<paper>-<value>` |
| `verdict` | `confirmed`, `corrected`, `added_from_source`, `mined_checked`; not for use: `untested` (paper not available), `duplicate`, `not_in_source`, `excluded_recheck`, `suspicious` |
| `check_level` | 3 = read against the paper |
| `value_ok`, `default_filter` | see "Which rows to use" |
| `application`, `substrate_kind`, `coating`, `application_dose` | how the compound meets the metal (`in_solution`, `pre_formed_film`, `in_coating`, `in_matrix`, `vapour_phase`); what the specimen is (`bare_metal`, `coated_metal`, `embedded`, `non_metal`, `galvanic_couple`); the film, coating, matrix or metallic layer in words; for everything but `in_solution` how much of the compound was applied and how. The concentration columns hold the concentration in the test medium only and are empty for everything but `in_solution` |
| `scope_flags` | see below |
| `conc_value`, `conc_unit` | mined block: the concentration as printed |
| `conc_mM`, `conc_ppm`, `conc_basis` | derived for every row: both units through the molar mass of the whole formula. ppm is mg per litre. `conc_basis` says what was printed: `molar`, `mass`, `percent_wv`, `percent_w_density1` and `percent_unstated_density1` (weight percent, or a bare %, converted with density 1), or why nothing was converted |
| `isomeric_SMILES`, `inchikey` | the structure as the canonical SMILES of RDKit, derived from `SMILES`, with the configuration that is known or assumed written in (see "Stereochemistry"), and its InChIKey. The column was named `canonical_SMILES` in the builds before 2026-12-02 |
| `MW`, `net_charge`, `inhibitor_class` | derived from `SMILES` (RDKit); `MW` is the molar mass of the whole formula |
| `compound_key` | the identity of a compound for counting and for grouping: metals disconnected from the structure (a salt written covalently and written as ions are one compound); the pieces of four or more heavy atoms that are not a common inorganic counter-ion (nitrate, sulfate, perchlorate, phosphate, carbonate, sulfite, BF4, PF6), their first InChIKey blocks sorted and joined by "."; if no piece counts (a metal halide or nitrate, a bare ion), the largest piece; then "+" and the metals other than the alkali metals (`active_metal`). Cerium nitrate (`...+Ce`) and zinc nitrate (`...+Zn`) are two compounds; sodium and ammonium nitrate keep the key of nitrate; an organic salt keeps both ions; a metal complex keeps its metal and every ligand. Not told apart: the oxidation state of a metal (Ce(III) and Ce(IV) nitrate), tautomers and drawings InChI does not unify (zinc acetylacetonate as enolate or carbanion). Use it to count and group compounds, with these limits |
| `active_metal` | the metals of the compound other than the alkali metals, element symbols joined by ";" (empty for an organic compound or an alkali or ammonium salt). A metal inside an oxoanion (chromate, molybdate, tungstate, vanadate, permanganate) counts |
| `inchikey_skeleton` | first InChIKey block of the largest fragment, without disconnecting metals (as in earlier builds). It groups salts of different cations under the anion; kept for comparison, not for counting |
| `BaseMaterial` | the base metal, the element of most mass (Fe, Al, Cu, Mg, Zn, Ni, Sn, Ti, Pb, Ag, Co, In, Mo, V, Mn, Li): the class of a material. `other` only for substrates that are not a metal (glass, pyrite, a carbide hardmetal) or whose metal the row does not tell. Brass and bronze are Cu; a zinc or 55 % Al-Zn layer on steel is the metal of the layer where the layer counts (see `layer_on_steel`) |
| `substrate_as_reported`, `alloy_family` | the substrate in the paper's words; a coarse family derived from the substrate strings (mild steel, carbon steel, pipeline / OCTG steel, stainless steel, cast iron, iron, copper, brass, bronze, copper-nickel, Al 2xxx, Mg AZ31, ...). The steel families follow the words of the paper ("mild" or "carbon") unless a grade is named; corrected on 2026-11-25 where plainly wrong |
| `material_*`, `surface_*`, `material_json` | the paper's material entry of the row, in one form for all blocks: in the mined blocks from the Opus stage, in the ExCorr blocks from the material pass (`recheck/mendeley/MATERIAL_PASS_PROTOCOL.md`). `material_composition` is only what the paper prints for its own specimens, as "El value, ... (unit, basis)", basis `measured` (an analysis the paper says it made) or `stated`; never from a grade name. A row whose entry the material pass reads as another base metal gets nothing (`material_pass_review_v2_0.csv`). `surface_finish_excorr`, `surface_treatment_excorr`: ExCorr's own surface columns, kept |
| `Method` | one vocabulary in every block: weight loss, potentiodynamic polarization, impedance, linear polarization resistance, H2 evolution, electrochemical frequency modulation, galvanostatic polarization, electrochemical noise, thermometric, other; in the ExCorr blocks also cyclic polarization, optical inspection, atomic adsorption spectroscopy. The ExCorr labels "gravimetry" and "polarization resistance" are written as "weight loss" and "linear polarization resistance" ({method_relabelled}); empty in {int((out.Method == '').sum())} rows (the paper does not say) |
| `medium_family`, `medium_conc_M`, `medium_conc_basis`, `medium_mixed` | derived from `AggressiveComponent`: the first known component, its molarity (printed, from normality, or from weight percent with an approximate density), and whether a second component is named |
| `other_condition` | further conditions in words (mined block); ExCorr's `ExperimentalDetails` for the other blocks |
| `aeration`, `stirring`, `reference_electrode`, `electrolyte_volume_mL`, `exposed_area_cm2` | the paper's setup entry for the row's method: in the mined blocks where exactly one entry names the method, in the ExCorr blocks the entry the material pass links to the row |
| `DOI`, `Journal` | the DOI of the paper. {doi_repaired} rows of the ExCorr block got another DOI: cut-off ("10.1016") or empty DOIs taken from the result file of the paper the row was read against, and spellings repaired ("doi: ", "0.1016/", full-width characters). Journal names with HTML entities decoded and one spelling per journal. `Year`, `Journal` and `References` of ExCorr rows can be those of the reference ExCorr cited, not of the DOI's paper; an empty `Year` of ExCorr is filled from the Crossref record or the reference string |
| `repeats_values_of` | the DOI of an earlier paper that prints the same values (see the flag `repeats_other_paper`); empty otherwise |
| `source_ref`, `locator` | the result file and value the row comes from; where in the paper |
| `value_status`, `changes` | mined block: what the Opus check did with the miner's value (accepted, corrected, added, included) and which fields it changed. ExCorr block: the recheck verdict and every change |
| `paper_inconsistent` | the paper contradicts itself on this value (the printed value is kept) |
| `inferred_fields`, `inferred_reason`, `inferred_assessed` | fields the paper implies but does not print for this value (room temperature stored as 23.3 C, a condition stated for another test, a value printed as "around 30 C"). `inferred_assessed` = yes: assessed, in the mined and CORDATA blocks and, since the material pass of 2026-11-25, for every row of excorr_v1 and excorr_added the pass read ({int(((out.source_block == 'excorr_v1') & (out.inferred_assessed != 'yes')).sum())} excorr_v1 rows were not read: rows without a paper or taken out) |
| `reference_value`, `inhibited_value` | ExCorr and CORDATA: the quantity of the blank and of the test as the source gives it; in the ExCorr blocks the material pass added the printed blank of impedance rows ("Rct 22.4 ohm cm2") where the column was empty and no doubt of the reading concerns the blank |
| `value_from_figure` | `yes`: the locator names a figure and no table. In the mined blocks such a value is a number printed in the figure (values read off a plot were not taken); in the ExCorr and CORDATA blocks it can be read off a plot |
| `mendeley_data_ids` | Mendeley rows (`Data_ID`) that point to this value |
| `cordata_mid` | the CORDATA measurement that pointed to this value |
| `MILES` | the row in the MILES notation (see below); empty where none is written |

## Material and setup entries per block

{MATSET}

Papers counted by DOI. The ExCorr blocks have entries only from the material pass{"" if mp_on else " (not in this build)"}.

## MILES

The last column, `MILES`, holds the row in MILES format 0.1A as the authors' `milescoder` 0.1.3 writes it
(`MILESCoder.encode`), with four stated differences: the full SMILES (the package cuts at 50 characters and removes
`\` and `%`), plain decimals instead of scientific notation, a content of 1 written `1.0`, and a compound without a
molarity written with empty brackets `[]` (the package writes `[0]`, a false 0 mol/L). Written by
`recheck/tools/miles_writer.py` from the final values of the row, after every correction, never by hand
(`recheck/MILES_ENCODING_NOTES.md`, section "Writer"). A string is written for every row of the default filter whose
`BaseMaterial` is a metal element: {int((out.MILES != "").sum())} rows. The other valid values get none: the notation
has no field for a film, a coating, a matrix, a vapour phase, a coated specimen, a couple or a second additive, so
their string would describe another test (the medium alone with the efficiency for a film, the compound alone with
the efficiency of a mixture). A printed composition is converted to atomic
percent with the base metal as balance (wt%, unstated % and ppm converted; ranges at their midpoint; bounds such as
`<x` left out). The notation holds neither the measuring method nor which compound is the inhibitor: the medium is
written first, the inhibitor after it. The package's own decoder reads back about 59 % of the strings completely;
the failures are the package's (it splits at every `/`, also inside quoted SMILES and reference electrodes such as
`Ag/AgCl`, and skips compounds without a molarity). Further limits: medium names longer than 50 characters are cut,
and the package's cleaning runs numbers of a mixed medium together (`0.1moldm3Na2SO41e-4moldm3Cl-`); a few IDs keep
Cyrillic letters; the single pH slot is read by the package as the final pH, while ours is mostly the pH of the test
solution at the start.

Rows with a string and the share of them that carry a field, per block:

{MILES_COV}

## Stereochemistry

`isomeric_SMILES` carries the configuration of the compound as far as it is known or assumed; there is no separate
stereo column. Scope flags say how far that goes for the row. A row without one of these flags has no stereo
element, or every element is assigned from the source, the name or the paper. Where elements stay open (a mixture,
not stated, unclear), `isomeric_SMILES` leaves them open and keeps what is known of the rest. `stereo_assumed`
marks every row with an element set by an assumption; it stands alone where the structure is fully assigned, and
next to the flag of the open part otherwise ({stereo_assumed_open} rows). Where the centres are a mixture and a
double bond of the same structure is not stated or unclear, the mixture flag stands next to that flag
({stereo_mix_open} rows). The stereo elements counted are tetrahedral
centres (as the InChI algorithm lists them) and double bonds with two arrangements (C=C, C=N, N=N; not those inside
a ring, C=N-H, or a C=N whose carbon carries N-H, O-H or S-H, as in most amidines and guanidines). Axial chirality
and the arrangement of ligands around a metal are not covered.

| flag | status | meaning |
|---|---|---|
| none | `none_possible` | the structure has no such centre and no such double bond |
| none | `specified` | every element is assigned, from the structure of the source, from the name of the row, or from the paper (a name with descriptors, a drawing, a statement, a supplier line, the name of a single stereoisomer) |
| `stereo_assumed` | `assumed` | every element is assigned and at least one of them by an assumption, not from the paper: E for the CH=N of imines, hydrazones and azines and for azo bonds; the larger substituents trans at other double bonds (cis in a fatty chain); the natural form of an amino acid, a sugar or a named natural product; the configuration the compound has elsewhere in the dataset |
| `stereo_mixture` | `mixture` | the paper or the name states a racemate or a mixture of isomers (also the anomers of a reducing sugar); the centres stay open |
| `stereo_presumed_mixture` | `assumed_mixture` | no statement in the paper, but the compound is made without a chiral reagent from achiral or racemic starting materials, or it is sold as the racemate where no form is named: taken as a mixture of the stereoisomers (with one new centre, the racemate); the centres stay open |
| `stereo_not_stated` | `not_stated` | the paper was read and gives no configuration for an open element, and no configuration was assumed for it |
| `stereo_unclear` | `unclear` | not settled: the paper contradicts itself, a drawing with several wedged centres was not turned into a structure, or there is no paper to read |
| `no_structure` | `no_structure` | the row has no structure |

{stereo_counts}

`stereo_v2_0.csv` lists every row whose structure has a stereo element: the status, whether an element is assumed
(`configuration_assumed`), the basis of an added configuration or of a mixture (`stereo_basis`), the entry of `stereo_entries_v2_0.csv` it belongs to (per paper,
structure and name: `SMILES_as_recorded`, `isomeric_SMILES`, the status, the basis and the quoted evidence), and the structure as it was recorded before the step
(`SMILES_as_recorded`; it differs from `isomeric_SMILES` in {stereo_written} rows). `SMILES` is the structure as
recorded and does not carry the added configurations. `inchikey` is the key of `isomeric_SMILES`; `compound_key`
and `inchikey_skeleton` do not distinguish stereoisomers.

The papers were read by language-model agents that chose the structure from a list of stereoisomers or had a name
turned into a structure (OPSIN, PubChem); an independent check of 45 answers against the papers confirmed 42.

## Scope flags

A row can carry several. They mark cases a user may want to treat separately; they do not change a value. Counts in
the default filter are in `STATS_v2_0.md`.

| flag | meaning |
|---|---|
| `paper_inconsistent` | see the column of that name |
| `negative_ie` | IE below 0 (the compound accelerates corrosion) |
| `no_concentration`, `conc_unit_not_convertible` | no concentration printed; a unit without a conversion (vol%, mL/L, normality, per weight of cement) |
| `charged_smiles` | the SMILES has a net charge: an ion whose counter-ion the paper does not name |
| `method_other` | mined block: the efficiency is not from one of the standard methods (SVET, solution analysis, limiting current, ...) |
| `steel_in_concrete` | steel embedded in concrete or mortar, not in solution |
| `drug_product` | name or conditions mention an expired drug, tablet, syrup, capsule or ampoule |
| `polymer_name` | the compound name reads like a polymer (poly..., chitosan, cellulose, ...); name-based, includes coordination polymers and ethoxylates |
| `polymer_undefined` | a polymer or mixture without a defined chain length (`polymer_review.csv`); not `value_ok` |
| `second_additive` | measured together with a second additive ("with synergist ..." in `other_condition`; rows from CORDATA). `value_ok`, outside the default filter |
| `retraction_noted` | the paper is retracted or withdrawn (`retracted.csv`); not `value_ok` |
| `expression_of_concern` | the publisher has issued an expression of concern on the paper (`editorial_notices.csv`); the rows stay valid |
| `repeats_other_paper` | the value stands in an earlier paper as well: same compound (`compound_key`), base metal, medium family, concentration, and efficiency (0 < IE < 99.9) equal at the precision of the coarser paper (a value that agrees only after rounding counts when the method agrees too); no contradiction in temperature or medium strength; at least three such values in the two papers. A duplicate publication or a table quoted without saying so. The earlier paper is the one published first (year, then the date, then the year and month of an Elsevier PII); where nothing decides, the DOI that sorts first, and the pair says `undecided`. Pairs read in the papers are fixed in `recheck/repeat_pair_decisions.csv` (the order, and rows the rule cannot see; the pair says `decided`). `repeats_values_of` names the earlier paper; the pairs are in `repeated_values_pairs_v2_0.csv` |
| `ie_computed` | the source does not print this efficiency: it was computed from printed quantities (by the recheck of ExCorr 1, named in the locator or in `changes`; the 107 Delft values from polarisation resistances) |
| `out_theta`, `out_method`, `out_blank`, `out_isomer`, `out_single` | taken out by the final corrections (`final_corrections.csv`): the value is a surface coverage; the efficiency comes from a quantity that does not follow the corrosion rate; the blank differs from the test in more than the compound; tolyltriazole without the isomer; a single row. Not `value_ok` |
| `layer_on_steel` | galvanised steel, another zinc or zinc-aluminium layer on steel, or tinplate. The base metal is that of the layer; `substrate_kind` is `bare_metal` where the layer is intact in the test and `coated_metal` otherwise, and `coating` says which |
| `value_from_figure`, `method_label_risk` | see the column `value_from_figure`; ExCorr method label known to be unreliable (not yet read) |
| `stereo_assumed`, `stereo_mixture`, `stereo_presumed_mixture`, `stereo_not_stated`, `stereo_unclear` | how far the configuration in `isomeric_SMILES` is known (see "Stereochemistry"): an element is assumed; the open elements are a stated mixture, a presumed mixture, not stated in the paper, or unclear. `stereo_assumed` can stand next to one of the others. The rows stay valid and in the default filter |

## What is not done

- The conditions of the ExCorr rows were read once more by the material pass (2026-11-25; corrections in
  `recheck/mendeley/material_pass/row_fixes.csv`, applied by rule). What the rules leave to a person is in
  `recheck/mendeley/material_pass/row_review.csv` and unchanged: {RR_PERSON} lines (conditions printed for another
  test of the same method family or printed in conflict, ranges, sign cases, blanks of another time, Alloy and
  BaseMaterial). There an ExCorr row can still hold a condition of another test.
- {int((out.verdict == 'untested').sum())} ExCorr rows are `untested`: their paper was not available.
- Some scope questions in `mendeley/OPEN_QUESTIONS.md` are not decided (the list at the end of its section G). There
  the data follow the handling listed as "Now", and the scope flags mark the affected rows where a script can tell.
- The derived columns (`alloy_family`, `medium_*`, `compound_key`, the percent conversions) are rule-based readings.
  They are for grouping and modelling; the printed strings beside them decide.
- The pairs of `repeated_values_pairs_v2_0.csv` were found by rule and were not read in the papers.
- {int((sel & (d.inchikey == '')).sum())} mined rows have no structure (the paper gives none that can be drawn);
  they are not valid values.
- Known limitations found by the last audit (`recheck/AUDIT3_2026-11-25_final_candidate.md`, section B), left in
  the data: the IE sign of CD00532 and CD00533 (10.1016/j.apsusc.2003.10.007) follows the currents, not Table 4 (60.44,
  4.47; on the review list); room temperature stored as 23.3 although an isotherm fit uses 293 K (0683-*, 10 rows);
  composition unit "wt%" where the paper prints "%" (10.1016/j.molstruc.2022.132852, 10.1016/j.jmrt.2020.02.033); the
  abrasion of 10.1080/01694243.2020.1717803 cut to two of seven grits; exposed area not taken from Table 3 of
  10.1016/j.corsci.2019.108245; 1215-10 duration 25.5 h (24 h of film formation plus 90 min OCP; 24 is right);
  questionable condition corrections 0683-40 (T), 0231-22 and 0875-01 (pH), 1100-A021, 0922-09, 0300-A041 (duration);
  readers' doubts not carried into `paper_inconsistent` (0903-00, 0670-09, 0392-21, the 12 rows of
  10.1016/j.electacta.2009.10.048, 0224-03, 0472-00..0473-03, 0293-00, 1291-02); the D-/L-cystine note of M0453 holds for
  the PDP and 1-4 mM weight-loss rows, not for the EIS rows or 8 mM; the M0082 notes say "no stereo" though Table 2
  draws the bond cis (the structure is right); 31 mined rows identical in every value field (14 groups, 16 in the
  default filter); 48 rows name an empty field in `inferred_fields`; M0122-001..003 ("metal not stated") in the
  default filter as BaseMaterial `other`; M1323-009 (10.1016/j.molstruc.2012.11.013) has method "other": the paper
  names none and no source of its 73 is on file. `electrolyte_volume_mL` can still hold a cell size where no audit
  found it (five entries were cleared).
"""
(OUT / "README_v2_0.md").write_text(README, encoding="utf-8")


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def sha_many(ps):
    return hashlib.sha256(b"".join(sha(p).encode() for p in sorted(ps))).hexdigest()


(OUT / "BUILD_STAMP_v2_0.txt").write_text("\n".join([
    "ExCorr 2.0", f"rows {len(out)}, value_ok {len(ok)}, default filter {len(use)}",
    f"ExCorr block: _excorr_block/excorr_corrected_v1_2.parquet sha256 {sha(XB / 'excorr_corrected_v1_2.parquet')}",
    f"  built by build_v1_2.py sha256 {sha(HERE / 'build_v1_2.py')} from results/*.json "
    f"({len(list((HERE / 'results').glob('*.json')))} files, {sha_many((HERE / 'results').glob('*.json'))}) and "
    f"results_cordata/*.json ({len(list((HERE / 'results_cordata').glob('*.json')))} files, "
    f"{sha_many((HERE / 'results_cordata').glob('*.json'))})",
    f"mined block: runs {', '.join(runs)}",
    *[f"  {r}/final_values.csv sha256 {sha(OPUS / r / 'final_values.csv')}" for r in runs],
    f"build_v2_0.py sha256 {sha(__file__)}", f"tools/v2_harmonize.py sha256 {sha(HERE / 'tools' / 'v2_harmonize.py')}",
    *[f"{f} sha256 {sha(HERE / f)}" for f in (
        "final_corrections.csv", "final_review.csv", "polymer_review.csv", "retracted.csv", "cross_block_duplicates.csv",
        "editorial_notices.csv", "repeat_pair_decisions.csv", "mendeley/coating/final_values.csv", "mendeley/coating/k_ids.csv", "mendeley/coating/rows_classes.csv",
        "mendeley/coating/galvanised_surface.csv", "mendeley/coating/galvanised_surface_audit.csv",
        "mendeley/coating/rows_classes_audit.csv", "mendeley/coating/value_fixes.csv",
        "mendeley/coating/coordinator_overrides.csv", "tools/coating_rows_mined.py", "tools/gong_lenient.py",
        "tools/final_corrections.py", "mendeley/new_papers_meta.csv", "mendeley/COATING_PROTOCOL.md")],
    f"screen/mendeley_papers.csv sha256 {sha(SCREEN / 'mendeley_papers.csv')}",
    # Crossref records and the Mendeley source table
    f"screen/crossref_mendeley_title_cache.json sha256 {sha(SCREEN / 'crossref_mendeley_title_cache.json')}",
    f"crossref_cache.json sha256 {sha(HERE / 'crossref_cache.json')}",
    f"mendeley/source/mendeley.parquet sha256 {sha(HERE / 'mendeley' / 'source' / 'mendeley.parquet')}",
    *[f"  {r}: materials, setup, mendeley_rows, mendeley_material sha256 "
      f"{sha_many([OPUS / r / n for n in ('materials.csv', 'setup.csv', 'mendeley_rows.csv', 'mendeley_material.csv') if (OPUS / r / n).exists()])}"
      for r in runs],
    f"python {sys.version.split()[0]}, rdkit {rdkit.__version__}, pandas {pd.__version__}, numpy {np.__version__} "
    "(InChIKeys and compound_key depend on the RDKit version)",
    f"agents' paper notes: {len(pnote)} papers, sha256 {hashlib.sha256(json.dumps(sorted(pnote.items())).encode()).hexdigest()}",
    f"mendeley/OPUS_PROTOCOL.md sha256 {sha(HERE / 'mendeley' / 'OPUS_PROTOCOL.md')}",
    f"tools/miles_writer.py sha256 {sha(HERE / 'tools' / 'miles_writer.py')} (column MILES; "
    f"{int((out.MILES != '').sum())} strings)",
    f"paper_titles.csv sha256 {sha(HERE / 'paper_titles.csv') if (HERE / 'paper_titles.csv').exists() else '(absent)'}",
    f"stereo/stereo_final_v2_0.csv sha256 {sha(STEREO / 'stereo_final_v2_0.csv')}",
    f"stereo/stereo_entries_v2_0.csv sha256 {sha(STEREO / 'stereo_entries_v2_0.csv')}",
    # material pass of the ExCorr blocks (2026-11-25)
    *([f"material pass: {MATPASS}"] + [f"  {f} sha256 {sha(MATPASS / f)}" for f in MP_FILES if (MATPASS / f).exists()] +
      [f"  mendeley/MATERIAL_PASS_PROTOCOL.md sha256 {sha(HERE / 'mendeley' / 'MATERIAL_PASS_PROTOCOL.md')}",
       f"  tools/md_matpass.py sha256 {sha(HERE / 'tools' / 'md_matpass.py')}",
       f"  tools/matpass_fixes.py sha256 {sha(HERE / 'tools' / 'matpass_fixes.py')}",
       f"  AUDIT_2026-11-25_material_pass.md sha256 {sha(HERE / 'AUDIT_2026-11-25_material_pass.md')}"]
      if mp_on else [f"material pass: none ({MATPASS} absent)"]), ""]), encoding="utf-8")

print(f"rows {len(out)}: " + str(out.source_block.value_counts().to_dict()))
print(f"value_ok {len(ok)}: " + str(ok.source_block.value_counts().to_dict()))
print(f"default filter {len(use)}: " + str(use.source_block.value_counts().to_dict()))
print("method labels of the ExCorr blocks rewritten:", method_relabelled, "| journal names changed in", journal_changed,
      "rows; distinct names before/after:", journal_names)
print("value_from_figure set for ExCorr rows located in a figure only:", figure_flag_added, "| rows flagged ie_computed:",
      int(_iec.sum()), "of them value_ok:", int((_iec & d.value_ok).sum()))
print("compounds in the default filter: compound_key", use.compound_key.nunique(), "| inchikey_skeleton",
      use.inchikey_skeleton.nunique(), "| structures", use.inchikey.nunique())
print("ExCorr rows given a year:", year_filled, "| DOIs written as ASCII (NFKC):", doi_nfkc,
      "| BaseMaterial set by substrate (printed composition):", base_by_substrate_set,
      "| repeat pairs by basis of the order:", pd.Series([p["order"] for p in repeat_pairs]).value_counts().to_dict())
print("BaseMaterial 'other' given an element symbol:", base_other_set, "| left 'other':",
      out.substrate_as_reported[out.BaseMaterial == "other"].value_counts().to_dict())
print("base metals in the default filter:", use.BaseMaterial.replace("", "(empty)").value_counts().to_dict())
print("rows whose SMILES has a compound key but no InChIKey (dative bonds; key left empty):", compound_key_dropped)
print("expression_of_concern rows:", int(out.scope_flags.str.contains("expression_of_concern").sum()))
print("mined: values", len(mv), "papers", mv.slug.nunique(), "| pilot papers replaced by a later run:", drop_pilot)
print("ExCorr block text in numeric fields (not numeric, dropped to empty):", lost)
print("DOIs respelled (ExCorr block, case only):", doi_respelled, "| new K ids written to k_ids.csv:", len(k_new),
      "| rows not in solution whose concentration went to application_dose:", conc_moved)
print("retracted:", int(d._retracted.sum()), "rows of", d.DOI[d._retracted].nunique(), "papers | mined papers without an agent's answer file:",
      len(no_answer), no_answer[:5])
print("rows marked as duplicates across blocks:", len(XD))
print("DOIs of the ExCorr block repaired:", doi_repaired, "| still not a DOI and not a URL:", doi_malformed)
if fc_doi_before_repair:
    print(f"!!! final_corrections.csv: {fc_doi_before_repair} lines name the DOI of their row as it was before the repair "
          "of cut-off DOIs. Not a fixed point: run tools/final_corrections.py on this table and build again.")
print("pairs of papers with three or more values alike:", len(repeat_pairs), "| rows marked repeats_other_paper:",
      int((d.repeats_values_of != "").sum()), "of them in the default filter:",
      int(((d.repeats_values_of != "") & d.default_filter).sum()))
print("mined rows without a base metal:", int((sel & (d.BaseMaterial == "")).sum()),
      "| without one setup entry for their method:", int((sel & ~d._setup.astype(bool)).sum()),
      "| without a year:", int((sel & d.Year.isna()).sum()))
print("concentration basis (mined):", d[sel].conc_basis.value_counts().to_dict())
print("medium family 'other' or empty:", int(d.medium_family.isin(["other", ""]).sum()))
print("stereo status:", _ss.value_counts().to_dict(), "| rows with a configuration written into isomeric_SMILES:",
      stereo_written, "| rows whose InChIKey changed:", stereo_key_changed)

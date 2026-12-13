"""The earlier databases as a model would have been trained on them, in the column layout of data.load().

The earlier collections are not distributed with the repository. Place them under data/earlier_collections/ in the
sub-paths named below (AUDIT is that folder).

    released_excorr1()   ExCorr 1 as released (data/earlier_collections/db/samples_flat.json: 5,815 rows with their original values,
                         structures and duplicates)
    mendeley()           the Mendeley dataset as published (Gong, Zhang & Ma 2026, 10.17632/wm65mb6p29.2;
                         data/earlier_collections/recheck/mendeley/source/mendeley.parquet: 52,297 rows, every cell a string)

    cordata()            CORDATA as exported on 2026-10-27 (data/earlier_collections/cordata/cordata_measurements.csv: 4,822 measurements,
                         replicate rows merged to their mean; Galvao et al., datacor.shinyapps.io/cordata)

All are harmonised with the functions of the ExCorr 2.0 build (v2_harmonize.py: structure keys, alloy
family, medium family and strength, concentration in mM and ppm), so that a difference between an old and a new
training set is a difference in content, not in parsing. Rows without a parsable structure or without a numeric
efficiency are dropped: a model cannot use them.

Keys as data.load() has them: `compound` is the build's `compound_key` of the same SMILES, matched as
written or, since the build adds configurations, without stereo marks (own_compound_key() for a structure the build
lacks; the InChIKey skeleton on builds without the column), and
`active_metal` follows data.metals_of. The material inputs (BaseMaterial, alloy_family, composition) are made from
these frames by data.design with its default variant. ExCorr 1 as released keeps its values and structures; only its two method
labels that the build harmonises are mapped (V1_METHOD).

Reading of the Mendeley strings (nothing is corrected, only parsed):
    efficiency      the number of "90%", "50 ± 0.016%"; a cell with other text ("Rostgrad 0 ...") is no value
    temperature     first number, K converted; "room temperature" -> 23.3 C (the rule of ExCorr 2.0)
    time            number and unit (h, min, d, s, week)
    concentration   number, optional power of ten, unit; converted with the molar mass of the row's own SMILES
    method          the three named methods; combinations and "Other" -> other
    base metal      from material name and grade (steel / iron / steel grades -> Fe, ...)

Reading of CORDATA (nothing is corrected): concentration in M -> mM, ppm with the molar mass of the row's SMILES;
temperature K -> C; the method family mapped to the vocabulary of ExCorr 2.0 (CD_METHOD; OPT -> optical
inspection as in the build, unknown families -> other). CORDATA
does not record the electrolyte, only a salt molarity: a row with salt > 0 is read as NaCl of that molarity, a row
with salt = 0 has no medium (its pH column is kept).
"""
import json
import re
import sys
import unicodedata
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from data import DATA, FLAT, STRUCT, scaffolds, stereo_free
from data import ip_of as data_ip_of

HERE = Path(__file__).resolve().parent
AUDIT = HERE.parent / "data" / "earlier_collections"
sys.path.insert(0, str(AUDIT / "recheck" / "tools"))
from v2_harmonize import alloy_family, conc_convert, medium_parse, mol_info  # noqa: E402

MD_METHOD = {"Weight loss method": "weight loss", "Polarization curve": "potentiodynamic polarization",
             "Electrochemical impedance spectroscopy": "impedance"}
# Method labels of ExCorr 1 as released, mapped to the vocabulary of the build. The build harmonises the labels of
# its ExCorr blocks in the same way, so a label difference between "released" and "v1" is
# not a difference in content.
V1_METHOD = {"gravimetry": "weight loss", "polarization resistance": "linear polarization resistance"}


@lru_cache(maxsize=1)
def _build_keys():
    """(structure -> compound key, stereo-free structure -> compound key, has compound_key), as the build of data.DATA
    has them. Builds without `compound_key` give the InChIKey skeleton (the fallback of data.load()).
    The structure of the build carries the known or assumed configuration (isomeric_SMILES), which
    the earlier collections do not have: an exact string match misses more often. The second map, over the
    stereo-free structure (data.stereo_free), catches those; a stereo-free structure that stands for more than one
    compound key in the build is left out of it (none in the release build)."""
    names = set(pq.read_schema(DATA).names)
    kc = "compound_key" if "compound_key" in names else "inchikey_skeleton"
    sc = STRUCT if STRUCT in names else "canonical_SMILES"          # a table may name the structure column canonical_SMILES
    b = pd.read_parquet(DATA, columns=[sc, kc])
    s, k = b[sc].fillna("").astype(str), b[kc].fillna("").astype(str)
    comp = {a: c for a, c in zip(s, k) if a}
    f = pd.DataFrame({"flat": s.map(stereo_free), "key": k})
    f = f[(f.flat != "") & (f.key != "")].drop_duplicates()
    n = f.groupby("flat").key.nunique()
    f = f[f.flat.isin(n[n == 1].index)]
    return comp, dict(zip(f.flat, f.key)), kc == "compound_key"


def own_compound_key(smiles):
    """The compound key for a structure the build does not hold: the build's own function
    (v2_harmonize.compound_identity). Fails if the build tools lack it: a re-implementation gave
    other keys for metal salts."""
    import v2_harmonize
    return v2_harmonize.compound_identity(smiles)[0]


def compound_of(smiles, skeleton):
    """Compound per row as data.load() has it (`compound_key`, else the InChIKey skeleton): looked up through the
    structure in the build (as written, else stereo-free), else computed."""
    comp, flat, has_key = _build_keys()
    look = {s: (comp.get(s) or flat.get(stereo_free(s)) or "") for s in set(smiles)}
    own = {s: own_compound_key(s) for s in look if has_key and not look[s]}
    return [look[s] or (own[s] if has_key else k) for s, k in zip(smiles, skeleton)]


def active_metal_of(smiles):
    """Metals of the compound other than alkali metals (data.load()'s `active_metal`): data.metals_of, the rule of
    the build's column."""
    import data
    f = getattr(data, "metals_of", None)
    u = {s: (f(s) if callable(f) else "") for s in set(smiles)}
    return [u[s] for s in smiles]


def finish(t):
    """The derived columns of data.load() for a harmonised frame."""
    t = t[(t[STRUCT] != "") & t.IE.notna()].reset_index(drop=True)
    t["y"] = data_ip_of(t.IE.to_numpy(float))       # IP, IE capped from above only (data.ip_of)
    t["log_conc_mM"] = np.log10(t.conc_mM.where(t.conc_mM > 0))
    t["log_conc_ppm"] = np.log10(t.conc_ppm.where(t.conc_ppm > 0))
    t["log_duration_h"] = np.log10(t.duration_h.where(t.duration_h > 0))
    t[FLAT] = t[STRUCT].map(stereo_free)          # group keys from the stereo-free structure, as in data.load
    sc = {s: scaffolds(s)[0] for s in t[FLAT].unique()}
    t["scaffold_smiles"] = t[FLAT].map(sc)
    t["scaffold"] = t.scaffold_smiles          # own scaffold; data.scaffold_key maps it to the groups of ExCorr 2.0
    t["compound"] = compound_of(t[STRUCT], t.inchikey_skeleton)
    t["active_metal"] = active_metal_of(t[STRUCT])
    return t


def structure(t, smiles):
    """Structure columns of a collection: its SMILES as RDKit canonical SMILES in the column data.STRUCT (with the
    stereo marks the collection itself wrote, nothing added), the InChIKey skeleton; returns the molar mass."""
    info = {s: mol_info(s) for s in pd.unique(smiles)}
    t[STRUCT] = [info[s]["canonical_SMILES"] for s in smiles]      # v2_harmonize.mol_info's key name
    t["inchikey_skeleton"] = [info[s]["inchikey_skeleton"] for s in smiles]
    return pd.to_numeric(pd.Series([info[s]["MW"] for s in smiles]), errors="coerce")


def medium(t):
    med = {s: medium_parse(s) for s in t.AggressiveComponent.unique()}
    t["medium_family"] = t.AggressiveComponent.map(lambda s: med[s][0])
    t["medium_conc_M"] = t.AggressiveComponent.map(lambda s: med[s][1]).astype(float)


def released_excorr1():
    f = pd.DataFrame(json.loads((AUDIT / "db" / "samples_flat.json").read_text(encoding="utf-8")))
    # strings stripped (145 rows have "Al " with a trailing space; parsing, not correcting)
    s = lambda c: f[c].fillna("").astype(str).str.strip()  # noqa: E731
    t = pd.DataFrame({"sample_id": s("sample_id"), "source_block": "released", "set": "released",
                      "BaseMaterial": s("BaseMaterial"), "Alloy": s("Alloy"), "Method": s("Method").replace(V1_METHOD),
                      "AggressiveComponent": s("AggressiveComponent"), "DOI": s("_doi"), "References": s("References"),
                      "material_composition": "", "material_designation": "", "conc_value": "", "conc_unit": ""})
    mw = structure(t, s("SMILES").to_numpy())
    for c in ("pH", "Temperatue_Celsius", "duration_h", "IE"):
        t[c] = pd.to_numeric(f[c], errors="coerce")
    a, b = pd.to_numeric(f.Operating_Concentration_mM, errors="coerce"), pd.to_numeric(f.Operating_Concentration_ppm, errors="coerce")
    t["conc_mM"], t["conc_ppm"] = a.fillna(b / mw.where(mw > 0)), b.fillna(a * mw.where(mw > 0))
    medium(t)
    t["alloy_family"] = [alloy_family(x, y) for x, y in zip(t.BaseMaterial, t.Alloy)]
    return finish(t)


def _norm(s):
    return unicodedata.normalize("NFKC", str(s if s is not None else "")).replace("−", "-").replace("×", "x").strip()


def _ie(s):
    s = _norm(s)
    m = re.fullmatch(r"(-?\d+(?:[.,]\d+)?)\s*(?:±\s*\d+(?:[.,]\d+)?)?\s*%?", s)
    return float(m.group(1).replace(",", ".")) if m else np.nan


def _temp(s):
    s = _norm(s)
    if re.search(r"room|ambient|\bRT\b", s, re.I):
        return 23.3
    m = re.search(r"-?\d+(?:[.,]\d+)?", s)
    if not m:
        return np.nan
    v = float(m.group(0).replace(",", "."))
    return round(v - 273.15, 1) if re.search(r"\bK\b", s) and v > 150 else v


def _hours(s):
    s = _norm(s)
    m = re.match(r"(\d+(?:[.,]\d+)?)\s*([A-Za-z]*)", s)
    if not m:
        return np.nan
    v, u = float(m.group(1).replace(",", ".")), m.group(2).lower()
    for pat, fac in ((r"^(h|hr|hrs|hour|hours)?$", 1.0), (r"^(min|mins|minute|minutes)$", 1 / 60), (r"^(d|day|days)$", 24.0),
                     (r"^(s|sec|second|seconds)$", 1 / 3600), (r"^(w|week|weeks)$", 168.0), (r"^(month|months)$", 720.0)):
        if re.match(pat, u):
            return v * fac
    return np.nan


def _conc(s):
    s = re.sub(r"\s*\([^)]*\)\s*$", "", _norm(s))
    m = re.match(r"(\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)\s*(?:x\s*10\s*\^?\s*([-+]?\d+))?\s*(.*)$", s)
    if not m:
        return None, ""
    return float(m.group(1)) * (10 ** int(m.group(2)) if m.group(2) else 1), m.group(3).strip()


def base_metal(name, grade):
    t = f"{_norm(name)} {_norm(grade)}".lower()
    if re.search(r"steel|iron|\bfe\b", t):
        return "Fe"
    for metal, pat in (("Mg", r"magnes|\bmg\b|\baz\d{2}|\bam\d{2}|\bwe43|\bze41"), ("Cu", r"copper|\bcu\b|brass|bronze|cupro"),
                       ("Al", r"alumin|\bal\b|\baa\s?\d{4}|\b[1-7]\d{3}\b"), ("Zn", r"zinc|\bzn\b"),
                       ("Fe", r"q235|q345|\bn80|\bp110|\bj55|\bx\d{2}\b|\bapi\b|\bst\s?\d|\bc38|\bcrs\b|\ba3\b|\bcs\b|\bms\b|rebar|13cr")):
        if re.search(pat, t):
            return metal
    return "other"


def mendeley():
    m = pd.read_parquet(AUDIT / "recheck" / "mendeley" / "source" / "mendeley.parquet")
    g = lambda c: m[c].map(_norm)  # noqa: E731
    name, grade = g("Corrosion_Material.Name"), g("Corrosion_Material.Grade")
    t = pd.DataFrame({"sample_id": "MD" + m.Data_ID.astype(str), "data_id": m.Data_ID.astype(str), "source_block": "mendeley",
                      "set": "mendeley", "title": g("Reference.Title"), "inhibitor": g("Corrosion_Inhibitor.Name"),
                      "Alloy": (name + " " + grade).str.strip(), "material_composition": g("Corrosion_Material.Composition"),
                      "material_designation": grade, "References": g("Reference.Title"), "DOI": "",
                      "AggressiveComponent": (g("Corrosion_Environment.Concentration") + " " + g("Corrosion_Environment.Medium")).str.strip(),
                      "Method": m["Corrosion_Evaluation.Test_Method"].map(lambda s: MD_METHOD.get(str(s).strip(), "other")),
                      "pH": np.nan})
    t["BaseMaterial"] = [base_metal(a, b) for a, b in zip(name, grade)]
    t["alloy_family"] = [alloy_family(b, a, c) for b, a, c in zip(t.BaseMaterial, name, grade)]
    temp = m["Corrosion_Evaluation.Test_Temperature"].map(_temp)
    t["Temperatue_Celsius"] = temp.fillna(m["Corrosion_Environment.Temperature"].map(_temp))
    t["duration_h"] = m["Corrosion_Evaluation.Test_Time"].map(_hours)
    t["IE"] = m["Corrosion_Evaluation.Inhibition_Efficiency_%"].map(_ie)
    mw = structure(t, g("Corrosion_Inhibitor.SMILES").to_numpy())
    cv = m["Corrosion_Evaluation.Inhibitor_Concentration"].map(_conc)
    t["conc_value"], t["conc_unit"] = [("" if v is None else repr(v)) for v, _ in cv], [u for _, u in cv]
    conv = [conc_convert(v, u, (w if pd.notna(w) and w > 0 else None)) for (v, u), w in zip(cv, mw)]
    t["conc_mM"] = pd.to_numeric(pd.Series([c[0] for c in conv]), errors="coerce")
    t["conc_ppm"] = pd.to_numeric(pd.Series([c[1] for c in conv]), errors="coerce")
    medium(t)
    return finish(t)


CD_METHOD = {"WL": "weight loss", "H2": "H2 evolution", "LPR": "linear polarization resistance", "EIS": "impedance",
             "PDP": "potentiodynamic polarization", "EFM": "electrochemical frequency modulation",
             "GALVAN": "galvanostatic polarization", "CYCLIC": "cyclic polarization", "thermometric": "thermometric",
             "OPT": "optical inspection"}   # OPT: the build reads it so


def cordata():
    m = pd.read_csv(AUDIT / "cordata" / "cordata_measurements.csv", dtype=str)
    num = lambda c: pd.to_numeric(m[c], errors="coerce")  # noqa: E731
    salt = num("Salt_Concentrat_M")
    t = pd.DataFrame({"sample_id": "CDP" + m.mid, "mid": m.mid, "twin_v1": m.sample_id.fillna(""), "source_block": "cordata_pub",
                      "set": "cordata", "title": m.Reference.fillna(""), "inhibitor": m.Inhibitor.fillna(""),
                      "BaseMaterial": m.metal.fillna(""), "Alloy": m.Alloy.fillna(""), "material_composition": "",
                      "material_designation": "", "References": m.Reference.fillna(""), "DOI": m.doi.fillna(""),
                      "AggressiveComponent": [f"{v:g} M NaCl" if v > 0 else "" for v in salt.fillna(0)],
                      "Method": m.fam.map(lambda s: CD_METHOD.get(s, "other")), "pH": num("pH"),
                      "Temperatue_Celsius": num("Temperature_K") - 273.15, "duration_h": num("Time_h"), "IE": num("ie_mean"),
                      "conc_unit": "M"})
    t["alloy_family"] = [alloy_family(x, y) for x, y in zip(t.BaseMaterial, t.Alloy)]
    cm = num("Inhib_Concentrat_M")
    t["conc_value"] = ["" if pd.isna(v) else repr(float(v)) for v in cm]
    mw = structure(t, m.SMILES.fillna("").to_numpy())
    t["conc_mM"] = (cm * 1000).where(cm > 0)
    t["conc_ppm"] = t.conc_mM * mw.where(mw > 0)
    medium(t)
    return finish(t)


def with_structure(t, smiles):
    """Rows of a harmonised Mendeley frame with another structure per row (the checked one): structure keys,
    scaffold and the concentration conversion are redone, everything else stays as published. The SMILES are kept
    as given (those of 2.0, canonical already): re-canonicalising them through mol_info changed 48 strings, which the
    molecule cache of c_prepare.py did not hold, so full-model cells wrote the shared cache at once."""
    t = t.reset_index(drop=True).copy()
    smiles = np.asarray(smiles, dtype=object)
    mw = structure(t, smiles)
    t[STRUCT] = smiles
    conv = [conc_convert((float(v) if v != "" else None), u, (w if pd.notna(w) and w > 0 else None))
            for v, u, w in zip(t.conc_value, t.conc_unit, mw)]
    t["conc_mM"] = pd.to_numeric(pd.Series([c[0] for c in conv]), errors="coerce")
    t["conc_ppm"] = pd.to_numeric(pd.Series([c[1] for c in conv]), errors="coerce")
    return finish(t)


if __name__ == "__main__":
    r = released_excorr1()
    print(f"ExCorr 1 as released: {len(r)} usable rows, {r.compound.nunique()} compounds")
    m = mendeley()
    raw = pd.read_parquet(AUDIT / "recheck" / "mendeley" / "source" / "mendeley.parquet")
    print(f"Mendeley: {len(raw)} rows, {len(m)} with a parsable structure and a numeric efficiency, {m.compound.nunique()} compounds, "
          f"{m.title.nunique()} papers")
    print("  base metal:", m.BaseMaterial.value_counts().to_dict())
    print("  method:", m.Method.value_counts().to_dict())
    print("  medium:", m.medium_family.value_counts().head(8).to_dict())
    print("  filled: T", round(m.Temperatue_Celsius.notna().mean(), 2), "time", round(m.duration_h.notna().mean(), 2),
          "conc mM", round(m.conc_mM.notna().mean(), 2), "medium strength", round(m.medium_conc_M.notna().mean(), 2))
    print("  alloy family:", m.alloy_family.value_counts().head(10).to_dict())
    print("  IE:", m.y.describe().round(1).to_dict())

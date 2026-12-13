"""Build ExCorr corrected release v1_2 from v1_1 and the full-text recheck (results/*.json).

    python -I -X utf8 build_v1_2.py [--out DIR]

The source is the base: every changed value is the value printed in the paper, taken from the
machine-readable `corrections` / `additions` of the result files (PROTOCOL.md), each with its locator.
Nothing is deleted:
- every v1_1 row stays; changed fields keep their v1_1 value in `<field>_v1_1`;
- rows the recheck excludes get verdict `not_in_source` (row not in the cited paper) or
  `excluded_recheck` (cannot be made right from the source); duplicates get `duplicate_of`;
- `additions` (the labelled method's value printed in the paper) become new rows `<idx>-A<nn>`.

New columns: recheck_verdict, recheck_action, recheck_paper (result file), recheck_doi (paper verified
against), recheck_true_source_doi, recheck_locator, recheck_changes, recheck_confidence,
substrate_as_reported. Rechecked rows get check_level 3 (reading against the source, CHECK_LEVELS.md).
Writes excorr_corrected_v1_2.parquet / .csv, changes_v1_2.csv (one row per field change) and
CHANGELOG_v1_2.md.
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parent      # root of the build tree: the folder that holds recheck/ and corrected/
OUT = Path(sys.argv[sys.argv.index("--out") + 1]) if "--out" in sys.argv else HERE / "release"
FIELDS = ["IE", "Method", "Temperatue_Celsius", "duration_h", "pH", "Operating_Concentration_mM",
          "Operating_Concentration_ppm", "AggressiveComponent", "Alloy", "BaseMaterial", "SMILES", "IUPAC"]
P_OK = {"confirmed": 0.97, "corrected": 0.95, "added_from_source": 0.95}

d = pd.read_parquet(REPO / "corrected/excorr_corrected_v1_1.parquet")
d = d.astype(object).where(d.notna(), None)  # mixed corrected values (numbers, strings, cleared = None)
d = d.set_index("sample_id", drop=False)
for c in ("recheck_verdict", "recheck_action", "recheck_paper", "recheck_doi", "recheck_true_source_doi",
          "recheck_locator", "recheck_changes", "substrate_as_reported"):
    d[c] = ""
d["recheck_confidence"] = np.nan
for f in FIELDS + ["DOI"]:
    d[f + "_v1_1"] = pd.Series(pd.NA, index=d.index, dtype="object")

# DOI origin per paper: rows of a paper this recheck found by its own DOI resolution (title search) are not
# excluded when that paper turns out not to hold them: the resolution, not ExCorr, may be wrong
man = pd.read_csv(HERE / "manifest.csv", dtype=str, keep_default_na=False)
DOI_HOW = dict(zip(man.doi.str.replace(r'[/:<>;"|?*\\]', "_", regex=True), man.doi_how))
changes, additions, problems = [], [], []
DOI_PREFIX = re.compile(r"^https?://(dx\.)?doi\.org/", re.I)
# re-source results (`__rs`, rows read against their true source) come after the first readings: their decision
# replaces the citing paper's exclusion; corrections of both files apply, the log keeps both. Fixes found by
# the CORDATA cross-check (`__cd`, PROTOCOL_CORDATA.md: a second reading of rows the two databases disagree on)
# come last.
results = sorted((HERE / "results").glob("*.json"),
                 key=lambda p: (p.stem.endswith("__cd"), p.stem.endswith("__rs"), p.stem))
# a row read against its true source is decided there alone: the citing paper's reading of it (often a
# reprint with its own errors) is not applied
RESOURCED = {x["sample_id"] for p in results if p.stem.endswith("__rs")
             for x in json.loads(p.read_text(encoding="utf-8"))["rows"]}
for rf in results:
    r = json.loads(rf.read_text(encoding="utf-8"))
    # a reading of the wrong paper (our DOI resolution picked the authors' other work) whose rows were read
    # again against the cited work (`superseded_by`: that result file) is kept for the record, not applied
    if r.get("superseded_by"):
        continue
    doi = r.get("doi", "")
    true_doi = r.get("true_source_doi") or ""
    for x in r["rows"]:
        sid = x["sample_id"]
        if sid not in d.index:
            problems.append(f"{rf.stem}: unknown sample {sid}")
            continue
        if "action" not in x:
            problems.append(f"{rf.stem}: {sid} has no action (not normalised yet)")
            continue
        if sid in RESOURCED and not rf.stem.endswith(("__rs", "__cd")):
            continue
        how = DOI_HOW.get(rf.stem, "excorr_doi")
        if (r.get("is_data_source") is False and not r.get("true_source_doi")
                and how not in ("excorr_doi", "")):
            problems.append(f"{rf.stem}: {sid} not applied (paper found by DOI resolution {how}, "
                            "is not the data source; ExCorr's own citation unresolved)")
            continue
        # the same for a single row: an author-year citation can stand for two papers of the same authors
        # (Sherif & Park 2005: copper and aluminium), so a row missing from the paper our resolution found
        # keeps its v1_1 state unless its true source was found
        if (x["verdict"] == "not_in_source" and x["action"] == "exclude" and how not in ("excorr_doi", "")
                and not any(c["field"] == "source_doi" for c in x.get("corrections") or [])):
            problems.append(f"{rf.stem}: {sid} not applied (row not in the paper found by DOI resolution {how}; "
                            "ExCorr's own citation may name another paper)")
            continue
        paper = x.get("paper") or {}
        d.at[sid, "recheck_verdict"] = x["verdict"]
        d.at[sid, "recheck_action"] = x["action"]
        d.at[sid, "recheck_paper"] = rf.stem
        d.at[sid, "recheck_doi"] = doi
        d.at[sid, "recheck_locator"] = x.get("locator", "")
        d.at[sid, "recheck_confidence"] = x.get("confidence")
        d.at[sid, "substrate_as_reported"] = str(paper.get("substrate", "") or "")
        src = true_doi
        log = []
        for c in x.get("corrections") or []:
            f, new = c["field"], c["new"]
            if f == "source_doi":
                src = str(new)
                continue
            old = d.at[sid, f]
            if d.at[sid, f + "_v1_1"] is pd.NA:  # first change of this field; an empty original is kept as ""
                d.at[sid, f + "_v1_1"] = "" if pd.isna(old) else old
            d.at[sid, f] = new
            if f == "SMILES":
                d.at[sid, "canonical_SMILES"] = new
            loc = c.get("locator") or x.get("locator", "")
            log.append(f"{f}: {old} -> {new} [{loc}]")
            changes.append({"sample_id": sid, "field": f, "v1_1": old, "v1_2": new, "locator": loc,
                            "paper": rf.stem, "doi": doi, "verdict": x["verdict"], "note": c.get("note", "")})
        d.at[sid, "recheck_true_source_doi"] = src
        # wrong citation: DOI points to the paper the data are printed in (only verified true sources); compared
        # with the row's own DOI, since in a `__rs` file the file's DOI already is the true source. An empty DOI
        # of a kept row is filled with the paper the row was verified in.
        old = d.at[sid, "DOI"]
        cur = "" if pd.isna(old) else DOI_PREFIX.sub("", str(old).strip()).lower()
        new_doi, why = "", ""
        if src and src.lower() != cur:
            new_doi, why = src, "true source"
        elif (not cur and doi and x["action"] == "keep" and r.get("is_data_source") is not False
              and not r.get("true_source_doi")):
            new_doi, why = doi, "verified source (DOI was empty)"
        if new_doi:
            if d.at[sid, "DOI_v1_1"] is pd.NA:
                d.at[sid, "DOI_v1_1"] = "" if pd.isna(old) else old
            d.at[sid, "DOI"] = "https://doi.org/" + new_doi
            log.append(f"DOI: {old} -> {new_doi} [{why}]")
            changes.append({"sample_id": sid, "field": "DOI", "v1_1": old, "v1_2": new_doi, "locator": why,
                            "paper": rf.stem, "doi": doi, "verdict": x["verdict"], "note": ""})
        d.at[sid, "recheck_changes"] = "; ".join(s for s in [d.at[sid, "recheck_changes"]] + log if s)
        # verdict and level in the release scheme (CHECK_LEVELS.md)
        if x["action"] == "keep" and x["verdict"] == "ambiguous" and not log:
            continue  # the source could not decide: v1_1 verdict and check level stay
        if x["action"] == "exclude":
            d.at[sid, "verdict"] = "not_in_source" if x["verdict"] == "not_in_source" else "excluded_recheck"
            d.at[sid, "p_value_ok"] = 0.10
        elif x["action"] == "duplicate":
            d.at[sid, "verdict"] = "duplicate"
            d.at[sid, "duplicate_of"] = x.get("duplicate_of", "")
            d.at[sid, "duplicate_basis"] = "same_measurement_recheck"
        else:
            # over all readings of the row: a later reading that only confirms keeps an earlier correction
            v = "corrected" if d.at[sid, "recheck_changes"] else "confirmed"
            d.at[sid, "verdict"] = v
            d.at[sid, "p_value_ok"] = P_OK[v]
            if d.at[sid, "duplicate_of"]:  # a v1_1 duplicate the recheck found to be its own measurement
                d.at[sid, "duplicate_of"] = ""
                d.at[sid, "duplicate_basis"] = "not_duplicate_recheck"
        d.at[sid, "check_level"] = 3
        d.at[sid, "error_excluded"] = d.at[sid, "p_value_ok"] * d.at[sid, "p_identity_ok"]
        for k, a in enumerate(x.get("additions") or [], 1):
            additions.append((sid, k, a, rf.stem, doi, x))

# new rows for values printed in the paper under the method ExCorr's label claimed; only for rows that
# end up kept (a later `__rs` file may exclude or merge the row), one per (row, method, value)
new_rows, seen = [], set()
for sid, k, a, paper, doi, x in additions:
    if d.at[sid, "recheck_action"] != "keep" or (sid, a["Method"], a["IE"]) in seen:
        continue
    seen.add((sid, a["Method"], a["IE"]))
    k = sum(1 for s, *_ in seen if s == sid)
    row = d.loc[sid].copy()
    nid = f"{sid[:4]}-A{int(sid[5:]):02d}{k}"
    row["sample_id"] = nid
    for f in FIELDS + ["DOI"]:
        row[f + "_v1_1"] = pd.NA
    row["Method"] = a["Method"]
    row["IE"] = a["IE"]
    row["verdict"] = "added_from_source"
    row["duplicate_of"] = ""
    row["check_level"] = 3
    row["p_value_ok"] = P_OK["added_from_source"]
    row["error_excluded"] = row["p_value_ok"] * row["p_identity_ok"]
    row["recheck_action"] = "keep"
    row["recheck_verdict"] = "added_from_source"
    row["recheck_locator"] = a.get("locator", "")
    row["recheck_changes"] = f"added: {a['Method']} IE {a['IE']} [{a.get('locator', '')}] (sibling of {sid})"
    row["corrections_applied"] = ""
    row["recheck_paper"] = paper
    new_rows.append(row.rename(nid))
    changes.append({"sample_id": nid, "field": "ADDED", "v1_1": "", "v1_2": f"{a['Method']} IE {a['IE']}",
                    "locator": a.get("locator", ""), "paper": paper, "doi": doi, "verdict": "added_from_source",
                    "note": f"sibling of {sid}"})
if new_rows:
    d = pd.concat([d, pd.DataFrame(new_rows)])

# rows added via CORDATA (results_cordata/*.json, PROTOCOL_CORDATA.md): measurements the Aveiro database holds and
# ExCorr did not, each read against its paper. The row carries the paper's values (CORDATA only pointed to them)
# and the CORDATA measurement id (`cordata_mid`, see cordata/cordata_measurements.csv).
CD_RESULTS = sorted((HERE / "results_cordata").glob("*.json"))
d["cordata_mid"] = ""
d["value_from_figure"] = ""
d["inferred_fields"] = ""
d["inferred_reason"] = ""
cd_rows = []
ROWF = ["IUPAC", "SMILES", "BaseMaterial", "Alloy", "Method", "pH", "AggressiveComponent", "Temperatue_Celsius",
        "duration_h", "Operating_Concentration_mM", "Operating_Concentration_ppm", "IE", "ie_quantity"]
# further ExCorr condition columns a verifier may fill from the paper
CONDF = ["surface finish", "surface treatment ", "electrolyte volume", "condition of electrolyte", "pH_start", "pH_end"]
for rf in CD_RESULTS:
    r = json.loads(rf.read_text(encoding="utf-8"))
    cit = r.get("citation") or {}
    doi = DOI_PREFIX.sub("", str(r.get("doi") or "").strip()).lower()
    # `extra_rows`: values the paper prints that CORDATA merged into another measurement (Paul 2012: the copper
    # and the steel Tafel values averaged as "replicates"); each is a row of its own, id <source>x<k>
    extra = [dict(e, mid=e["source_mid"], verdict="confirmed", action="add", _k=k)
             for k, e in enumerate(r.get("extra_rows") or [], 1)]
    # ... or a measurement's own `extra_rows` (Amini 2017: the smooth and the rough specimen series CORDATA stored as
    # replicates): rows of the paper with the measurement's locator and confidence
    for x in r["rows"]:
        for k, e in enumerate(x.get("extra_rows") or [], 1):
            extra.append({"mid": x["mid"], "verdict": "confirmed", "action": "add", "_k": k, "row": e,
                          "locator": x.get("locator", ""), "confidence": x.get("confidence"),
                          "cordata_errors": x.get("cordata_errors"), "inferred": x.get("inferred")})
    for x in r["rows"] + extra:
        if x.get("action") != "add" or x.get("verdict") not in ("confirmed", "mismatch"):
            continue
        a = x["row"]
        nid = "CD" + x["mid"][2:] + (f"x{x['_k']}" if "_k" in x else "")
        if nid in d.index or any(s == nid for s, _ in cd_rows):
            problems.append(f"cordata/{rf.stem}: {nid} added twice")
            continue
        row = pd.Series({c: None for c in d.columns}, dtype=object)
        for f in ROWF + [c for c in CONDF if c in a]:
            row[f] = a.get(f)
        syn = a.get("synergist")
        row["canonical_SMILES"] = a.get("SMILES")
        row["ExperimentalDetails"] = (f"with synergist {syn['name']} {syn.get('c_mM', '')} mM".strip()
                                      if syn else None)
        row["reference value (in absence of inhibitor)"] = a.get("reference_value")
        row["experimental value (in presence of inhibitor)"] = a.get("inhibited_value")
        row["References"] = cit.get("authors")
        row["Year"] = cit.get("year")
        row["Journal"] = cit.get("journal")
        row["DOI"] = f"https://doi.org/{doi}" if doi else None
        row["source_key"] = f"doi:{doi}" if doi else f"cordata:{r['paper']}"
        row["sample_id"] = nid
        row["verdict"] = "added_from_source"
        # a paper whose data look unreliable as a whole (`suspicious`: the reason) keeps its rows, with verdict
        # suspicious, which the README's default filter leaves out
        if r.get("suspicious"):
            row["verdict"] = "suspicious"
            row["suspicions"] = r["suspicious"]
        row["duplicate_of"] = ""
        row["check_level"] = 3
        row["p_value_ok"] = P_OK["added_from_source"]
        row["p_identity_ok"] = 0.95  # structure checked against the paper's name/scheme by the verifier
        row["error_excluded"] = row["p_value_ok"] * row["p_identity_ok"]
        row["check_routes"] = "cordata_pointer_full_text"
        row["recheck_verdict"] = "added_from_cordata"
        row["recheck_action"] = "keep"
        row["recheck_paper"] = f"cordata/{rf.stem}"
        row["recheck_doi"] = doi
        row["recheck_true_source_doi"] = ""
        row["recheck_locator"] = x.get("locator", "")
        errs = "; ".join(f"{e.get('field')}: CORDATA {e.get('cordata')} vs paper {e.get('paper')}"
                         for e in x.get("cordata_errors") or [])
        row["recheck_changes"] = (f"added via CORDATA {x['mid']} [{x.get('locator', '')}]"
                                  + (f"; CORDATA differs: {errs}" if errs else ""))
        row["recheck_confidence"] = x.get("confidence")
        row["substrate_as_reported"] = a.get("Alloy") or ""
        row["cordata_mid"] = x["mid"]
        # metadata the paper implies but does not print for this measurement (`inferred`: field -> reason, e.g.
        # "room temperature" stored as 25 C); conditions the paper does not give at all stay null
        inf = a.get("inferred") or x.get("inferred") or {}
        row["inferred_fields"] = "; ".join(inf)
        row["inferred_reason"] = " | ".join(f"{k}: {v}" for k, v in inf.items())
        # a value read from a figure (bar chart, curve) has the figure's precision: flagged, lower p_value_ok
        loc = str(x.get("locator", ""))
        if re.search(r"\bfig(ure|\.)?\s*\d", loc, re.I) and not re.search(r"\btable\b", loc, re.I):
            row["value_from_figure"] = "yes"
            row["p_value_ok"] = 0.85
        # the verifier's confidence caps it (a printed value that contradicts the paper's own raw data: 0.65)
        if isinstance(x.get("confidence"), (int, float)):
            row["p_value_ok"] = min(row["p_value_ok"], float(x["confidence"]))
        row["error_excluded"] = row["p_value_ok"] * row["p_identity_ok"]
        for f in FIELDS + ["DOI"]:
            row[f + "_v1_1"] = pd.NA
        cd_rows.append((nid, row.rename(nid)))
        changes.append({"sample_id": nid, "field": "ADDED_CORDATA", "v1_1": "",
                        "v1_2": f"{a.get('Method')} IE {a.get('IE')}", "locator": x.get("locator", ""),
                        "paper": f"cordata/{rf.stem}", "doi": doi, "verdict": "added_from_cordata", "note": x["mid"]})
if cd_rows:
    d = pd.concat([d, pd.DataFrame([r for _, r in cd_rows])])

# structure key per row: a row whose SMILES the recheck changed no longer shares its v1_1 compound `index`
from rdkit import Chem, RDLogger  # noqa: E402

RDLogger.DisableLog("rdApp.*")


def ikey(s):
    m = Chem.MolFromSmiles(s) if s else None
    return Chem.MolToInchiKey(m) if m is not None else ""


keys = {s: ikey(s) for s in d.SMILES.dropna().unique()}
d["inchikey_v1_2"] = d.SMILES.map(lambda s: keys.get(s, "") if s else "")
# inhibitor class: inorganic = no carbon, or carbon only as cyanide, thiocyanate, cyanometallate or (bi)carbonate
# (Lamaka 2017 tested salts such as KNO3, Na3PO4, Ce/La salts; ExCorr v1_1 held almost none of them)
INORG_C = [Chem.MolFromSmarts(s) for s in ("[CX2]#[NX1]", "[CX3](=O)([OX2,OX1-])[OX2,OX1-]")]


def iclass(s):
    m = Chem.MolFromSmiles(s) if s else None
    if m is None:
        return ""
    cs = {a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "C"}
    ok = {mt[0] for p in INORG_C for mt in m.GetSubstructMatches(p)}
    return "inorganic" if cs <= ok else "organic"


cls = {s: iclass(s) for s in d.SMILES.dropna().unique()}
d["inhibitor_class"] = d.SMILES.map(lambda s: cls.get(s, "") if s else "")
# rows added via CORDATA: compound index of the same structure in ExCorr, else a new index from 5001 on; a row
# that repeats a kept ExCorr measurement (same paper, structure, method, substrate, concentration, IE) is
# marked duplicate rather than dropped
is_cd = d.cordata_mid != ""
if is_cd.any():
    old = d[~is_cd & (d.inchikey_v1_2 != "")]
    idx_of = old.groupby("inchikey_v1_2")["index"].agg(lambda s: s.dropna().mode().iat[0]
                                                         if s.notna().any() else None).to_dict()
    new_keys = sorted({k for k in d.inchikey_v1_2[is_cd] if k and k not in idx_of})
    idx_of.update({k: 5001 + i for i, k in enumerate(new_keys)})
    d.loc[is_cd, "index"] = d.loc[is_cd, "inchikey_v1_2"].map(idx_of)

    def mkey(r):
        def n(v, nd):
            try:
                return round(float(v), nd)
            except (TypeError, ValueError):
                return None
        # pH and a synergist are measurement conditions (Winkler 2016 scores the same compound at pH 4 and 10)
        return (DOI_PREFIX.sub("", str(r.DOI or "")).lower(), r.inchikey_v1_2, r.Method, str(r.Alloy or "").lower(),
                n(r.Operating_Concentration_mM, 4), n(r.Operating_Concentration_ppm, 2), n(r.IE, 1), n(r.pH, 1),
                str(r.ExperimentalDetails or "") if "synergist" in str(r.ExperimentalDetails or "") else "")
    kept = d[~is_cd & ~d.verdict.isin(["not_in_source", "excluded_recheck", "duplicate"])]
    seen_m = {mkey(r): r.sample_id for r in kept.itertuples()}
    for r in d[is_cd].itertuples():
        k = mkey(r)
        if k in seen_m:
            d.at[r.Index, "verdict"] = "duplicate"
            d.at[r.Index, "duplicate_of"] = seen_m[k]
            d.at[r.Index, "duplicate_basis"] = "same_measurement_cordata"
            problems.append(f"cordata/{str(r.recheck_paper).split('/')[-1]}: {r.sample_id} repeats {seen_m[k]} (marked duplicate)")
        else:
            seen_m[k] = r.sample_id
# compounds the recheck split: one v1_1 index, rows now carrying different structures
split = (d[d.inchikey_v1_2 != ""].groupby("index").inchikey_v1_2.nunique())
split = split[split > 1].index
sp = d[d["index"].isin(split)][["index", "sample_id", "DOI", "SMILES", "SMILES_v1_1", "inchikey_v1_2", "recheck_paper"]]
OUT.mkdir(parents=True, exist_ok=True)
sp.sort_values(["index", "sample_id"]).to_csv(OUT / "compounds_split_v1_2.csv", index=False, encoding="utf-8")
# molecule table v1_2: one row per structure (InChIKey) over the rows a model would use
use = d[(d.inchikey_v1_2 != "") & ~d.verdict.isin(["not_in_source", "excluded_recheck", "duplicate"])]
mol = use.groupby("inchikey_v1_2").agg(
    SMILES=("SMILES", "first"), IUPAC=("IUPAC", lambda s: s.dropna().astype(str).mode().iat[0] if s.notna().any() else ""),
    index_v1_1=("index", lambda s: ";".join(str(i) for i in sorted(set(s.dropna())))),
    n_samples=("sample_id", "size"), n_rechecked=("recheck_paper", lambda s: int((s != "").sum())),
    smiles_changed=("SMILES_v1_1", lambda s: bool(s.notna().any()))).reset_index()

# method label of rows not yet read against their paper: in the rechecked Fe rows the "potentiodynamic
# polarization" label almost always held another method's value, so such rows are flagged, not changed
orig_method = d.Method_v1_1.where(d.Method_v1_1.notna(), d.Method)
is_rc = (d.recheck_paper != "") & (d.verdict != "added_from_source") & ~is_cd
d["method_label_risk"] = ""
for base in ("Fe",):
    sel = is_rc & (d.BaseMaterial == base) & (orig_method == "potentiodynamic polarization")
    if sel.sum() >= 50:
        kept = (d.Method[sel] == "potentiodynamic polarization").mean()
        if kept < 0.5:
            d.loc[~is_rc & (d.BaseMaterial == base) & (d.Method == "potentiodynamic polarization")
                  & (d.verdict != "added_from_source"), "method_label_risk"] = \
                f"PDP label held PDP in only {kept:.0%} of {int(sel.sum())} rechecked {base} rows"

OUT.mkdir(parents=True, exist_ok=True)
obj = d.reset_index(drop=True)
V11 = {f + "_v1_1" for f in FIELDS + ["DOI"]}
for c in obj.columns:
    if obj[c].dtype == object:
        if c in V11:  # null: field unchanged (or an added row); "": empty in v1_1 and filled from the paper
            obj[c] = obj[c].map(lambda v: None if v is pd.NA or v is None or (isinstance(v, float) and np.isnan(v))
                                else str(v))
        else:
            obj[c] = obj[c].map(lambda v: "" if v is None or v is pd.NA or (isinstance(v, float) and np.isnan(v))
                                else str(v))
obj.to_parquet(OUT / "excorr_corrected_v1_2.parquet", index=False)
obj.to_csv(OUT / "excorr_corrected_v1_2.csv", index=False, encoding="utf-8")
ch = pd.DataFrame(changes)
ch.to_csv(OUT / "changes_v1_2.csv", index=False, encoding="utf-8")
mol.to_parquet(OUT / "molecules_v1_2.parquet", index=False)
mol.to_csv(OUT / "molecules_v1_2.csv", index=False, encoding="utf-8")
# build stamp: inputs by hash, so the release can be rebuilt and checked byte for byte
import hashlib  # noqa: E402


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


rh = hashlib.sha256(b"".join(sha(p).encode() for p in results)).hexdigest()
ch_cd = hashlib.sha256(b"".join(sha(p).encode() for p in CD_RESULTS)).hexdigest()
(OUT / "BUILD_STAMP_v1_2.txt").write_text("\n".join([
    "release v1_2", f"v1_1 parquet sha256 {sha(REPO / 'corrected/excorr_corrected_v1_1.parquet')}",
    f"results/*.json: {len(results)} files, combined sha256 {rh}",
    f"results_cordata/*.json: {len(CD_RESULTS)} files, combined sha256 {ch_cd}", f"build_v1_2.py sha256 {sha(__file__)}",
    f"PROTOCOL.md sha256 {sha(HERE / 'PROTOCOL.md')}",
    f"PROTOCOL_CORDATA.md sha256 {sha(HERE / 'PROTOCOL_CORDATA.md')}", ""]), encoding="utf-8")

# changelog: per paper, every change with its locator
rc = d[(d.recheck_paper != "") & (d.verdict != "added_from_source") & ~is_cd]
pc = pd.Series([p.split(":")[0] for p in problems]).value_counts()
problems = [f"{k}: {v} rows not applied ({'; '.join(p.split(': ', 1)[1] for p in problems if p.startswith(k))[:200]})"
            for k, v in pc.items()]
lines = ["# ExCorr corrected release v1_2: CHANGELOG", "",
         "Built by `build_v1_2.py` from release v1_1 and the full-text recheck (`results/*.json`, protocol "
         "`PROTOCOL.md`). Every new value is the value printed in the cited paper (or in the true source where "
         "the citation was wrong), with its locator. v1_1 values are kept in `<field>_v1_1`; no row is deleted.",
         "", f"- rows rechecked against the full text: {len(rc)} in {rc.recheck_paper.nunique()} papers",
         f"- recheck verdicts: {rc.recheck_verdict.value_counts().to_dict()}",
         f"- actions: {rc.recheck_action.value_counts().to_dict()}",
         f"- field changes: {ch[~ch.field.isin(['ADDED', 'ADDED_CORDATA'])].field.value_counts().to_dict() if len(ch) else {}}",
         f"- rows added from the source (labelled method's value): {len(new_rows)}",
         f"- rows added via CORDATA (measurements of the Aveiro database, each read against its paper): "
         f"{int(is_cd.sum())} from {len(CD_RESULTS)} papers checked",
         f"- release verdicts now: {d.verdict.value_counts().to_dict()}", ""]
if problems:
    lines += ["## Not applied", ""] + [f"- {p}" for p in problems] + [""]
if is_cd.any():
    lines += ["## Rows added via CORDATA", "",
              "Each row holds the paper's values (locator in `recheck_locator`); where CORDATA's own entry differs "
              "from the paper, `recheck_changes` says how.", "",
              "| paper | rows | of them CORDATA differed from the paper |", "|---|---|---|"]
    for p, g in d[is_cd].groupby("recheck_paper"):
        lines.append(f"| {p.split('/', 1)[1]} | {len(g)} | {int(g.recheck_changes.str.contains('CORDATA differs').sum())} |")
    lines.append("")
for paper, g in rc.groupby("recheck_paper"):
    r = json.loads((HERE / "results" / f"{paper}.json").read_text(encoding="utf-8"))
    lines += [f"## {paper}", "", f"doi {r.get('doi', '')}"
              + (f"; true source {r['true_source_doi']}" if r.get("true_source_doi") else ""), "",
              r.get("summary", ""), "",
              f"verdicts {g.recheck_verdict.value_counts().to_dict()}; actions {g.recheck_action.value_counts().to_dict()}", ""]
    gc = ch[ch.paper == paper] if len(ch) else ch
    if len(gc):
        lines += ["| sample | field | v1_1 | v1_2 | locator |", "|---|---|---|---|---|"]
        for c in gc.itertuples():
            lines.append(f"| {c.sample_id} | {c.field} | {str(c.v1_1)[:60]} | {str(c.v1_2)[:60]} | {str(c.locator)[:50]} |")
        lines.append("")
    ex = g[g.recheck_action != "keep"]
    if len(ex):
        lines += [f"Excluded / duplicate: " + ", ".join(f"{s} ({a})" for s, a in zip(ex.sample_id, ex.recheck_action)), ""]
(OUT / "CHANGELOG_v1_2.md").write_text("\n".join(lines), encoding="utf-8")


def md(t):
    """DataFrame -> markdown table (index as first column)."""
    t = t.reset_index()
    out = ["| " + " | ".join(str(c) for c in t.columns) + " |", "|" + "---|" * len(t.columns)]
    out += ["| " + " | ".join(str(v) for v in r) + " |" for r in t.itertuples(index=False)]
    return "\n".join(out)


base = d.BaseMaterial.fillna("").replace("", "(none)")
status = pd.Series(np.where(is_cd, "added via CORDATA",
                            np.where(d.verdict == "added_from_source", "added from source",
                                     np.where(d.recheck_paper != "", "rechecked", "not rechecked"))), index=d.index)
mt = pd.crosstab((base[is_rc] + " / " + orig_method[is_rc].fillna("")).rename("base / label v1_1"),
                 d.Method[is_rc].rename("method of the stored value (v1_2)"))
mt = mt[mt.sum(axis=1) >= 10]
readme = (Path(HERE / "README_v1_2.template.md").read_text(encoding="utf-8")
          .replace("{{N_ROWS}}", str(len(d))).replace("{{N_V11}}", str(int((d.verdict != "added_from_source").sum())))
          .replace("{{N_RC}}", str(len(rc))).replace("{{N_PAPERS}}", str(rc.recheck_paper.str.replace(r"__(v0|rs|extra)$", "", regex=True).nunique()))
          .replace("{{N_ADDED}}", str(len(new_rows)))
          .replace("{{N_CHANGES}}", str(int((~ch.field.isin(["ADDED", "ADDED_CORDATA"])).sum())))
          .replace("{{N_CD}}", str(int(is_cd.sum()))).replace("{{N_CD_PAPERS}}", str(len(CD_RESULTS)))
          .replace("{{TAB_STATUS}}", md(pd.crosstab(base.rename("base"), status, margins=True)))
          .replace("{{TAB_VERDICT}}", md(pd.crosstab(d.verdict.rename("verdict"), d.check_level.astype(str).rename("check_level"), margins=True)))
          .replace("{{TAB_RECHECK}}", md(pd.crosstab(rc.recheck_verdict.rename("recheck verdict"), rc.recheck_action.rename("action"), margins=True)))
          .replace("{{TAB_FIELDS}}", md(ch[~ch.field.isin(["ADDED", "ADDED_CORDATA"])].field.value_counts()
                                        .rename("changes").to_frame()))
          .replace("{{TAB_METHOD}}", md(mt))
          .replace("{{N_RISK}}", str(int((d.method_label_risk != "").sum()))))
(OUT / "README_v1_2.md").write_text(readme, encoding="utf-8")
print(f"{len(rc)} rows rechecked, {len(ch)} changes, {len(new_rows)} added rows, {len(problems)} problems")
print("release verdicts:", d.verdict.value_counts().to_dict())
for p in problems[:10]:
    print("  ", p)

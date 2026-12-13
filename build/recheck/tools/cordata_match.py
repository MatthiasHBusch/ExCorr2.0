"""CORDATA (Aveiro web app export) against ExCorr v1_2: match measurements, list disagreements and CORDATA-only data.

    python -I -X utf8 tools/cordata_match.py [<release dir>]

Input: cordata/cordata_export_2026-10-27.tsv (every row of
https://datacor.shinyapps.io/cordata/, exported in the page on 27 Oct 2026) and the v1_2 release.

CORDATA stores replicate measurements as separate rows (Feiler 2020, Würger 2021); rows with the same paper,
structure, alloy, concentration, method, T, pH and synergist form one measurement whose IE is their mean.
A CORDATA measurement matches an ExCorr row when the paper (DOI, v1_2 or v1_1), the structure (InChIKey first
block of the largest fragment, v1_2 or v1_1 SMILES; stereo and salt form ignored) and the inhibitor
concentration (3 %, mM or ppm via CORDATA's molar mass) agree and, for Mg and Al, the alloy. Among several
candidates the one with the same method family, temperature and IE wins.

Writes into cordata/:
- cordata_measurements.csv: every CORDATA measurement with its ExCorr match (or none) and the comparison;
- disagreements.csv: matched pairs whose IE, concentration, temperature, pH or method family differ;
- citation_leads.csv: ExCorr rows not in their cited paper (not_in_source) or without a DOI that CORDATA holds
  with the same structure, concentration and IE under a paper ExCorr does not cite for them;
- cordata_only_papers.csv: CORDATA papers ExCorr does not hold, with rows per metal and whether the PDF is cached;
- cordata_only_rows.csv: CORDATA measurements without an ExCorr row (in CORDATA-only and in shared papers).
"""
import re
import sys
import urllib.parse
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
REPO = Path(__file__).resolve().parent.parent.parent      # root of the build tree
REL = Path(sys.argv[1]) if len(sys.argv) > 1 else REPO / "corrected"
OUT = REPO / "cordata"
PAPERS = REPO / "cache/papers"
PRE = re.compile(r"^https?://(dx\.)?doi\.org/", re.I)


def ndoi(v):
    if v is None or (isinstance(v, float) and np.isnan(v)):
        return ""
    m = re.search(r"10\.\d{4,9}/\S+", PRE.sub("", urllib.parse.unquote(str(v)).strip()))
    return m.group(0).rstrip(".").lower() if m else ""


def slug(doi):
    return re.sub(r'[/:<>;"|?*\\]', "_", doi)


_k = {}


def ckey(smi):
    """InChIKey first block of the largest fragment (connectivity; salt form and stereo ignored)."""
    smi = "" if smi is None or (isinstance(smi, float) and np.isnan(smi)) else str(smi)
    if smi not in _k:
        m = Chem.MolFromSmiles(smi) if smi else None
        if m is None:
            _k[smi] = ""
        else:
            big = max(Chem.GetMolFrags(m, asMols=True), key=lambda f: f.GetNumHeavyAtoms())
            _k[smi] = Chem.MolToInchiKey(big).split("-")[0]
    return _k[smi]


def fam(m):
    m = str(m).lower().strip()
    if not m:
        return ""
    if "frequency modulation" in m:
        return "EFM"
    if "imped" in m:
        return "EIS"
    if "resist" in m or m.startswith("linear polar"):
        return "LPR"
    if "current density" in m or "tafel" in m or "potentiodyn" in m:
        return "PDP"
    if "galvanostatic" in m or "cyclic" in m:
        return m.split()[0][:6].upper()
    if "weight" in m or "gravim" in m or "mass loss" in m:
        return "WL"
    if "hydrogen" in m or "h2" in m or "gasometric" in m:
        return "H2"
    if "image" in m or "optical" in m:
        return "OPT"
    return m[:12]


def num(v):
    try:
        f = float(v)
        return None if np.isnan(f) else f
    except (TypeError, ValueError):
        return None


def first(a, b):
    return b if a is None or (isinstance(a, float) and np.isnan(a)) or a is pd.NA else a


def alloy_n(a):
    a = re.sub(r"[^a-z0-9]", "", str(a).lower())
    a = re.sub(r"ppmfe$", "ppm", a)
    a = re.sub(r"^(aa\d{4})(t\d+|h\d+|o)$", r"\1", a)  # temper (AA2024-T3) is not in CORDATA's labels
    return {"mg08ca": "mgca", "carbonsteel": "steel", "mildsteel": "steel", "coldrolledsteel": "steel"}.get(a, a)


def close(a, b, rel=0.03):
    return a is not None and b is not None and abs(a - b) <= rel * max(abs(a), abs(b), 1e-12)


# --- CORDATA: rows -> measurements
c = pd.read_csv(OUT / "cordata_export_2026-10-27.tsv", sep="\t", dtype=str, keep_default_na=False)
c["doi"] = c.Link.map(ndoi)
# a link the app broke at a space ("http://dx.doi.org/ 10.5281/zenodo.4099803")
c.loc[c.Reference.str.startswith("Husaini") & (c.doi == ""), "doi"] = "10.5281/zenodo.4099803"
c["src"] = np.where(c.doi != "", c.doi, "ref:" + c.Reference.str.strip())
c["key"] = c.SMILES.map(ckey)
c["mw"] = c.Mol_weight.map(num)
c["c_mM"] = c.Inhib_Concentrat_M.map(num).map(lambda v: None if v is None else v * 1000)
c["T_C"] = c.Temperature_K.map(num).map(lambda v: None if v is None else round(v - 273.15, 2))
c["ie"] = c.Efficiency.map(num)
c["fam"] = c.Methodology.map(fam)
c["alloy_n"] = c.Alloy.map(alloy_n)
c["syn"] = c.Synergistic_Inhib_type.str.strip().replace("None", "")
gcols = ["metal", "src", "doi", "Reference", "key", "SMILES", "Inhibitor", "alloy_n", "Alloy", "Inhib_Concentrat_M",
         "Methodology", "fam", "Temperature_K", "pH", "Time_h", "Salt_Concentrat_M", "syn", "Synergistic_Inhib_M"]
meas = (c.groupby(gcols, dropna=False, sort=False)
        .agg(n_rep=("ie", "size"), ie_mean=("ie", "mean"), ie_all=("Efficiency", lambda s: "|".join(s)),
             cordata_no=("cordata_no", lambda s: "|".join(s)), mw=("mw", "first"), c_mM=("c_mM", "first"),
             T_C=("T_C", "first"), contributor=("Contributor", "first"))
        .reset_index())
meas.insert(0, "mid", [f"CD{i:05d}" for i in range(len(meas))])

# --- ExCorr v1_2
x = pd.read_parquet(REL / "excorr_corrected_v1_2.parquet")
x = x[x.verdict != "added_from_source"].copy()
x["d12"] = x.DOI.map(ndoi)
x["d11"] = [ndoi(first(a, b)) for a, b in zip(x.DOI_v1_1, x.DOI)]
x["k12"] = x.SMILES.map(ckey)
x["k11"] = [ckey(first(a, b)) for a, b in zip(x.SMILES_v1_1, x.SMILES)]
x["c12"] = x.Operating_Concentration_mM.map(num)
x["ppm"] = x.Operating_Concentration_ppm.map(num)
x["ie12"] = x.IE.map(num)
x["t12"] = x.Temperatue_Celsius.map(num)
x["f12"] = x.Method.map(fam)
x["f11"] = [fam(first(a, b)) for a, b in zip(x.Method_v1_1, x.Method)]
x["alloy_n"] = x.Alloy.map(alloy_n)
by_doi = {}
for i, a, b in zip(x.index, x.d12, x.d11):
    for d in {a, b} - {""}:
        by_doi.setdefault(d, []).append(i)
by_key = {}
for i, a, b in zip(x.index, x.k12, x.k11):
    for k in {a, b} - {""}:
        by_key.setdefault(k, []).append(i)


def conc_ok(m, i):
    cm, mw = m.c_mM, m.mw
    ce, pe = x.at[i, "c12"], x.at[i, "ppm"]
    if close(cm, ce):
        return True
    if ce is None and pe is not None and cm is not None and mw:
        return close(cm, pe / mw)
    return cm is None and ce is None and pe is None


def alloy_ok(m, i):
    if m.metal in ("Mg", "Al", "Cu", "Zn"):
        return m.alloy_n == x.at[i, "alloy_n"] or not x.at[i, "alloy_n"]
    return True


rows = []
used = set()
for m in meas.itertuples(index=False):
    # only rows a user of the release would keep: a duplicate row may repeat another compound's measurement
    # (Winkler 2016: 0917-01), so the CORDATA measurement it seems to hold can still be missing
    cand = [i for i in by_doi.get(m.doi, []) if m.key and m.key in (x.at[i, "k12"], x.at[i, "k11"])
            and alloy_ok(m, i) and x.at[i, "verdict"] not in ("duplicate", "not_in_source", "excluded_recheck")]
    cc = [i for i in cand if conc_ok(m, i)]

    def score(i):
        ph, mph = num(x.at[i, "pH"]), num(m.pH)
        return ((m.fam in (x.at[i, "f12"], x.at[i, "f11"])) * 4
                + (ph is not None and mph is not None and abs(ph - mph) <= 0.6) * 3
                + (x.at[i, "t12"] is not None and m.T_C is not None and abs(x.at[i, "t12"] - m.T_C) < 1.6) * 2
                + (x.at[i, "ie12"] is not None and m.ie_mean is not None and abs(x.at[i, "ie12"] - m.ie_mean) <= 1)
                * 3 + (i not in used))
    r = m._asdict()
    if not by_doi.get(m.doi):
        r["status"] = "paper_not_in_excorr"
    elif not cc:
        r["status"] = "no_excorr_row" if not cand else "excorr_other_conc"
        r["excorr_conc_mM"] = "|".join(sorted({str(x.at[i, "c12"]) for i in cand}))[:80]
    else:
        b = max(cc, key=score)
        used.add(b)
        e = x.loc[b]
        r.update({"status": "matched", "sample_id": e.sample_id, "excorr_verdict": e.verdict,
                  "excorr_check_level": e.check_level, "excorr_recheck_paper": e.recheck_paper,
                  "excorr_IE": e.ie12, "excorr_method": e.Method, "excorr_fam": e.f12, "excorr_T_C": e.t12,
                  "excorr_pH": num(e.pH), "excorr_c_mM": e.c12, "excorr_alloy": e.Alloy,
                  "excorr_electrolyte": e.AggressiveComponent, "excorr_ie_quantity": e.ie_quantity,
                  "n_candidates": len(cc)})
        diffs = []
        reps = [num(v) for v in m.ie_all.split("|")]
        if e.ie12 is not None and m.ie_mean is not None and abs(e.ie12 - m.ie_mean) > 1 \
                and not any(v is not None and abs(e.ie12 - v) <= 0.5 for v in reps):
            diffs.append("IE")
        if m.fam and e.f12 and m.fam != e.f12:
            diffs.append("method")
        if e.t12 is not None and m.T_C is not None and abs(e.t12 - m.T_C) >= 1.6:
            diffs.append("T")
        ph = num(e.pH)
        if ph is not None and num(m.pH) is not None and abs(ph - num(m.pH)) > 0.6:
            diffs.append("pH")
        r["diffs"] = ",".join(diffs)
    rows.append(r)
mm = pd.DataFrame(rows)
OUT.mkdir(parents=True, exist_ok=True)
mm.to_csv(OUT / "cordata_measurements.csv", index=False, encoding="utf-8")
dis = mm[(mm.status == "matched") & (mm.diffs.fillna("") != "")]
dis.to_csv(OUT / "disagreements.csv", index=False, encoding="utf-8")

# --- citation leads: ExCorr rows not in their cited paper (or without DOI) that CORDATA holds elsewhere
lead = []
xs = x[x.verdict.isin(["not_in_source", "excluded_recheck"]) | (x.d12 == "")]
for i, e in xs.iterrows():
    for k in {e.k12, e.k11} - {""}:
        for m in meas[meas.key == k].itertuples(index=False):
            if m.doi and m.doi in (e.d12, e.d11):
                continue
            if not (alloy_ok(m, i) and conc_ok(m, i)):
                continue
            reps = [num(v) for v in m.ie_all.split("|")]
            if e.ie12 is None or not any(v is not None and abs(e.ie12 - v) <= 0.5 for v in reps + [m.ie_mean]):
                continue
            lead.append({"sample_id": e.sample_id, "excorr_verdict": e.verdict, "excorr_doi": e.d12,
                         "excorr_IE": e.ie12, "excorr_alloy": e.Alloy, "excorr_c_mM": e.c12, "excorr_method": e.Method,
                         "cordata_mid": m.mid, "cordata_doi": m.doi, "cordata_ref": m.Reference, "cordata_ie": m.ie_all,
                         "cordata_method": m.Methodology, "cordata_alloy": m.Alloy})
pd.DataFrame(lead).drop_duplicates().to_csv(OUT / "citation_leads.csv", index=False, encoding="utf-8")

# --- CORDATA-only data
only = mm[mm.status != "matched"]
only.to_csv(OUT / "cordata_only_rows.csv", index=False, encoding="utf-8")
cached = {p.stem.lower() for p in PAPERS.glob("*.pdf")} | {p.stem.lower() for p in PAPERS.glob("*.html")}
pp = (only[only.status == "paper_not_in_excorr"].groupby(["src", "doi", "Reference"])
      .agg(metals=("metal", lambda s: ",".join(sorted(set(s)))), measurements=("mid", "size"),
           rows=("n_rep", "sum")).reset_index().sort_values("rows", ascending=False))
pp["slug"] = pp.doi.map(lambda d: slug(d) if d else "")
pp["cached"] = pp.slug.str.lower().isin(cached)
pp.to_csv(OUT / "cordata_only_papers.csv", index=False, encoding="utf-8")

print(f"CORDATA rows {len(c)} -> measurements {len(meas)} ({int((meas.n_rep > 1).sum())} with replicates)")
print("status:", mm.status.value_counts().to_dict())
mt = mm[mm.status == "matched"]
print(f"matched {len(mt)} measurements to {mt.sample_id.nunique()} ExCorr rows; by metal {mt.metal.value_counts().to_dict()}")
print("disagreements:", dis.diffs.str.split(",").explode().value_counts().to_dict(), f"({len(dis)} pairs)")
print("  on ExCorr rows read against the paper (check_level 3):",
      int((dis.excorr_check_level.astype(str) == "3").sum()))
print(f"citation leads: {len(lead)} (ExCorr rows {len({l['sample_id'] for l in lead})})")
print(f"CORDATA-only papers: {len(pp)} ({int(pp.rows.sum())} rows; cached {int(pp.cached.sum())}); "
      f"by metal {only[only.status == 'paper_not_in_excorr'].metal.value_counts().to_dict()}")
print("CORDATA measurements in shared papers without an ExCorr row:",
      only[only.status != "paper_not_in_excorr"].groupby("metal").size().to_dict())

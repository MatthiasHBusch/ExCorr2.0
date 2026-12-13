"""Manifest of ExCorr v1_1 sources for the full-text recheck (read-only on the release).

    python -I -X utf8 build_manifest.py

One row per source_key with open rows (untested / unverifiable / suspicious / not_in_source):
DOI (ExCorr DOI field, else the Crossref candidates of the earlier check of ExCorr 1, else a Crossref title search),
publisher route, PII for Elsevier, number of open rows, rows in the P2 estimable cells.
Crossref answers are cached in crossref_cache.json next to this script.
"""
import json
import re
import time
import urllib.parse
import urllib.request
from difflib import SequenceMatcher
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parent      # root of the build tree
REL = REPO / "corrected/excorr_corrected_v1_1.parquet"
CACHE = HERE / "crossref_cache.json"
OPEN = ["untested", "unverifiable", "suspicious", "not_in_source"]

cache = json.loads(CACHE.read_text(encoding="utf-8")) if CACHE.exists() else {}


def crossref(url):
    if url not in cache:
        req = urllib.request.Request(url, headers={"User-Agent": "excorr-recheck/0.1 (research audit)"})
        try:
            with urllib.request.urlopen(req, timeout=30) as r:
                cache[url] = json.loads(r.read().decode("utf-8"))
        except Exception as e:  # noqa: BLE001
            cache[url] = {"error": str(e)}
        time.sleep(0.15)
    return cache[url]


def clean_doi(s):
    s = "" if pd.isna(s) else str(s).strip().lower()
    s = re.sub(r"^https?://(dx\.)?doi\.org/", "", s).replace("doi:", "").strip()
    return s if re.match(r"^10\.\d{4,9}/\S+$", s) else ""


d = pd.read_parquet(REL)
d["doi"] = d.DOI.map(clean_doi)
d.loc[d.doi == "", "doi"] = d.source_key.astype(str).str.extract(r"^doi:(10\..+)$")[0].fillna("").str.lower()
od = d[d.verdict.isin(OPEN)].copy()

# P2 estimable cells (same canonical map as the P2 checks)
fe = (od.BaseMaterial.astype(str).str.strip() == "Fe") & od.Alloy.astype(str).str.lower().str.contains("steel") \
     & od.Method.astype(str).str.lower().str.contains("polari")
al = (od.BaseMaterial.astype(str).str.strip() == "Al") & (od.Alloy.astype(str).str.strip() == "powder")
mg = (od.BaseMaterial.astype(str).str.strip() == "Mg") & od.Method.astype(str).str.contains("H2", case=False)
od["p2cell"] = fe | al | mg

refc = json.loads((REPO / "db/ref_candidates.json").read_text(encoding="utf-8"))

# DOIs found by the resolution agent (doi_resolution.csv: author, year, journal and topic agree)
resolved = {}
if (HERE / "doi_resolution.csv").exists():
    dr = pd.read_csv(HERE / "doi_resolution.csv", keep_default_na=False)
    dr = dr[(dr.doi != "") & (pd.to_numeric(dr.confidence, errors="coerce") >= 0.8)]
    resolved = dict(zip(dr.source_key, dr.doi.str.lower()))

rows = []
for sk, g in od.groupby("source_key"):
    dois = g.doi[g.doi != ""]
    doi, how = (dois.mode().iloc[0], "excorr_doi") if len(dois) else ("", "")
    year = pd.to_numeric(g.Year, errors="coerce").dropna()
    year = int(year.mode().iloc[0]) if len(year) else None
    title_hint = ""
    if not doi and sk in refc:
        rc = refc[sk]
        surname = re.split(r"[ ,]", str(rc.get("db_reference") or ""))[0].lower()
        c = [x for x in rc.get("candidates", []) if x.get("year_matches")
             and surname and surname[:5] in str(x.get("first_author", "")).lower()]
        titles = {x["title"].lower() for x in c}
        if len(titles) == 1:
            doi, how = c[0]["doi"].lower(), "audit_crossref_candidate"
    m = re.match(r"^ref:(.+)\|(\d{4}|\?{4})$", sk)
    if not doi and m and len(m.group(1)) > 40 and "," not in m.group(1)[:20]:
        title_hint = m.group(1)
        q = urllib.parse.quote(title_hint)
        res = crossref(f"https://api.crossref.org/works?query.bibliographic={q}&rows=3&select=DOI,title,issued")
        for it in res.get("message", {}).get("items", []):
            t = (it.get("title") or [""])[0]
            if SequenceMatcher(None, t.lower(), title_hint.lower()).ratio() > 0.9:
                doi, how = it["DOI"].lower(), "crossref_title"
                break
    if not doi and sk in resolved:
        doi, how = resolved[sk], "agent_crossref"
    pii = ""
    if doi.startswith("10.1016/"):
        res = crossref(f"https://api.crossref.org/works/{urllib.parse.quote(doi)}")
        alt = res.get("message", {}).get("alternative-id", []) if isinstance(res, dict) else []
        pii = next((a for a in alt if re.match(r"^S?\d{4}", a) or a.startswith("S")), "")
    rows.append({
        "source_key": sk, "doi": doi, "doi_how": how, "pii": pii, "year": year,
        "journal": str(g.Journal.dropna().iloc[0]) if g.Journal.notna().any() else "",
        "n_open": len(g), "n_p2cell": int(g.p2cell.sum()),
        "n_pct": int((g.ie_quantity == "percent_efficiency_as_reported").sum()),
        "bases": ",".join(sorted(g.BaseMaterial.dropna().astype(str).str.strip().unique())),
        "verdicts": ";".join(f"{k}:{v}" for k, v in g.verdict.value_counts().items()),
        "title_hint": title_hint,
    })

CACHE.write_text(json.dumps(cache), encoding="utf-8")
man = pd.DataFrame(rows)
man["publisher"] = man.doi.str.split("/").str[0].map({
    "10.1016": "elsevier", "10.1002": "wiley", "10.1108": "emerald", "10.1039": "rsc", "10.1179": "tandf",
    "10.1080": "tandf", "10.1134": "springer", "10.1007": "springer", "10.1038": "nature", "10.1021": "acs",
    "10.1155": "hindawi", "10.1186": "springer", "10.31788": "other", "10.46912": "other",
    "10.1023": "springer", "10.3390": "mdpi", "10.1149": "ecs", "10.1115": "asme", "10.5012": "kcs",
    "10.5006": "nace", "10.1515": "degruyter"}).fillna("other")
man.loc[man.doi == "", "publisher"] = "no_doi"
man = man.sort_values(["n_p2cell", "n_open"], ascending=False)
man.to_csv(HERE / "manifest.csv", index=False)
print(len(man), "sources;", man.n_open.sum(), "open rows;", (man.doi != "").sum(), "with DOI covering",
      man.n_open[man.doi != ""].sum(), "rows")
print(man.groupby("doi_how").n_open.agg(["size", "sum"]))
print(man.groupby("publisher").n_open.agg(["size", "sum"]).sort_values("sum", ascending=False))

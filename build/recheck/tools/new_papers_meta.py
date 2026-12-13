"""Citation data from Crossref for the papers of the new runs (n01, n02, n01x): mendeley/new_papers_meta.csv.

    python -I -X utf8 tools/new_papers_meta.py

One line per paper: slug, resolved_doi, crossref_title_best, crossref_journal, year, families (author family names).
build_v2_0.py appends these to the paper table the mined block takes its citations from. Only the DOI goes to
api.crossref.org, with a generic client name.
"""
import time
from pathlib import Path

import pandas as pd
import requests

HERE = Path(__file__).resolve().parent.parent
MD = HERE / "mendeley"
slugs = []
for b in ("n01", "n02"):
    f = MD / f"batch_{b}_slugs.txt"
    if f.exists():
        slugs += f.read_text(encoding="utf-8").split()
slugs += ["10.1016_j.corsci.2025.112903", "10.1038_s41529-024-00435-z"]
plan = pd.read_csv(HERE.parent / "screen" / "fetch_plan_new_2026-11-20.csv")
DOI = dict(zip(plan.slug, plan.doi))          # a DOI can hold more than one "/", so the slug does not give it back
rows, s = [], requests.Session()
for slug in sorted(set(slugs)):
    doi = DOI[slug]
    r = s.get("https://api.crossref.org/works/" + requests.utils.quote(doi, safe="/"), headers={"User-Agent": "excorr-recheck/1.0"}, timeout=40)
    assert r.status_code == 200, (doi, r.status_code)
    m = r.json()["message"]
    assert m["DOI"].lower() == doi.lower(), (doi, m["DOI"])
    year = (m.get("published-print") or m.get("published-online") or m.get("issued") or {}).get("date-parts", [[None]])[0][0]
    rows.append({"slug": slug, "resolved_doi": m["DOI"].lower(), "crossref_title_best": (m.get("title") or [""])[0],
                 "crossref_journal": (m.get("container-title") or [""])[0], "year": year,
                 "families": ", ".join(a.get("family", "") for a in m.get("author", []) if a.get("family"))})
    time.sleep(0.3)
# a dataset, not a paper (run n03x): its DOI is registered with DataCite, so the line is written by hand from the record
# (screen/datasets/4tu_ozkan2024/record.json)
rows.append({"slug": "10.4121_4de7f57f-b694-4cf1-b8a5-69c10e865568.v1", "resolved_doi": "10.4121/4de7f57f-b694-4cf1-b8a5-69c10e865568.v1",
             "crossref_title_best": "Dataset for PhD Dissertation: Corrosion Inhibition of Aerospace Alloys Through Organic Molecules",
             "crossref_journal": "4TU.ResearchData", "year": 2025, "families": "Özkan"})
t = pd.DataFrame(rows)
t.to_csv(MD / "new_papers_meta.csv", index=False)
print(len(t), "papers;", t.year.value_counts().sort_index().to_dict())

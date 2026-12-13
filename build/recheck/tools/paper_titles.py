"""Titles of the papers that the dataset holds only through the ExCorr 1 and CORDATA blocks (Crossref).

    python -I -X utf8 tools/paper_titles.py PAPERS.csv      writes paper_titles.csv (resumes)

In those blocks the reference field holds the author list, not the title, so `papers_v2_0.csv` has no title for
them. The comparison with the earlier collections links rows of the Gong collection to a paper by its title,
which fails for these papers. For every DOI of PAPERS.csv whose blocks
contain no mined block the script asks Crossref for the work's metadata. The request carries no personal data
(plain User-Agent, no mailto). `paper_titles.csv`: DOI (lower case), title, authors, year, journal, status.
"""
import csv
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent.parent
OUT = HERE / "paper_titles.csv"
FIELDS = ["DOI", "title", "authors", "year", "journal", "status"]


def ask(doi):
    url = "https://api.crossref.org/works/" + urllib.parse.quote(doi, safe="")
    req = urllib.request.Request(url, headers={"User-Agent": "excorr-recheck/1.0"})
    err = None
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=40) as f:
                return json.load(f)["message"]
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return None
            err = e
        except Exception as e:      # noqa: BLE001  (a network hiccup: wait and try again)
            err = e
        time.sleep(3 * (attempt + 1))
    raise err


def main():
    p = pd.read_csv(sys.argv[1], dtype=str).fillna("")
    p = p[p.DOI.str.strip().str.startswith("10.") & ~p.blocks.str.contains("mined")]
    dois = sorted({s.strip().lower() for s in p.DOI})
    done = set()
    if OUT.exists():
        done = set(pd.read_csv(OUT, dtype=str).fillna("").DOI)
    new = not OUT.exists()
    with OUT.open("a", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        if new:
            w.writeheader()
        for i, doi in enumerate(dois):
            if doi in done:
                continue
            try:
                m = ask(doi)
            except Exception as e:      # noqa: BLE001
                print("failed", doi, type(e).__name__, flush=True)
                continue
            if m is None:
                w.writerow({"DOI": doi, "status": "not in Crossref"})
            else:
                title = " ".join((m.get("title") or [""])[0].split())
                authors = ", ".join(" ".join(x for x in (a.get("given", ""), a.get("family", "")) if x)
                                    for a in m.get("author", []))
                parts = (m.get("issued", {}).get("date-parts") or [[None]])[0]
                journal = (m.get("container-title") or [""])[0]
                w.writerow({"DOI": doi, "title": title, "authors": authors, "year": parts[0] or "",
                            "journal": journal, "status": "ok" if title else "no title"})
            f.flush()
            if i % 50 == 0:
                print(i, "of", len(dois), flush=True)
            time.sleep(0.3)
    t = pd.read_csv(OUT, dtype=str).fillna("")
    print("papers asked:", len(dois), "| in file:", len(t), "|", t.status.value_counts().to_dict())


if __name__ == "__main__":
    main()

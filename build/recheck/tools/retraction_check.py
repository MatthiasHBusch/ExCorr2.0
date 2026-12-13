"""Systematic check of the dataset's papers for retractions and other editorial notices (Crossref).

    python -I -X utf8 tools/retraction_check.py TABLE.parquet      writes retraction_check.csv (resumes)

For every DOI of the table the script asks Crossref for the works that update it (filter `updates:<doi>`):
retractions, withdrawals, expressions of concern, corrections. The request carries no personal data (plain
User-Agent, no mailto). `retraction_check.csv`: DOI, n_notices, types, notices (DOI and title of each), checked.
Retractions found here go into `retracted.csv` by hand, after a look at the notice.
"""
import csv
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent.parent
OUT = HERE / "retraction_check.csv"


def ask(doi):
    url = "https://api.crossref.org/works?" + urllib.parse.urlencode(
        {"filter": f"updates:{doi}", "rows": "20", "select": "DOI,title,update-to,type"})
    req = urllib.request.Request(url, headers={"User-Agent": "excorr-recheck/1.0"})
    for attempt in range(4):
        try:
            with urllib.request.urlopen(req, timeout=40) as f:
                return json.load(f)["message"]["items"]
        except Exception as e:      # noqa: BLE001  (a network hiccup: wait and try again)
            err = e
            time.sleep(3 * (attempt + 1))
    raise err


def main():
    d = pd.read_parquet(sys.argv[1], columns=["DOI"])
    dois = sorted({s.strip() for s in d.DOI.dropna().astype(str) if s.strip().startswith("10.")}, key=str.lower)
    done = set()
    if OUT.exists():
        done = set(pd.read_csv(OUT, dtype=str, keep_default_na=False).DOI.str.lower())
    new = not OUT.exists()
    with OUT.open("a", encoding="utf-8", newline="") as h:
        w = csv.writer(h)
        if new:
            w.writerow(["DOI", "n_notices", "types", "notices", "checked"])
        for n, doi in enumerate(dois):
            if doi.lower() in done:
                continue
            try:
                items = ask(doi)
            except Exception as e:      # noqa: BLE001
                w.writerow([doi, "", "error", str(e)[:200], time.strftime("%Y-%m-%d")])
                continue
            types, notes = [], []
            for it in items:
                for u in it.get("update-to") or []:
                    if str(u.get("DOI", "")).lower() == doi.lower():
                        types.append(u.get("type", ""))
                notes.append(f"{it.get('DOI')}: {(it.get('title') or [''])[0][:120]}")
            w.writerow([doi, len(items), ";".join(sorted(set(types))), " | ".join(notes), time.strftime("%Y-%m-%d")])
            h.flush()
            time.sleep(0.12)
            if n % 200 == 0:
                print(n, "of", len(dois), flush=True)
    r = pd.read_csv(OUT, dtype=str, keep_default_na=False)
    print("checked", len(r), "| with a notice:", int((r.n_notices.replace("", "0").astype(int) > 0).sum()),
          "| types:", r.types[r.types != ""].value_counts().to_dict())


if __name__ == "__main__":
    main()

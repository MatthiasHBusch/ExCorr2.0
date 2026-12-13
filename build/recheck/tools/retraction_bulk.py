"""All retraction-type notices Crossref knows, matched against the DOIs of the dataset.

    python -I -X utf8 tools/retraction_bulk.py TABLE.parquet      writes retraction_bulk.csv

Pages through `filter=update-type:<type>` for retraction, withdrawal, removal and expression_of_concern (cursor,
1000 notices a page) and keeps the notices whose `update-to` names a DOI of the table. No personal data in the
request (plain User-Agent, no mailto). Faster than one request per DOI (tools/retraction_check.py).
"""
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent.parent
d = pd.read_parquet(sys.argv[1], columns=["DOI"])
ours = {s.strip().lower() for s in d.DOI.dropna().astype(str) if s.strip().startswith("10.")}
hits, seen = [], 0
for typ in ("retraction", "withdrawal", "removal", "expression_of_concern"):
    cursor = "*"
    while True:
        url = "https://api.crossref.org/works?" + urllib.parse.urlencode(
            {"filter": f"update-type:{typ}", "rows": "1000", "cursor": cursor, "select": "DOI,title,update-to"})
        req = urllib.request.Request(url, headers={"User-Agent": "excorr-recheck/1.0"})
        for attempt in range(5):
            try:
                with urllib.request.urlopen(req, timeout=120) as f:
                    msg = json.load(f)["message"]
                break
            except Exception as e:      # noqa: BLE001
                err = e
                time.sleep(5 * (attempt + 1))
        else:
            raise err
        items = msg["items"]
        if not items:
            break
        seen += len(items)
        for it in items:
            for u in it.get("update-to") or []:
                if str(u.get("DOI", "")).lower() in ours:
                    hits.append(dict(DOI=u["DOI"].lower(), type=u.get("type", ""), notice=it.get("DOI"),
                                     title=(it.get("title") or [""])[0][:160], source=u.get("source", "")))
        cursor = msg["next-cursor"]
        print(typ, seen, "notices read,", len(hits), "hits", flush=True)
        time.sleep(0.5)
pd.DataFrame(hits, columns=["DOI", "type", "notice", "title", "source"]).drop_duplicates().sort_values(["DOI", "type"]).to_csv(
    HERE / "retraction_bulk.csv", index=False, encoding="utf-8")
print("papers of the dataset with a notice:", len({h["DOI"] for h in hits}), "| notices read:", seen)

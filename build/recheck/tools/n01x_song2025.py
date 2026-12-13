"""Song et al. 2025 (Corros. Sci. 250, 112903; 10.1016/j.corsci.2025.112903): the AZ31 screen, read from Table S2 of
the supplement by script (a 257-row Word table; no transcription).

    python -I -X utf8 tools/n01x_song2025.py table      mendeley/n01x/song2025_tableS2.csv (as printed, cell by cell)
    python -I -X utf8 tools/n01x_song2025.py pubchem    structures by CAS number and by name -> mendeley/n01x/song2025_structures.csv

Sources: external/1-s2.0-S0010938X25002306-mmc1.docx (the supplement as published) and the paper's PDF.
The table has two sections; the 24 rows of "Dissolution modulators for validation" repeat rows of "All dissolution
modulators" with the same values and are marked as duplicates. The row for NaCl (the blank) has no efficiency.

Structures: PubChem is asked for the CAS number and, separately, for the printed name; the two answers are compared
by the first InChIKey block of the largest fragment. Agreement -> the structure PubChem gives for the CAS number
(the purchased form, salts included). Everything else is listed for a reading by hand. Only the query string goes to
PubChem; nothing else leaves this machine.
"""
import json
import re
import sys
import time
from pathlib import Path

import docx
import pandas as pd
import requests

HERE = Path(__file__).resolve().parent.parent
OUT = HERE / "mendeley" / "n01x"
SRC = HERE.parent / "external" / "1-s2.0-S0010938X25002306-mmc1.docx"
COLS = ["concentration", "name", "structure_cell", "cas", "ie_p", "iesym_p", "ip_p", "pf"]
PM = re.compile(r"^\s*([-−]?\d+(?:\.\d+)?)\s*±\s*(\d+(?:\.\d+)?)\s*$")


def table():
    OUT.mkdir(parents=True, exist_ok=True)
    t = docx.Document(SRC).tables[2]
    rows = [[c.text.strip() for c in r.cells] for r in t.rows]
    assert rows[0][:2] == ["Concentration (mM)", "Dissolution modulator"] and rows[0][4] == "IE-P (%)", rows[0]
    out, section = [], ""
    for k, r in enumerate(rows[1:], 2):                # k = row number in the Word table, header = 1
        if len(set(r)) == 1:
            section = r[0]
            continue
        d = dict(zip(COLS, r), section=section, row=k)
        m = PM.match(d["ie_p"])
        d["ie"], d["ie_sd"] = (float(m.group(1).replace("−", "-")), float(m.group(2))) if m else (None, None)
        out.append(d)
    f = pd.DataFrame(out)
    first = f[f.section.str.startswith("All")].set_index(f.name.str.lower()[f.section.str.startswith("All")])
    dup = []
    for d in f.itertuples():
        twin = first.loc[[d.name.lower()]] if d.section.startswith("Dissolution modulators for validation") and d.name.lower() in first.index else None
        dup.append(int(twin.row.iloc[0]) if twin is not None and (twin.ie_p.iloc[0], twin.cas.iloc[0]) == (d.ie_p, d.cas) else 0)
    f["duplicate_of_row"] = dup
    f.to_csv(OUT / "song2025_tableS2.csv", index=False)
    print(len(f), "rows;", (f.duplicate_of_row > 0).sum(), "validation rows repeat a row of the main list;",
          f.ie.isna().sum(), "without an efficiency;", f.name.str.lower().nunique(), "names")
    print("concentration cells:", f.concentration.value_counts().to_dict())


def ask(session, q, cache):
    if q in cache:
        return cache[q]
    url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/" + requests.utils.quote(q, safe="") + \
          "/property/IsomericSMILES,ConnectivitySMILES,InChIKey,Title,MolecularFormula/JSON"
    try:
        r = session.get(url, headers={"User-Agent": "excorr-recheck/1.0"}, timeout=40)
        ans = r.json().get("PropertyTable", {}).get("Properties", []) if r.status_code == 200 else []
        cache[q] = ans if r.status_code in (200, 404) else None
    except Exception:  # noqa: BLE001
        cache[q] = None
    time.sleep(0.25)
    return cache[q]


def pubchem():
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from v2_harmonize import mol_info
    f = pd.read_csv(OUT / "song2025_tableS2.csv", dtype=str, keep_default_na=False)
    cf = OUT / "pubchem_cache.json"
    cache = json.loads(cf.read_text(encoding="utf-8")) if cf.exists() else {}
    s = requests.Session()
    rows = []
    for d in f[f.duplicate_of_row == "0"].itertuples():
        by_cas = ask(s, d.cas, cache) if re.fullmatch(r"\d+-\d\d-\d", d.cas) else []
        name = re.sub(r"\s*\(.*?\)\s*", " ", d.name).replace("′", "'").strip()
        by_name = ask(s, name, cache)

        def smi(a):
            return (a[0].get("IsomericSMILES") or a[0].get("SMILES") or a[0].get("ConnectivitySMILES") or "") if a else ""
        sc, sn = smi(by_cas), smi(by_name)
        kc, kn = mol_info(sc)["inchikey_skeleton"] if sc else "", mol_info(sn)["inchikey_skeleton"] if sn else ""
        status = ("agree" if kc and kc == kn else "cas only" if kc and not kn else "name only" if kn and not kc
                  else "differ" if kc and kn else "none")
        rows.append({"row": d.row, "name": d.name, "cas": d.cas, "status": status, "n_cas_hits": len(by_cas or []),
                     "smiles_cas": sc, "title_cas": (by_cas[0].get("Title") if by_cas else ""),
                     "smiles_name": sn, "title_name": (by_name[0].get("Title") if by_name else "")})
        if len(rows) % 40 == 0:
            cf.write_text(json.dumps(cache), encoding="utf-8")
            print(len(rows), "done", flush=True)
    cf.write_text(json.dumps(cache), encoding="utf-8")
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "song2025_structures.csv", index=False)
    print(r.status.value_counts().to_dict(), "; several PubChem hits for a CAS number:", int((r.n_cas_hits > 1).sum()))


if __name__ == "__main__":
    {"table": table, "pubchem": pubchem}[sys.argv[1]]()

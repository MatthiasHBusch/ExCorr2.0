"""Validate one recheck result file against its brief.  python -I -X utf8 check_result.py results/<slug>.json"""
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
VERDICTS = {"confirmed", "mismatch", "not_in_source", "ambiguous"}
SEV = {"critical", "major", "minor", "info"}
CAT = {"value_ie", "value_method", "value_conc", "value_conditions", "units", "identity",
       "provenance_citation", "duplicate_row", "implausible", "other"}

ACTIONS = {"keep", "exclude", "duplicate"}
FIELDS = {"IE", "Method", "Temperatue_Celsius", "duration_h", "pH", "Operating_Concentration_mM",
          "Operating_Concentration_ppm", "AggressiveComponent", "Alloy", "BaseMaterial", "SMILES", "IUPAC",
          "source_doi"}
NUMERIC = {"IE", "Temperatue_Celsius", "duration_h", "pH", "Operating_Concentration_mM", "Operating_Concentration_ppm"}
METHODS = {"potentiodynamic polarization", "impedance", "weight loss", "gravimetry", "H2 evolution",
           "linear polarization resistance", "polarization resistance", "optical inspection", "thermometric"}
try:
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
except ImportError:
    Chem = None
# --strict: also require the machine-readable corrections (PROTOCOL.md); default for new results
STRICT = "--lenient" not in sys.argv
sys.argv = [a for a in sys.argv if a != "--lenient"]
p = Path(sys.argv[1])
r = json.loads(p.read_text(encoding="utf-8"))
errs = []
for k in ("paper", "doi", "status", "is_data_source", "provenance", "summary", "rows"):
    if k not in r:
        errs.append(f"missing key {k}")
brief = pd.read_csv(HERE / "briefs" / f"{r.get('paper', p.stem)}.csv", dtype=str, keep_default_na=False)
want = set(brief.sample_id[brief.verify == "1"])
seen = [x.get("sample_id") for x in r.get("rows", [])]
dup = {s for s in seen if seen.count(s) > 1}
if dup:
    errs.append(f"duplicate sample_ids: {sorted(dup)[:10]}")
if want - set(seen):
    errs.append(f"{len(want - set(seen))} verify=1 rows missing, e.g. {sorted(want - set(seen))[:8]}")
if set(seen) - set(brief.sample_id):
    errs.append(f"unknown sample_ids: {sorted(set(seen) - set(brief.sample_id))[:8]}")
for x in r.get("rows", []):
    if x.get("verdict") not in VERDICTS:
        errs.append(f"{x.get('sample_id')}: bad verdict {x.get('verdict')}")
    if x.get("verdict") == "mismatch" and not x.get("mismatches"):
        errs.append(f"{x.get('sample_id')}: mismatch without mismatches")
    for m in x.get("mismatches", []):
        if m.get("severity") not in SEV or m.get("category") not in CAT:
            errs.append(f"{x.get('sample_id')}: bad severity/category {m.get('severity')}/{m.get('category')}")
    if not isinstance(x.get("confidence"), (int, float)):
        errs.append(f"{x.get('sample_id')}: confidence missing")
    if STRICT:
        sid = x.get("sample_id")
        if x.get("action") not in ACTIONS:
            errs.append(f"{sid}: action missing or not one of {sorted(ACTIONS)}")
        if x.get("action") == "duplicate" and not x.get("duplicate_of"):
            errs.append(f"{sid}: duplicate without duplicate_of")
        if x.get("verdict") == "mismatch" and x.get("action") == "keep" and not x.get("corrections"):
            errs.append(f"{sid}: mismatch kept without corrections")
        for c in x.get("corrections") or []:
            f = c.get("field")
            if f not in FIELDS:
                errs.append(f"{sid}: correction field {f!r} not allowed")
            elif f in NUMERIC and c.get("new") is not None and not isinstance(c.get("new"), (int, float)):
                errs.append(f"{sid}: {f} new value must be a number, got {c.get('new')!r}")
            elif f == "Method" and c.get("new") not in METHODS:
                errs.append(f"{sid}: Method {c.get('new')!r} not in vocabulary")
            elif f == "SMILES" and (Chem is None or Chem.MolFromSmiles(str(c.get("new")), sanitize=True) is None):
                errs.append(f"{sid}: SMILES does not parse: {c.get('new')!r}")
        for a in x.get("additions") or []:
            if a.get("Method") not in METHODS or not isinstance(a.get("IE"), (int, float)):
                errs.append(f"{sid}: bad addition {a}")
print("OK" if not errs else "\n".join(errs))
c = pd.Series([x.get("verdict") for x in r.get("rows", [])]).value_counts().to_dict()
print(p.stem, len(seen), c)

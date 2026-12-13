"""Check a results_cordata/<slug>.json against its brief and PROTOCOL_CORDATA.md.

    python -I -X utf8 tools/check_cordata_result.py results_cordata/<slug>.json [...]

Prints every problem; exit code 1 if there is one.
"""
import json
import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent.parent
METHODS = {"potentiodynamic polarization", "impedance", "weight loss", "gravimetry", "H2 evolution",
           "linear polarization resistance", "polarization resistance", "optical inspection", "thermometric",
           "atomic adsorption spectroscopy", "electrochemical frequency modulation", "galvanostatic polarization",
           "cyclic polarization", "electrochemical noise"}
BASES = {"Fe", "Al", "Mg", "Cu", "Zn", "Ni", "Ti", "Sn", "Pb"}
VERDICTS = {"confirmed", "mismatch", "not_in_source", "ambiguous"}
ACTIONS = {"add", "skip", "compare"}
QUANT = {"percent_efficiency_as_reported", "ordinal_score_0_10_x10"}
NUM = ["Temperatue_Celsius", "duration_h", "pH", "Operating_Concentration_mM", "Operating_Concentration_ppm", "IE"]
ROWFIELDS = set(NUM) | {"IUPAC", "SMILES", "BaseMaterial", "Alloy", "Method", "AggressiveComponent", "ie_quantity",
                        "synergist", "surface finish", "surface treatment ", "electrolyte volume",
                        "condition of electrolyte", "pH_start", "pH_end"}


def check_inferred(w, inf, row):
    """`inferred`: {row field: reason}, each field holding a value (a null field is not inferred, it is unknown)."""
    if inf is None:
        return []
    if not isinstance(inf, dict):
        return [f"{w} inferred must be {{field: reason}}"]
    p = []
    for f, why in inf.items():
        if f not in ROWFIELDS:
            p.append(f"{w} inferred field {f!r} is not a row field")
        elif row.get(f) in (None, ""):
            p.append(f"{w} inferred field {f} is null")
        if not isinstance(why, str) or not why.strip():
            p.append(f"{w} inferred {f} without a reason")
    return p


def check(path):
    p = []
    r = json.loads(Path(path).read_text(encoding="utf-8"))
    slug = r.get("paper") or Path(path).stem
    bf = HERE / "cordata" / "briefs" / f"{slug}.csv"
    mids = set(pd.read_csv(bf, dtype=str).mid) if bf.exists() else set()
    if not mids:
        p.append(f"no brief {bf.name}")
    for k in ("paper", "doi", "status", "citation", "summary", "rows"):
        if k not in r:
            p.append(f"missing key {k}")
    cit = r.get("citation") or {}
    for k in ("authors", "year", "journal"):
        if not cit.get(k):
            p.append(f"citation.{k} empty")
    seen = {}
    for x in r.get("rows", []):
        mid = x.get("mid")
        seen[mid] = seen.get(mid, 0) + 1
        w = f"{mid}:"
        if x.get("verdict") not in VERDICTS:
            p.append(f"{w} verdict {x.get('verdict')!r}")
        if x.get("action") not in ACTIONS:
            p.append(f"{w} action {x.get('action')!r}")
        if not isinstance(x.get("confidence"), (int, float)):
            p.append(f"{w} confidence missing")
        if x.get("verdict") == "mismatch" and not x.get("cordata_errors"):
            p.append(f"{w} mismatch without cordata_errors")
        if x.get("action") == "add":
            if x.get("verdict") not in ("confirmed", "mismatch"):
                p.append(f"{w} add with verdict {x.get('verdict')}")
            if x.get("already_in_excorr"):
                p.append(f"{w} add but already_in_excorr {x['already_in_excorr']}")
            row = x.get("row") or {}
            for k in ("IUPAC", "SMILES", "BaseMaterial", "Alloy", "Method", "AggressiveComponent", "IE", "ie_quantity"):
                if row.get(k) in (None, ""):
                    p.append(f"{w} row.{k} empty")
            if row.get("SMILES") and Chem.MolFromSmiles(str(row["SMILES"])) is None:
                p.append(f"{w} SMILES does not parse: {row['SMILES']}")
            if row.get("Method") not in METHODS:
                p.append(f"{w} Method {row.get('Method')!r} not in vocabulary")
            if row.get("BaseMaterial") not in BASES:
                p.append(f"{w} BaseMaterial {row.get('BaseMaterial')!r}")
            if row.get("ie_quantity") not in QUANT:
                p.append(f"{w} ie_quantity {row.get('ie_quantity')!r}")
            for k in NUM:
                if row.get(k) is not None and not isinstance(row[k], (int, float)):
                    p.append(f"{w} row.{k} not a number: {row[k]!r}")
            if row.get("Operating_Concentration_mM") is None and row.get("Operating_Concentration_ppm") is None:
                p.append(f"{w} no concentration")
            syn = row.get("synergist")
            if syn is not None and not (isinstance(syn, dict) and syn.get("name")):
                p.append(f"{w} synergist must be null or {{name, c_mM}}")
            p += check_inferred(w, x.get("inferred"), row)
            for k, e in enumerate(x.get("extra_rows") or [], 1):
                p += check_inferred(f"{w}x{k}", e.get("inferred"), e)
    for k, e in enumerate(r.get("extra_rows") or [], 1):
        p += check_inferred(f"extra_rows[{k}]:", e.get("inferred"), e.get("row") or {})
    if not r.get("inferred_checked"):
        p.append("inferred_checked not set (PROTOCOL_CORDATA.md: unstated conditions null, implied ones flagged)")
    for mid, n in seen.items():
        if n > 1:
            p.append(f"{mid} appears {n} times")
    if mids:
        miss, extra = mids - set(seen), set(seen) - mids
        if miss:
            p.append(f"{len(miss)} brief measurements missing: {sorted(miss)[:8]}")
        if extra:
            p.append(f"{len(extra)} measurements not in the brief: {sorted(extra)[:8]}")
    return p


bad = 0
for f in sys.argv[1:]:
    probs = check(f)
    bad += bool(probs)
    print(f"{Path(f).name}: {'OK' if not probs else str(len(probs)) + ' problems'}")
    for q in probs[:40]:
        print("  ", q)
sys.exit(1 if bad else 0)

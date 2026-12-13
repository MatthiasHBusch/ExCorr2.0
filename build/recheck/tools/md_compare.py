"""Score extraction runs (tools/md_extract.py) against the rows of ExCorr v1_2 read against the same papers.

    python -I -X utf8 tools/md_compare.py <run> [<run> ...]

Gold: rows of the v1_2 release with verdict confirmed / corrected / added_from_source whose recheck_paper is the
paper (ExCorr's own rows, rows added from the source, rows added via CORDATA). Gold holds only the measurements
ExCorr or CORDATA had, so model rows beyond it are counted, not judged. Each gold row is matched to the model
row of the same paper with the same IE (|d| <= 0.5) that agrees best; then compound (InChIKey skeleton),
concentration (mM or ppm within 3 %), method family, temperature (0.5 C), duration (5 %) and pH (0.1) are
compared. Writes mendeley/runs/<run>/compare.csv (one line per gold row) and extras.csv (model rows no gold row
matched: the candidate additions, still unverified) and prints the summary.
"""
import json
import re
import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent.parent
REL = HERE.parent / "corrected" / "excorr_corrected_v1_2.parquet"
FAM = {"weight loss": "wl", "gravimetry": "wl", "potentiodynamic polarization": "tafel",
       "galvanostatic polarization": "tafel", "cyclic polarization": "tafel", "impedance": "eis",
       "linear polarization resistance": "rp", "polarization resistance": "rp", "H2 evolution": "h2",
       "electrochemical frequency modulation": "efm", "electrochemical noise": "en", "thermometric": "thermo"}


def num(x):
    try:
        v = float(x)
        return None if v != v else v
    except (TypeError, ValueError):
        return None


def skel(smi):
    m = Chem.MolFromSmiles(str(smi)) if smi else None
    if m is None:
        return None, None
    frags = sorted(Chem.GetMolFrags(m, asMols=True), key=lambda f: f.GetNumHeavyAtoms(), reverse=True)
    return Chem.MolToInchiKey(frags[0]).split("-")[0], Descriptors.MolWt(m)


def conc(value, unit, mw):
    """(mM, ppm) from the printed value and unit; the other one via the molar mass when there is one."""
    v, u = num(value), str(unit or "").replace("−", "-").replace("–", "-").replace("×", "x").replace("^", "")
    # a scale factor printed with the unit: "1e-6 M", "x10^-3 M", "10-4 mol/L"
    sc = re.match(r"^\s*(?:x\s*)?(?:(\d+(?:\.\d+)?)\s*[eE]\s*([+-]?\d+)|10\s*\^?\s*([+-]\d+))\s*(.*)$", u)
    if sc and v is not None:
        v *= float(f"{sc.group(1)}e{sc.group(2)}") if sc.group(1) else 10 ** int(sc.group(3))
        u = sc.group(4)
    # ... or after it: "M x 10^-6", "mol/L x10-4"
    sc = re.match(r"^(.*?)\s*x\s*10\s*\^?\s*([+-]\d+)\s*$", u)
    if sc and v is not None:
        v *= 10 ** int(sc.group(2))
        u = sc.group(1)
    u = re.sub(r"[\s·.]", "", u).lower().replace("μ", "u").replace("µ", "u")
    if v is None or not u:
        return None, None
    mm = ppm = None
    if u in ("m", "mol/l", "moll-1", "mol/dm3", "moldm-3", "mol/dm^3", "moll^-1"):
        mm = v * 1000
    elif u in ("mm", "mmol/l", "mmoll-1", "mmol/dm3", "mmoldm-3", "mm/l"):  # "mM/L" means mmol/L (m01 Opus)
        mm = v
    elif u in ("um", "umol/l", "umoll-1"):
        mm = v / 1000
    elif u in ("ppm", "mg/l", "mgl-1", "mg/dm3", "mgdm-3", "ppm(w/v)", "ug/ml", "ugml-1"):  # ug/mL = mg/L (m07 Opus)
        ppm = v
    elif u in ("ug/l", "ugl-1", "ppb"):
        ppm = v / 1000
    elif u in ("g/l", "gl-1", "g/dm3", "gdm-3", "mg/ml", "mgml-1"):
        ppm = v * 1000
    elif u in ("%", "%w/v", "wt%", "wt.%", "%(w/v)", "w/v%", "%wt"):
        ppm = v * 10000
    if mw:
        mm = mm if mm is not None else (ppm / mw if ppm is not None else None)
        ppm = ppm if ppm is not None else (mm * mw if mm is not None else None)
    return mm, ppm


def kelvin_to_c(t):
    """298 K -> 25 C: a whole Kelvin number is the paper's rounded Celsius value plus 273 (prompt rule); 298.15 -> 25.0."""
    c = t - 273.15
    return float(round(c)) if float(t).is_integer() else round(c, 2)


def celsius(t, *texts):
    """A temperature a reading gave in C, put right where it is a Kelvin number: 24.85 or -32.15 is a whole Kelvin
    number the reading converted with 273.15 (298 K -> 25, 241 K -> -32, the prompt rule). Above 150, the unit
    printed next to the number in `texts` (row and column labels, locator) decides ("232 °C" stays, "393 K"
    converts); without one, 225-600 is a Kelvin number copied unconverted (303 for 30 C) and 150-225 or 600 and
    above a real Celsius value (a 180 C autoclave test, a 900 C hot-corrosion test)."""
    t = num(t)
    if t is None:
        return None
    s = " ".join(str(x) for x in texts if x)
    printed_c = lambda x: bool(re.search(rf"(?<![\d.]){re.escape(f'{x:g}')}\s*(?:°|º|˚|o)?\s*C\b", s))
    # a Celsius value above 150 a reading already converted as if Kelvin (232 C -> -41)
    for x in (t + 273, round(t + 273.15, 2)):
        if x > 150 and printed_c(x):
            return float(x)
    if not float(t).is_integer() and abs(t + 273.15 - round(t + 273.15)) < 1e-6:
        return kelvin_to_c(float(round(t + 273.15)))
    if t > 150:
        if printed_c(t):
            return t
        if re.search(rf"(?<![\d.]){re.escape(f'{t:g}')}\s*K\b", s):
            return kelvin_to_c(t)
    return kelvin_to_c(t) if 225 <= t < 600 else t


MOLAR = ("m", "mol/l", "moll-1", "mol/dm3", "moldm-3", "mol/dm^3", "moll^-1", "mol.l-1", "mol·l-1")
EXP = re.compile(r"(\d+(?:\.\d+)?)\s*(?:[x×*·]|\\times|9(?=\s*10\s*\^?\s*[-−–]))\s*10\s*\^?\s*[({]?\s*([-−–+]?)\s*\^?\s*(\d+)")


def conc_exponent(value, unit, *texts):
    """The molar concentration with the power of ten a reading dropped: a label or locator prints "2.5 x 10^-3"
    (in some PDF text layers "2.5 9 10-3", the sign lost) while the value is the bare 2.5 and the unit carries no
    scale. Only for a molar unit (2 x 10^-3 M read as 2 mM is right). Returns the value to use."""
    v = num(value)
    u = re.sub(r"\s", "", str(unit or "")).lower()
    if v is None or u not in MOLAR:
        return value
    for t in texts:
        for m in EXP.finditer(str(t or "")):
            if abs(float(m.group(1)) - v) <= 1e-9 * max(1.0, abs(v)):
                sign = -1 if m.group(2) and m.group(2) in "-−–" else 1
                return float(f"{v}e{sign * int(m.group(3))}")
    return value


def close(a, b, rel=0.03, abs_=None):
    if a is None or b is None:
        return None
    if abs_ is not None:
        return abs(a - b) <= abs_
    return abs(a - b) <= rel * max(abs(a), abs(b), 1e-12)


def gold_rows(slugs):
    d = pd.read_parquet(REL)
    d = d[d.verdict.isin(["confirmed", "corrected", "added_from_source"]) & (d.recheck_paper.astype(str) != "")]
    # by the row's v1_2 DOI, the paper that prints it (a re-sourced row is not in its cited paper)
    doi = d.DOI.astype(str).str.replace(r"^https?://(dx\.)?doi\.org/", "", regex=True).str.lower()
    d = d.assign(slug=doi.str.replace(r'[/:<>;"|?*\\]', "_", regex=True))
    return d[d.slug.isin([s.lower() for s in slugs])]


def model_rows(rd, slug):
    f = rd / "results" / f"{slug}.json"
    if not f.exists():
        return None, {}
    r = json.loads(f.read_text(encoding="utf-8"))
    out = []
    parsed = r.get("parsed") or {}
    # v2 answers list each compound once; give every measurement its compound's fields
    cpd = {c.get("id"): c for c in parsed.get("compounds") or []}
    for m in parsed.get("measurements") or []:
        if "compound_id" in m:
            c = cpd.get(m["compound_id"], {})
            m = dict(m, **{k: c.get(k) for k in ("compound_label", "compound_name", "compound_kind", "smiles",
                                                 "formula_printed", "molar_mass_printed")})
        sk, mw = skel(m.get("smiles"))
        mw = num(m.get("molar_mass_printed")) or mw
        cv = conc_exponent(m.get("conc_value"), m.get("conc_unit"), m.get("locator"))
        if cv != m.get("conc_value"):
            m = dict(m, conc_value=cv, note=(m.get("note") or "") + " [concentration exponent from the locator]")
        mm, ppm = conc(m.get("conc_value"), m.get("conc_unit"), mw)
        # a Kelvin value copied unconverted (303 for 30 C) or converted with 273.15 (24.85)
        T = num(m.get("temperature_C"))
        if celsius(T, m.get("locator")) != T:
            m = dict(m, temperature_C=celsius(T, m.get("locator")), note=(m.get("note") or "") + " [T converted from K]")
        out.append(dict(m, skel=sk, c_mM=mm, c_ppm=ppm, fam=FAM.get(m.get("method"), "other")))
    return out, r


def compare(run):
    rd = HERE / "mendeley" / "runs" / run
    meta = json.loads((rd / "run.json").read_text(encoding="utf-8"))
    # every paper the run holds an answer for (a resumed run writes run.json anew)
    slugs = sorted(f.stem for f in (rd / "results").glob("*.json"))
    gold = gold_rows(slugs)
    lines, extras, over = [], [], []
    stats = {"papers": len(slugs), "cost": 0.0, "model_rows": 0, "failed_papers": 0}
    for s in slugs:
        mrows, r = model_rows(rd, s)
        stats["cost"] += float(((r or {}).get("usage") or {}).get("cost") or 0)
        if not mrows and not (r or {}).get("parsed"):
            stats["failed_papers"] += 1
        mrows = mrows or []
        stats["model_rows"] += len(mrows)
        ov = ((r or {}).get("parsed") or {}).get("overview") or {}
        n_gold = int((gold.slug == s.lower()).sum())
        if ov:
            over.append({"slug": s, "over_limit": ov.get("over_limit"), "n_values": ov.get("n_values"),
                         "n_extracted": len(mrows), "n_gold": n_gold,
                         "sources": "; ".join(f"{x['locator']} ({x['n_values']})" for x in ov.get("sources") or []),
                         **{k: ("; ".join(ov[k]) if isinstance(ov.get(k), list) else ov.get(k))
                            for k in ("methods", "substrates", "electrolytes", "conc_range", "temperature_range",
                                      "duration_range")}})
        if ov.get("over_limit"):
            continue  # transcribed separately; not scored here
        used = set()
        for _, g in gold[gold.slug == s.lower()].iterrows():
            gsk, gmw = skel(g.SMILES)
            gie, gT, gt, gpH = num(g.IE), num(g.Temperatue_Celsius), num(g.duration_h), num(g.pH)
            gmm, gppm = num(g.Operating_Concentration_mM), num(g.Operating_Concentration_ppm)
            cands = [m for m in mrows if gie is not None and close(num(m.get("ie_percent")), gie, abs_=0.51)]
            best, score = None, -1
            for m in cands:
                chk = dict(compound=m["skel"] == gsk if gsk and m["skel"] else None,
                           conc=close(m["c_mM"], gmm) if gmm is not None and m["c_mM"] is not None
                           else close(m["c_ppm"], gppm),
                           method=m["fam"] == FAM.get(str(g.Method), "other"),
                           T=(m.get("temperature_C") is None) if gT is None else close(num(m.get("temperature_C")), gT, abs_=0.5),
                           t=(m.get("duration_h") is None) if gt is None else close(num(m.get("duration_h")), gt, rel=0.05),
                           pH=(m.get("pH") is None) if gpH is None else close(num(m.get("pH")), gpH, abs_=0.1))
                sc = sum(v is True for v in chk.values())
                if sc > score:
                    best, score, bchk = m, sc, chk
            line = {"slug": s, "sample_id": g.sample_id, "IE": gie, "method": g.Method, "found": best is not None}
            # strict: the same IE and no contradiction in compound or concentration (a value of a table the model
            # did not transcribe can meet an equal IE elsewhere in the paper)
            line["found_strict"] = best is not None and bchk["compound"] is not False and bchk["conc"] is not False
            if best is not None:
                used.add(id(best))
                line.update({f"ok_{k}": v for k, v in bchk.items()})
                line.update(model_T=best.get("temperature_C"), gold_T=gT, model_t=best.get("duration_h"), gold_t=gt,
                            model_method=best.get("method"), model_c=f"{best.get('conc_value')} {best.get('conc_unit')}",
                            gold_c=f"{gmm} mM / {gppm} ppm", model_smiles=best.get("smiles"), gold_smiles=g.SMILES,
                            locator=best.get("locator"), inferred=json.dumps(best.get("inferred")))
            lines.append(line)
        for i, m in enumerate(mrows):
            if id(m) not in used:
                extras.append({"slug": s, "row": i, **{k: m.get(k) for k in (
                    "compound_label", "compound_name", "compound_kind", "smiles", "skel", "substrate_base",
                    "substrate_label", "electrolyte", "method", "conc_value", "conc_unit", "c_mM", "c_ppm",
                    "synergist", "temperature_C", "duration_h", "pH", "ie_percent", "value_source", "locator",
                    "note")}, "inferred": json.dumps(m.get("inferred"))})
    c = pd.DataFrame(lines)
    c.to_csv(rd / "compare.csv", index=False, encoding="utf-8")
    x = pd.DataFrame(extras)
    x.to_csv(rd / "extras.csv", index=False, encoding="utf-8")
    o = pd.DataFrame(over)
    if len(o):
        o.to_csv(rd / "overview.csv", index=False, encoding="utf-8")
        ol = o[o.over_limit == True]
        print(f"   over the limit: {len(ol)} papers ({int(ol.n_gold.sum())} gold rows, sent to the separate "
              f"transcription); extracted: {len(o) - len(ol)} papers")
        print(f"   count check: over-limit papers with <= 20 gold rows {int((ol.n_gold <= 20).sum())}; "
              f"extracted papers with > 20 gold rows {int(((o.over_limit != True) & (o.n_gold > 20)).sum())}; "
              f"extracted papers whose own count differs from their rows "
              f"{int(((o.over_limit != True) & (o.n_values != o.n_extracted)).sum())}")
    f = c[c.found] if len(c) else c
    print(f"== {run} ({meta['model']}, {meta['mode']}, {'text' if meta.get('text') else 'pdf'}): "
          f"{stats['papers']} papers, cost ${stats['cost']:.3f}, failed {stats['failed_papers']}, "
          f"model rows {stats['model_rows']}, gold rows {len(c)}")
    if len(c):
        print(f"   IE found {c.found.mean():.1%} ({int(c.found.sum())}/{len(c)}); strict (compound and conc not "
              f"contradicting) {c.found_strict.mean():.1%}")
        for k in ("compound", "conc", "method", "T", "t", "pH"):
            col = f"ok_{k}"
            if col in f:
                v = f[col].dropna()
                print(f"   {k:9s} agree {v.mean():.1%} of {len(v)}")
        per = c.groupby("slug").found.mean()
        print(f"   papers with all gold found {int((per == 1).sum())}/{len(per)}; lowest:",
              per.sort_values().head(8).round(2).to_dict())
    if len(x):
        single = x.compound_kind.isin(["single_compound", "salt", "ionic_liquid"])
        print(f"   extra model rows {len(x)} ({int(single.sum())} single compounds; from tables "
              f"{int((x.value_source == 'table').sum())}, text {int((x.value_source == 'text').sum())}, "
              f"figures {int((x.value_source == 'figure').sum())})")
    return c


if __name__ == "__main__":
    for run in sys.argv[1:]:
        compare(run)

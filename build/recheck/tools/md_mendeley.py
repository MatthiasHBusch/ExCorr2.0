"""Compare a batch's blind Haiku values with the Mendeley rows of the same papers (pointer check, not gold).

    python -I -X utf8 tools/md_mendeley.py <batch_slugs.txt> <run1> <run2> <run3> [--tables checked.csv]

Haiku never saw the Mendeley rows. Values per paper:
- papers under the 20-value limit: the values that at least two of the three runs extracted (same IE, |d| <= 0.05);
- papers over the limit: the table values of mendeley/tables/<checked.csv> (both transcriptions agree).
Each Mendeley row (IE parsed from strings like "50 ± 0.016%") is matched to a Haiku value of its paper with the same IE;
then concentration (mM or ppm within 3 %), temperature (0.5 C) and method family are compared. Writes
mendeley/batches/<batch>_mendeley.csv (one line per Mendeley row) and <batch>_haiku_only.csv (Haiku values Mendeley
lacks), and prints the summary.
"""
import re
import sys
import unicodedata
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from md_compare import FAM, HERE, conc, model_rows, num  # noqa: E402

SCREEN = HERE.parent / "screen"
# IE_datasets.xlsx of Mendeley Data 10.17632/wm65mb6p29.2 (CC BY 4.0), all cells as strings (screen/mendeley_load.py)
MENDELEY = HERE / "mendeley" / "source" / "mendeley.parquet"
MD_METHOD = {"Weight loss method": "wl", "Polarization curve": "tafel",
             "Electrochemical impedance spectroscopy": "eis"}


def key(t):
    return re.sub(r"[^a-z0-9]", "", unicodedata.normalize("NFKC", str(t or "")).lower())


def first_num(s):
    m = re.search(r"[-−]?\d+(?:[.,]\d+)?", str(s or ""))
    return float(m.group(0).replace(",", ".").replace("−", "-")) if m else None


def md_conc(s):
    """Mendeley concentration strings: "5 mM", "200 ppm", "1×10−3 M", "0.5 g/L"."""
    s = unicodedata.normalize("NFKC", str(s or "")).replace("×", "x").replace("−", "-")
    s = re.sub(r"\s*\([^)]*\)\s*$", "", s)  # "25 mg/L (0.107 mM)": the conversion in brackets
    m = re.match(r"\s*(\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)\s*(?:x\s*10\^?\s*([-+]?\d+))?\s*(.*)$", s)
    if not m:
        return None, None
    v = float(m.group(1)) * (10 ** int(m.group(2)) if m.group(2) else 1)
    return conc(v, m.group(3).strip(), None)


def md_temp(s):
    s = str(s or "")
    v = first_num(s)
    if v is None:
        return None
    return round(v - 273.15, 1) if re.search(r"\bK\b", s) and v > 150 else v


def haiku_values(slug, runs, tables):
    rows = []
    over = False
    for rd in runs:
        rr, r = model_rows(rd, slug)
        ov = ((r or {}).get("parsed") or {}).get("overview") or {}
        over |= bool(ov.get("over_limit"))
        rows.append(rr or [])
    if over and tables is not None:
        t = tables[tables.slug == slug]
        # the merged fields: the table's own where it prints them, else the paper context (caption, experimental)
        return over, [{"ie": num(x.ie_percent), "mm_ppm": conc(x.conc_value, x.conc_unit, None),
                       "T": num(x.final_T), "fam": FAM.get(str(x.final_method), "other"), "src": f"Table {x.label}"}
                      for x in t.itertuples() if num(x.ie_percent) is not None and x.status != "excluded"]
    # values at least two of the three runs extracted
    out = []
    for m in rows[0] + [m for rr in rows[1:] for m in rr]:
        ie = num(m.get("ie_percent"))
        if ie is None or any(abs(o["ie"] - ie) <= 0.05 and o["fam"] == m["fam"] for o in out):
            continue
        n = sum(any(num(x.get("ie_percent")) is not None and abs(num(x["ie_percent"]) - ie) <= 0.05
                    for x in rr) for rr in rows)
        if n >= 2:
            out.append({"ie": ie, "mm_ppm": (m.get("c_mM"), m.get("c_ppm")), "T": num(m.get("temperature_C")),
                        "fam": m["fam"], "src": m.get("locator")})
    return over, out


def main(batch, runs, tables_csv):
    slugs = [s.strip() for s in Path(batch).read_text(encoding="utf-8").splitlines() if s.strip()]
    plan = pd.read_csv(SCREEN / "mendeley_papers.csv")
    plan["slug"] = plan.resolved_doi.str.lower().str.replace(r'[/:<>;"|?*]', "_", regex=True)
    md = pd.read_parquet(MENDELEY)
    md["tkey"] = md["Reference.Title"].map(key)
    plan["tkey"] = plan.mendeley_title.map(key)
    tables = pd.read_csv(HERE / "mendeley" / "tables" / tables_csv) if tables_csv else None
    rdirs = [HERE / "mendeley" / "runs" / r for r in runs]
    lines, extra, per = [], [], []
    for s in slugs:
        tk = plan.loc[plan.slug == s.lower(), "tkey"]
        mrows = md[md.tkey.isin(set(tk))]
        over, hv = haiku_values(s, rdirs, tables)
        used = set()
        n_found = 0
        for r in mrows.itertuples():
            ie = first_num(getattr(r, "_26"))  # Corrosion_Evaluation.Inhibition_Efficiency_%
            mm, ppm = md_conc(getattr(r, "_24"))
            T = md_temp(getattr(r, "_22"))
            fam = MD_METHOD.get(str(getattr(r, "_25")), "other")
            cands = [i for i, h in enumerate(hv) if ie is not None and abs(h["ie"] - ie) <= 0.05]
            best = None
            for i in cands:
                h = hv[i]
                c_ok = ((mm is not None and h["mm_ppm"][0] is not None and abs(mm - h["mm_ppm"][0]) <= 0.03 * mm)
                        or (ppm is not None and h["mm_ppm"][1] is not None
                            and abs(ppm - h["mm_ppm"][1]) <= 0.03 * ppm))
                score = int(c_ok) + int(T is not None and h["T"] is not None and abs(T - h["T"]) <= 0.5) \
                    + int(fam == h["fam"])
                if best is None or score > best[1]:
                    best = (i, score, c_ok)
            line = {"slug": s, "data_id": r.Data_ID, "md_ie": ie, "md_conc": getattr(r, "_24"),
                    "md_T": T, "md_method": getattr(r, "_25"), "md_inhibitor": getattr(r, "_8"),
                    "found": best is not None}
            if best is not None:
                h = hv[best[0]]
                used.add(best[0])
                n_found += 1
                line.update(conc_ok=best[2], T_ok=(T is None and h["T"] is None) or (
                    T is not None and h["T"] is not None and abs(T - h["T"]) <= 0.5),
                    method_ok=fam == h["fam"] or fam == "other", haiku_T=h["T"], haiku_fam=h["fam"],
                    haiku_src=h["src"])
            lines.append(line)
        for i, h in enumerate(hv):
            if i not in used:
                extra.append({"slug": s, **{k: v for k, v in h.items() if k != "mm_ppm"},
                              "mM": h["mm_ppm"][0], "ppm": h["mm_ppm"][1]})
        per.append({"slug": s, "over_limit": over, "mendeley_rows": len(mrows), "haiku_values": len(hv),
                    "mendeley_found": n_found})
    out = HERE / "mendeley" / "batches"
    out.mkdir(parents=True, exist_ok=True)
    b = Path(batch).stem
    d, x, p = pd.DataFrame(lines), pd.DataFrame(extra), pd.DataFrame(per)
    d.to_csv(out / f"{b}_mendeley.csv", index=False, encoding="utf-8")
    x.to_csv(out / f"{b}_haiku_only.csv", index=False, encoding="utf-8")
    p.to_csv(out / f"{b}_papers.csv", index=False, encoding="utf-8")
    f = d[d.found] if len(d) else d
    print(f"{len(slugs)} papers ({int(p.over_limit.sum())} over the limit); Mendeley rows {len(d)}, found by Haiku "
          f"{int(d.found.sum()) if len(d) else 0}; of those: concentration agrees {f.conc_ok.mean():.0%}, "
          f"temperature {f.T_ok.mean():.0%}, method {f.method_ok.mean():.0%}; Haiku values Mendeley lacks {len(x)}")
    print(p.to_string(index=False))


if __name__ == "__main__":
    a = sys.argv[1:]
    tb = a[a.index("--tables") + 1] if "--tables" in a else None
    pos = [x for x in a if not x.startswith("--") and x != tb]
    main(pos[0], pos[1:], tb)

"""One report per paper from all checks of the Mendeley pilot, and statistics over the reports.

    python -I -X utf8 tools/md_report.py build <batch> [<batch> ...]    -> mendeley/reports/<slug>.json, values.csv, papers.csv
    python -I -X utf8 tools/md_report.py stats [<batch> ...]            (over mendeley/reports/values.csv, papers.csv)

The checks only record what they find; nothing is decided here. Per value:
- consistency of the three extraction runs (papers under the 20-value limit: mendeley/batches/<b>_review/values.csv),
  or of the two table transcriptions and two context answers (the others: mendeley/tables/checked_<b>.csv);
- number checks (text layer / XML cell), the scope found by the runs (single compound or not), missing structure or
  concentration;
- the Haiku review against the paper (mendeley/hreview/), and its single-compound check per compound (a finding
  where it disagrees with the Haiku pass's classification, in either direction);
- the Mendeley rows of the paper with the same IE (information only: Mendeley is a pointer, not a reference).
Per paper: the runs' classification (corrosion inhibition or not), the limit, tables that were not transcribed and
values the route does not take (the running text of papers over the limit).

A value's `level`: "fine" (no finding), "gap" (only fields the paper states but the value leaves empty), "check"
(anything else). A paper is "fine" when it has no paper finding and all its values are fine.
"""
import glob
import json
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from md_compare import FAM, conc, num  # noqa: E402
from md_mendeley import MD_METHOD, MENDELEY, SCREEN, first_num, key, md_conc, md_temp  # noqa: E402
from md_review import NOT_CORROSION  # noqa: E402

HERE = Path(__file__).resolve().parent.parent
MD = HERE / "mendeley"
REP = MD / "reports"


def clean(v):
    return None if v is None or (isinstance(v, float) and v != v) else v


def codes(reasons):
    """Short finding codes from the free-text reasons of the build and the table check."""
    out = []
    for r in [x.strip() for x in str(reasons or "").split(";") if x.strip()]:
        r = re.sub(r"in \d of \d runs", "not in all runs", r)
        out.append(r)
    return out


def mendeley_rows():
    plan = pd.read_csv(SCREEN / "mendeley_papers.csv")
    plan["slug"] = plan.resolved_doi.str.lower().str.replace(r'[/:<>;"|?*]', "_", regex=True)
    plan["tkey"] = plan.mendeley_title.map(key)
    md = pd.read_parquet(MENDELEY)
    md["tkey"] = md["Reference.Title"].map(key)
    rows = {}
    for r in md.itertuples():
        mm, ppm = md_conc(getattr(r, "_24"))
        rows.setdefault(r.tkey, []).append({"ie": first_num(getattr(r, "_26")), "mM": mm, "ppm": ppm,
                                            "T": md_temp(getattr(r, "_22")),
                                            "fam": MD_METHOD.get(str(getattr(r, "_25")), "other")})
    return {s: [x for t in set(g.tkey) for x in rows.get(t, [])] for s, g in plan.groupby("slug")}


def md_match(v, rows):
    """The Mendeley rows with this IE; whether the best of them agrees on concentration, temperature, method."""
    ie = num(v.get("ie_percent"))
    c = [r for r in rows if ie is not None and r["ie"] is not None and abs(r["ie"] - ie) <= 0.05]
    if not c:
        return None
    mm, ppm = conc(v.get("conc_value"), v.get("conc_unit"), None)
    T = num(v.get("temperature_C"))

    def agree(r):
        return {"conc": bool((r["mM"] and mm and abs(r["mM"] - mm) <= 0.03 * r["mM"])
                             or (r["ppm"] and ppm and abs(r["ppm"] - ppm) <= 0.03 * r["ppm"])),
                "T": (r["T"] is None and T is None) or (r["T"] is not None and T is not None and abs(r["T"] - T) <= 0.5),
                "method": r["fam"] in ("other", FAM.get(str(v.get("method")), "other"))}
    best = max((agree(r) for r in c), key=lambda a: sum(a.values()))
    return {"rows": len(c), **best}


def review_of(slug):
    """{(file, batch, row): the review's answer} for the values of a paper."""
    out, cost, cached = {}, 0.0, 0
    for f in sorted(glob.glob(str(MD / "hreview" / f"{slug}__c*.json"))):
        d = json.loads(Path(f).read_text(encoding="utf-8"))
        u = d.get("usage") or {}
        cost += float(u.get("cost") or 0)
        cached += int((u.get("prompt_tokens_details") or {}).get("cached_tokens") or 0)
        ans = {x["id"]: x for x in (d.get("parsed") or {}).get("items") or []}
        for i, k in d.get("keys", {}).items():
            out[k] = ans.get(i)
    return out, cost, cached


SINGLE_KINDS = ("single compound", "salt", "ionic liquid")
# an electrolyte field naming two media with their concentrations ("1 M HCl; 0.5 M H2SO4", "0.2 M HCl and 0.2 M
# NaOH"): the value belongs to one of them. "+", "with", "containing" join the parts of one medium and do not split.
CONC = re.compile(r"\d[\d.,]*\s*(?:[x×]\s*10\S*\s*)?(?:M|mM|mol|N|%|wt|g\s*/?\s*L|ppm|mg)\b", re.I)
MEDIA_SPLIT = re.compile(r";|\s(?:or|and|vs\.?|versus)\s|/(?=\s*\d)")
# a table transcribed in part: fewer than this share of the values the passes counted for it, and at least 5 short
PART, PART_MIN = 0.8, 5


def several_media(e):
    return isinstance(e, str) and sum(bool(CONC.search(x)) for x in MEDIA_SPLIT.split(e)) >= 2


def scope_of(slug):
    """{(compound label, compound name): kind} from the single-compound check of a paper."""
    f = MD / "hreview" / f"{slug}__scope.json"
    if not f.exists():
        return {}
    d = json.loads(f.read_text(encoding="utf-8"))
    kind = {x["id"]: x["kind"] for x in (d.get("parsed") or {}).get("compounds") or []}
    return {(c["compound_label"], c["compound_name"]): kind.get(c["id"]) for c in d.get("compounds_sent") or []}


def value_findings(v, rev, excluded):
    """Findings of one value: (code, kind) with kind "gap" for empty fields the paper states, else "check"."""
    f = [(c, "check") for c in v["checks"]]
    if not excluded and several_media(v.get("electrolyte")):
        f.append(("electrolyte names several media", "check"))
    r = rev
    if r is None:
        f.append(("review: no answer", "check"))
    elif not excluded:
        if r["entry_type"] != "measured":
            f.append((f"review: {r['entry_type']}", "check"))
        if r["verdict"] == "wrong" and r["entry_type"] == "measured":
            f += [(f"review: wrong {x}", "check") for x in (r["fields"] or ["other"])]
        elif r["verdict"] == "gap":
            f += [(f"review: missing {x}", "gap") for x in (r["fields"] or ["other"])]
        elif r["verdict"] == "unclear":
            f.append(("review: unclear", "check"))
    # out of scope (the Haiku pass's classification: extract, mixture, polymer, no own efficiency): the review's
    # entry type is kept for the statistics only; it often says "measured" for an extract's own measurement.
    # The single-compound check is compared both ways (a value excluded for "not a single compound" only)
    k = v.get("scope_check")
    if k and not excluded and k not in SINGLE_KINDS:
        f.append((f"single-compound check: {k}", "check"))
    elif k in SINGLE_KINDS and str(v.get("scope") or "").startswith("not a single compound"):
        f.append(("single-compound check: single compound, excluded by the pass", "check"))
    return f


def build(batches):
    REP.mkdir(parents=True, exist_ok=True)
    plan = pd.read_csv(SCREEN / "fetch_plan.csv").set_index("slug")
    mdr = mendeley_rows()
    vrows, prows = [], []
    for b in batches:
        slugs = [s.strip() for s in (MD / f"batch_{b}_slugs.txt").read_text(encoding="utf-8").split() if s.strip()]
        vf = MD / "batches" / f"{b}_review" / "values.csv"
        vals = pd.read_csv(vf) if vf.exists() else pd.DataFrame(columns=["slug"])
        cf = MD / "tables" / f"checked_{b}.csv"
        chk = pd.read_csv(cf) if cf.exists() else pd.DataFrame(columns=["slug"])
        tf = MD / "tables" / f"todo_{b}.csv"
        todo = pd.read_csv(tf, dtype=str, keep_default_na=False) if tf.exists() else pd.DataFrame(columns=["slug"])
        # the values the passes counted per table (all sources the overview names for it)
        sf = MD / "tables" / f"sources_all_{b}.csv"
        src = pd.read_csv(sf, dtype={"label": str}, keep_default_na=False) if sf.exists() else None
        expected = (src[src.kind == "table"].groupby(["slug", "label"]).n_values.sum().to_dict()
                    if src is not None else {})
        ntab = chk.assign(label=chk.label.astype(str)).groupby(["slug", "label"]).size().to_dict() if len(chk) else {}
        for s in slugs:
            runs = []
            for k in (1, 2, 3):
                p = MD / "runs" / f"{b}_r{k}" / "results" / f"{s}.json"
                runs.append((json.loads(p.read_text(encoding="utf-8")).get("parsed") or {}) if p.exists() else {})
            ov = [r.get("overview") or {} for r in runs]
            corr = [r.get("is_inhibition_paper") for r in runs]
            over = [bool(o.get("over_limit")) for o in ov]
            notes_not = sum(bool(NOT_CORROSION.search(str(r.get("paper_notes") or ""))) for r in runs)
            fmt = "xml" if (MD / "xml" / f"{s}.txt").exists() else "pdf"
            rev, rcost, rcached = review_of(s)
            sc = scope_of(s)
            paper_f = []
            if len(set(corr)) > 1:
                paper_f.append(("runs split on corrosion inhibition", "check"))
            if notes_not >= 2 and sum(c is False for c in corr) < 2:
                paper_f.append(("runs' notes: not corrosion inhibition?", "check"))
            if sum(c is False for c in corr) >= 2:
                route = "not corrosion"
            elif any(over):
                route = "tables"
                if len(set(over)) > 1:
                    paper_f.append(("runs split on the limit", "check"))
                want = set(todo[todo.slug == s].label)
                got = set(chk[chk.slug == s].label.astype(str)) if len(chk) else set()
                if want - got:
                    paper_f.append((f"tables not transcribed: {', '.join(sorted(want - got))}", "check"))
                part = [f"{lb} ({ntab[(s, lb)]} of about {expected[(s, lb)]})" for lb in sorted(got)
                        if (s, lb) in expected and (s, lb) in ntab
                        and ntab[(s, lb)] < PART * expected[(s, lb)] and expected[(s, lb)] - ntab[(s, lb)] >= PART_MIN]
                if part:
                    paper_f.append((f"tables transcribed in part: {', '.join(part)}", "check"))
                ntext = max((sum(int(x.get("n_values") or 0) for x in (o.get("sources") or [])
                                 if not str(x.get("locator", "")).lower().startswith(("table", "tab")))) for o in ov)
                if ntext:
                    paper_f.append((f"values outside tables not taken (about {ntext})", "gap"))
            elif not any(r.get("measurements") for r in runs):
                route = "no values"
            else:
                route = "under limit"
            values = []
            if route == "under limit":
                for i, v in vals[vals.slug == s].iterrows():
                    v = {k: clean(x) for k, x in v.items()}
                    excl = v["status"] == "excluded"
                    checks = [] if excl else codes(v["reasons"])
                    values.append({"key": f"values:{b}:{i}", "source": "text", "where": v["locator"],
                                   "compound_label": v["compound_label"], "compound_name": v["compound_name"],
                                   "smiles": v["smiles"], "conc_value": v["conc_value"], "conc_unit": v["conc_unit"],
                                   "temperature_C": v["temperature_C"], "duration_h": v["duration_h"], "pH": v["pH"],
                                   "method": v["method"], "electrolyte": v["electrolyte"],
                                   "substrate": v["substrate_label"], "ie_percent": v["ie_percent"],
                                   "inferred": v["inferred"], "scope": v["reasons"] if excl else "",
                                   "runs": v["runs"], "numcheck": v["numcheck"], "checks": checks})
            elif route == "tables":
                for i, v in chk[chk.slug == s].iterrows():
                    v = {k: clean(x) for k, x in v.items()}
                    excl = v["status"] == "excluded"
                    checks = []
                    if not excl:
                        # pandas gives numpy booleans: compare by value, None where the check did not apply
                        if v["agree"] is not None and not bool(v["agree"]):
                            checks.append(f"readings differ: {v['diff']}")
                        if v["printed"] is not None and not bool(v["printed"]):
                            checks.append("number not in the table")
                        checks += codes(v["issues"])
                    values.append({"key": f"checked:{b}:{i}", "source": "table",
                                   "where": f"Table {v['label']}, row '{v['row_label']}', column '{v['col_label']}'",
                                   "compound_label": v["compound"], "compound_name": v["final_compound"],
                                   "smiles": v["final_smiles"], "conc_value": v["conc_value"],
                                   "conc_unit": v["conc_unit"], "other_condition": v["other_condition"],
                                   "temperature_C": v["final_T"], "duration_h": v["final_t"], "pH": v["final_pH"],
                                   "method": v["final_method"], "electrolyte": v["final_electrolyte"],
                                   "substrate": v["final_substrate"], "ie_percent": v["ie_percent"],
                                   "inferred": v["final_inferred"], "scope": v["scope"] or "",
                                   "arith": v["arith"], "checks": checks})
            for v in values:
                r = rev.get(v["key"])
                v["scope_check"] = sc.get((v["compound_label"], v["compound_name"]))
                v["review"] = r and {k: r[k] for k in ("verdict", "entry_type", "fields", "paper_says", "evidence")}
                f = value_findings(v, r, bool(v["scope"]))
                v["findings"] = [c for c, _ in f]
                v["level"] = "fine" if not f else "gap" if all(k == "gap" for _, k in f) else "check"
                v["mendeley"] = md_match(v, mdr.get(s.lower(), []))
            n_md = len(mdr.get(s.lower(), []))
            rep = {"slug": s, "batch": b, "title": next((r.get("title") for r in runs if r.get("title")), None),
                   "format": fmt, "publisher": plan.publisher.get(s) if s in plan.index else None, "route": route,
                   "runs": [{"is_inhibition_paper": r.get("is_inhibition_paper"), "over_limit": o.get("over_limit"),
                             "n_values": o.get("n_values"), "sources": o.get("sources"),
                             "n_extracted": len(r.get("measurements") or []), "notes": r.get("paper_notes")}
                            for r, o in zip(runs, ov)],
                   "paper_findings": [c for c, _ in paper_f], "values": values,
                   "mendeley": {"rows": n_md, "values_matched": sum(1 for v in values if v["mendeley"])},
                   "review_cost": round(rcost, 5), "review_cached_tokens": rcached}
            lv = [v["level"] for v in values]
            pk = [k for _, k in paper_f]
            rep["level"] = ("check" if "check" in lv or "check" in pk else "gap" if "gap" in lv or "gap" in pk
                            else "fine")
            rep["summary"] = {"values": len(values), "in_scope": sum(1 for v in values if not v["scope"]),
                              "fine": lv.count("fine"), "gap": lv.count("gap"), "check": lv.count("check")}
            (REP / f"{s}.json").write_text(json.dumps(rep, indent=1, ensure_ascii=False, default=str), encoding="utf-8")
            prows.append({"slug": s, "batch": b, "format": fmt, "publisher": rep["publisher"], "route": route,
                          "level": rep["level"], "paper_findings": "; ".join(rep["paper_findings"]),
                          **rep["summary"], "mendeley_rows": n_md, "mendeley_values_matched": rep["mendeley"]["values_matched"],
                          "review_cost": rep["review_cost"], "review_cached_tokens": rcached})
            for v in values:
                m = v["mendeley"] or {}
                vrows.append({"slug": s, "batch": b, "format": fmt, "publisher": rep["publisher"], "route": route,
                              "source": v["source"], "where": v["where"], "compound_name": v["compound_name"],
                              "ie_percent": v["ie_percent"], "in_scope": not v["scope"], "scope": v["scope"],
                              "level": v["level"], "findings": "; ".join(v["findings"]),
                              "checks": "; ".join(v["checks"]),
                              "review_verdict": (v["review"] or {}).get("verdict"),
                              "review_entry_type": (v["review"] or {}).get("entry_type"),
                              "review_fields": ",".join((v["review"] or {}).get("fields") or []),
                              "scope_check": v["scope_check"],
                              "mendeley_rows": m.get("rows", 0), "mendeley_conc_ok": m.get("conc"),
                              "mendeley_T_ok": m.get("T"), "mendeley_method_ok": m.get("method")})
    pv, pp = pd.DataFrame(vrows), pd.DataFrame(prows)
    # the flat tables hold every batch built so far; a batch built again replaces its rows
    for name, new in (("values.csv", pv), ("papers.csv", pp)):
        f = REP / name
        if f.exists():
            old = pd.read_csv(f)
            new = pd.concat([old[~old.batch.isin(batches)], new], ignore_index=True)
        new.to_csv(f, index=False, encoding="utf-8")
    print(f"{len(pp)} paper reports, {len(pv)} values -> {REP}")


def stats(batches=None):
    v, p = pd.read_csv(REP / "values.csv"), pd.read_csv(REP / "papers.csv")
    if batches:
        v, p = v[v.batch.isin(batches)], p[p.batch.isin(batches)]
    v["findings"] = v.findings.fillna("")
    v["checks"] = v.checks.fillna("")
    pct = lambda s: f"{s.mean():.0%}" if len(s) else "-"  # noqa: E731
    print(f"== {len(p)} papers in {p.batch.nunique()} batches; {len(v)} values")
    print("\nPapers by route and level:")
    print(pd.crosstab(p.route, p.level, margins=True).to_string())
    pf = p.paper_findings.fillna("").str.split("; ").explode()
    pf = pf[pf != ""].str.replace(r"\(about \d+\)|:.*$", "", regex=True).str.strip()
    print("\nPaper findings:", pf.value_counts().to_dict())
    s = v[v.in_scope]
    print(f"\nValues in scope (the checks): {len(s)} of {len(v)}; by level:")
    print(pd.crosstab([s.source, s.format], s.level, margins=True).to_string())
    print("\nFindings on values in scope (a value can have several):")
    f = s.findings.str.split("; ").explode()
    f = f[f != ""].str.replace(r"^(readings differ|runs differ): .*", r"\1", regex=True)
    print(f.value_counts().head(30).to_string())
    print("\nReview verdict x entry type (values in scope):")
    print(pd.crosstab(s.review_verdict.fillna("none"), s.review_entry_type.fillna("none"), margins=True).to_string())
    rv = s.review_verdict.isin(["wrong", "unclear"]) | (s.review_entry_type.fillna("measured") != "measured")
    nets = s.checks != ""
    print("\nReview vs the other checks (values in scope): the review finds an error / the other checks find one")
    print(pd.crosstab(rv.rename("review finds"), nets.rename("checks find"), margins=True).to_string())
    print("\nSingle-compound check vs the Haiku pass's classification (all values):")
    print(pd.crosstab(v.in_scope.map({True: "pass: in scope", False: "pass: out of scope"}),
                      v.scope_check.fillna("none"), margins=True).to_string())
    o = v[~v.in_scope]
    print(f"\nValues out of scope (the checks): {len(o)}; the review's entry type:",
          o.review_entry_type.value_counts().to_dict())
    m = s[s.mendeley_rows > 0]
    print(f"\nMendeley (information): {len(m)} of {len(s)} values in scope have a Mendeley row with the same IE;"
          f" of those, by level: {m.level.value_counts().to_dict()}")
    for lv in ("fine", "check"):
        x = m[m.level == lv]
        print(f"  level {lv}: concentration agrees {pct(x.mendeley_conc_ok.astype(bool))}, temperature "
              f"{pct(x.mendeley_T_ok.astype(bool))}, method {pct(x.mendeley_method_ok.astype(bool))}")
    print(f"\nReview cost ${p.review_cost.sum():.2f}; cached prompt tokens {int(p.review_cached_tokens.sum()):,}")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "build":
        build(a[1:])
    elif a and a[0] == "stats":
        stats(a[1:])
    else:
        print(__doc__)

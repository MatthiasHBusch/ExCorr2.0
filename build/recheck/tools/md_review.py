"""Opus review of disputed values from repeated blind extraction runs (Mendeley pilot, review layer).

    python -I -X utf8 tools/md_review.py build <run1> <run2> <run3> [--dir review]
    python -I -X utf8 tools/md_review.py run <slugs.txt | all> [--model anthropic/claude-opus-5.5] [--workers 3]
                                         [--effort high] [--dir review | tables] [--prompt <file in mendeley/>]
                                         [--xml]   (read the Elsevier XML text where there is one)

`build` clusters the values of the papers all runs extracted (none over the 20-value limit) by IE, method family
and compound. A cluster is accepted without review only if all runs give the same reading in every field, its
IE is printed in the paper's text layer (tools/md_numcheck.py) and no verified v1_2 row of the paper contradicts
it. Every other cluster becomes a dispute: readings that differ between runs, a value missing from a run, an IE not
found in the text layer, a figure or scan value, or a contradiction with the verified row (which is shown to the
reviewer as one more reading). Writes mendeley/review/accepted.csv and disputes.json.

`run` sends each paper with disputes to the reviewer model (PDF + mendeley/REVIEW_PROMPT.md + the readings) and
saves its decisions in mendeley/<dir>/review/<slug>.json with the usage OpenRouter reports. `--dir tables` reviews
the items of the table transcription (tools/md_tables.py check) with mendeley/TABLE_REVIEW_PROMPT.md.
"""
import json
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))
from md_compare import FAM, HERE, close, gold_rows, model_rows, num, skel  # noqa: E402
from md_extract import API, METHODS, NUM, STR, api_key, paper_part  # noqa: E402
from md_numcheck import check  # noqa: E402

RV = HERE / "mendeley" / "review"
FIELDS = ["compound_label", "smiles", "substrate_base", "substrate_label", "electrolyte", "method", "conc_value",
          "conc_unit", "temperature_C", "duration_h", "pH", "ie_percent", "locator", "inferred"]


def elec_key(e):
    """Electrolyte by content, not wording: its numbers and chemical formulas ("1.0 M HCl" == "1 M HCl")."""
    e = str(e or "").replace("_", "").replace("^", "").replace("−", "-")
    # common media written as names
    for name, f in (("hydrochloric acid", "HCl"), ("sulphuric acid", "H2SO4"), ("sulfuric acid", "H2SO4"),
                    ("nitric acid", "HNO3"), ("phosphoric acid", "H3PO4"), ("sodium chloride", "NaCl"),
                    ("sodium hydroxide", "NaOH"), ("potassium hydroxide", "KOH"), ("acetic acid", "CH3COOH")):
        e = re.sub(name, f, e, flags=re.I)
    # molar units in any spelling ("mol L-1", "mol/L", "mol dm-3") are M; unit exponents are not numbers
    e = re.sub(r"\bmol\s*(?:/\s*|\s+)(?:L|l|dm)\s*(?:-?\s*3|-\s*1)?\b", "M", e)
    e = re.sub(r"(?<=[A-Za-z])\s*-\s*[123]\b", "", e)
    nums = tuple(sorted(round(float(x.replace(",", ".")), 4) for x in re.findall(r"\d+(?:[.,]\d+)?", e)))
    forms = tuple(sorted(set(re.findall(r"\b(?:[A-Z][a-z]?\d*){1,6}\b", e)) - {"M", "N", "C", "K"}))
    return nums, forms


def differing(rows):
    """Fields on which the runs' readings of one measurement disagree (content, not notation)."""
    out = []
    sk = {m.get("skel") for m in rows if m.get("skel")}
    if len(sk) > 1:
        out.append("structure")
    if len({elec_key(m.get("electrolyte")) for m in rows}) > 1:
        out.append("electrolyte")
    if len({m.get("substrate_base") for m in rows}) > 1:
        out.append("substrate")
    if len({FAM.get(m.get("method"), "other") for m in rows}) > 1:
        out.append("method")
    # concentration: compared in a unit every reading has (a reading with a structure also has the other unit
    # through its molar mass); none in common, or a difference above 1 %, is a disagreement
    same = None
    for f in ("c_mM", "c_ppm"):
        v = [m.get(f) for m in rows]
        if all(x is not None for x in v):
            same = max(v) - min(v) <= 0.01 * max(abs(max(v)), 1e-12)
            break
    if same is False or (same is None and not all(m.get("c_mM") is None and m.get("c_ppm") is None for m in rows)):
        out.append("concentration")
    for f, tol in (("temperature_C", 0.5), ("duration_h", 0.01), ("pH", 0.01), ("ie_percent", 0.005)):
        v = [num(m.get(f)) for m in rows]
        if any(x is None for x in v) != all(x is None for x in v) or (
                all(x is not None for x in v) and max(v) - min(v) > tol):
            out.append(f)
    return out


def reading(m):
    return {k: m.get(k) for k in FIELDS}


NOT_CORROSION = re.compile(r"scale[- ]inhibit|anti-?scal|not (?:a )?corrosion[- ]inhibition|not corrosion inhibition"
                           r"|no metal substrate", re.I)
# in scope, as in the table step: one compound with a structure (salts and ionic liquids included)
SINGLE = ("single_compound", "salt", "ionic_liquid")


def build(runs, rv=RV):
    dirs = [HERE / "mendeley" / "runs" / r for r in runs]
    slugs = sorted(set.intersection(*[{f.stem for f in (d / "results").glob("*.json")} for d in dirs]))
    gold = gold_rows(slugs)
    accepted, excluded, disputes, stats = [], [], {}, {"papers": 0, "clusters": 0, "accepted": 0}
    allvals = []  # every value with what the checks found (values.csv: input of the Haiku review and the reports)

    def full(m):
        return {**reading(m), "compound_name": m.get("compound_name"), "compound_kind": m.get("compound_kind"),
                "value_source": m.get("value_source")}
    for s in slugs:
        res = [model_rows(d, s) for d in dirs]
        if any((((r or {}).get("parsed") or {}).get("overview") or {}).get("over_limit") for _, r in res):
            continue
        # out of scope when the runs say so (is_inhibition_paper false); where only their notes call it
        # non-corrosion (10.1080/09593330.2016.1139629 scale inhibition; but 10.1016/j.molliq.2018.02.019 says so of
        # its biocidal efficiencies only), every value goes to the review
        notes = [str(((r or {}).get("parsed") or {}).get("paper_notes") or "") for _, r in res]
        if sum((((r or {}).get("parsed") or {}).get("is_inhibition_paper") is False) for _, r in res) >= 2:
            stats.setdefault("excluded_papers", []).append(s)
            continue
        notes_say_not = sum(bool(NOT_CORROSION.search(n)) for n in notes) >= 2
        stats["papers"] += 1
        clusters = {}
        for i, (rows, _) in enumerate(res):
            for m in rows or []:
                ie = num(m.get("ie_percent"))
                k = (None if ie is None else round(ie, 2), FAM.get(m.get("method"), "other"))
                clusters.setdefault(k, []).append((i, m))
        g = gold[gold.slug == s.lower()]
        items = []
        for (ie, fam), members in clusters.items():
            # a paper can print the same IE twice (two compounds or conditions): when one run holds the key more
            # than once, split the cluster by compound
            per_run = pd.Series([i for i, _ in members]).value_counts()
            groups = [members]
            if per_run.max() > 1:
                by_cpd = {}
                for i, m in members:
                    cid = m.get("skel") or re.sub(r"[^a-z0-9]", "", str(m.get("compound_label") or "").lower())
                    by_cpd.setdefault(cid, []).append((i, m))
                groups = list(by_cpd.values())
            for grp in groups:
                stats["clusters"] += 1
                # extracts, mixtures, polymers (as most runs call them): kept with the reason, not reviewed
                kinds = [m.get("compound_kind") for _, m in grp]
                if 2 * sum(k is not None and k not in SINGLE for k in kinds) > len(kinds):
                    scope = f"not a single compound ({max(set(kinds), key=kinds.count)})"
                    excluded.append({"slug": s, **reading(grp[0][1]), "scope": scope})
                    allvals.append({"slug": s, "status": "excluded", "reasons": scope,
                                    "runs": len({i for i, _ in grp}), "numcheck": None, **full(grp[0][1])})
                    continue
                diff = differing([m for _, m in grp])
                reads = {}
                for i, m in grp:
                    reads.setdefault(json.dumps(reading(m), sort_keys=True, default=str),
                                     {"runs": set(), "row": m})["runs"].add(i)
                # the reading to accept: one that gives a structure if any run does
                rep = next((m for _, m in grp if m.get("skel")), grp[0][1])
                nc = check(s, ie, rep.get("locator"), rep.get("value_source"))
                keep = pd.Series([ie is not None and bool(close(num(x), ie, abs_=0.51))
                                  and FAM.get(str(mth), "other") == fam for x, mth in zip(g.IE, g.Method)],
                                 index=g.index, dtype=bool)
                gm = g[keep]
                gold_bad = False
                for _, gr in gm.iterrows():
                    gsk, _ = skel(gr.SMILES)
                    mm = rep
                    gold_bad |= bool((gsk and mm.get("skel") and gsk != mm.get("skel"))
                                     or (num(gr.Temperatue_Celsius) is not None and num(mm.get("temperature_C")) is not None
                                         and abs(num(gr.Temperatue_Celsius) - num(mm.get("temperature_C"))) > 0.5)
                                     or ((num(gr.Temperatue_Celsius) is None) != (num(mm.get("temperature_C")) is None))
                                     or ((num(gr.pH) is None) != (num(mm.get("pH")) is None)))
                reasons = []
                if diff:
                    reasons.append("runs differ: " + ", ".join(diff))
                if len({i for i, _ in grp}) < len(runs):
                    reasons.append(f"in {len({i for i, _ in grp})} of {len(runs)} runs")
                if nc in ("missing", "n/a"):
                    reasons.append(f"number check: {nc}")
                if gold_bad:
                    reasons.append("differs from the database")
                # as in the table step: a value without a structure cannot become a row; the review gives it
                if not rep.get("smiles"):
                    reasons.append("no structure")
                if num(rep.get("conc_value")) is None:
                    reasons.append("no concentration")
                if notes_say_not:
                    reasons.append("runs' notes: not corrosion inhibition?")
                allvals.append({"slug": s, "status": "disputed" if reasons else "accepted", "reasons": "; ".join(reasons),
                                "runs": len({i for i, _ in grp}), "numcheck": nc, **full(rep)})
                if not reasons:
                    accepted.append({"slug": s, **reading(rep), "numcheck": nc, "gold": ";".join(gm.sample_id)})
                    stats["accepted"] += 1
                    continue
                cand = [{"id": f"R{j + 1}", "runs": len(v["runs"]), **reading(v["row"])}
                        for j, v in enumerate(reads.values())]
                for _, gr in gm.iterrows():
                    cand.append({"id": f"DB:{gr.sample_id}", "compound_label": gr.IUPAC, "smiles": gr.SMILES,
                                 "substrate_label": gr.Alloy, "electrolyte": gr.AggressiveComponent,
                                 "method": gr.Method, "conc_mM": num(gr.Operating_Concentration_mM),
                                 "conc_ppm": num(gr.Operating_Concentration_ppm),
                                 "temperature_C": num(gr.Temperatue_Celsius), "duration_h": num(gr.duration_h),
                                 "pH": num(gr.pH), "ie_percent": num(gr.IE), "locator": gr.recheck_locator})
                items.append({"id": f"I{len(items) + 1}", "reasons": reasons, "readings": cand})
        if items:
            disputes[s] = items
    RV.mkdir(parents=True, exist_ok=True)
    rv.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(accepted).to_csv(rv / "accepted.csv", index=False, encoding="utf-8")
    pd.DataFrame(excluded).to_csv(rv / "excluded.csv", index=False, encoding="utf-8")
    pd.DataFrame(allvals).to_csv(rv / "values.csv", index=False, encoding="utf-8")
    (rv / "disputes.json").write_text(json.dumps(disputes, indent=1, ensure_ascii=False, default=str),
                                      encoding="utf-8")
    n = sum(len(v) for v in disputes.values())
    why = pd.Series([r for v in disputes.values() for it in v for r in it["reasons"]]).str.replace(r"\d+ of", "k of",
                                                                                                  regex=True)
    print(f"{stats['papers']} papers extracted in all runs; {stats['clusters']} values; accepted without review "
          f"{stats['accepted']}; disputed {n} in {len(disputes)} papers; excluded {len(excluded)} (not a single "
          f"compound)")
    print("reasons:", why.value_counts().to_dict())
    if stats.get("excluded_papers"):
        print("excluded as not corrosion inhibition (is_inhibition_paper false in 2 or more runs):", stats["excluded_papers"])
        (rv / "excluded_papers.txt").write_text("\n".join(stats["excluded_papers"]) + "\n", encoding="utf-8")


DECISION = {"type": "object", "additionalProperties": False, "properties": {
    "id": {"type": "string"}, "in_paper": {"type": "boolean"}, "best": {"type": "string"},
    "compound_label": STR, "smiles": STR, "substrate_label": STR, "electrolyte": STR,
    "method": {"type": "string", "enum": METHODS}, "conc_value": NUM, "conc_unit": STR, "temperature_C": NUM,
    "duration_h": NUM, "pH": NUM, "ie_percent": NUM, "locator": {"type": "string"},
    "inferred": {"type": "array", "items": {"type": "object", "additionalProperties": False,
                                            "properties": {"field": {"type": "string"}, "reason": {"type": "string"}},
                                            "required": ["field", "reason"]}},
    "confidence": {"type": "string", "enum": ["high", "medium", "low"]}, "note": {"type": "string"}}}
DECISION["required"] = list(DECISION["properties"])
SCHEMA = {"type": "object", "additionalProperties": False,
          "properties": {"decisions": {"type": "array", "items": DECISION}}, "required": ["decisions"]}


def run(which, model="anthropic/claude-opus-5.5", workers=3, effort="high", rv=RV, prompt_file="REVIEW_PROMPT.md",
        prefer_xml=False):
    disputes = json.loads((rv / "disputes.json").read_text(encoding="utf-8"))
    slugs = list(disputes) if which == "all" else [
        s.strip() for s in Path(which).read_text(encoding="utf-8").splitlines() if s.strip() in disputes]
    (rv / "review").mkdir(parents=True, exist_ok=True)
    prompt = (HERE / "mendeley" / prompt_file).read_text(encoding="utf-8")
    hdr = {"Authorization": f"Bearer {api_key()}", "Content-Type": "application/json"}

    def one(s):
        part, why = paper_part(s, prefer_xml=prefer_xml)
        if part is None:
            print(s, "skipped:", why)
            return
        task = "Decide these items from the paper:\n" + json.dumps(disputes[s], ensure_ascii=False, default=str)
        b = {"model": model, "usage": {"include": True}, "max_tokens": 32000, "reasoning": {"effort": effort},
             "provider": {"only": ["anthropic"], "allow_fallbacks": False, "data_collection": "deny"},
             "messages": [{"role": "system", "content": prompt},
                          {"role": "user", "content": [part, {"type": "text", "text": task}]}],
             "response_format": {"type": "json_schema", "json_schema": {"name": "review", "strict": True,
                                                                         "schema": SCHEMA}}}
        if part["type"] == "file":
            b["plugins"] = [{"id": "file-parser", "pdf": {"engine": "native"}}]
        t0 = time.time()
        try:
            resp = requests.post(f"{API}/chat/completions", headers=hdr, json=b, timeout=1800)
            j = resp.json() if resp.content else {}
        except (requests.RequestException, ValueError) as e:
            j, resp = {"error": repr(e)}, None
        out = {"slug": s, "status": getattr(resp, "status_code", None), "seconds": round(time.time() - t0),
               "usage": j.get("usage"), "error": j.get("error"), "items": disputes[s], "decisions": None}
        try:
            out["decisions"] = json.loads(j["choices"][0]["message"]["content"])["decisions"]
        except (KeyError, IndexError, TypeError, json.JSONDecodeError) as e:
            out["parse_error"] = repr(e)
        (rv / "review" / f"{s}.json").write_text(json.dumps(out, indent=1, ensure_ascii=False, default=str),
                                                  encoding="utf-8")
        print(s, out["status"], "items", len(disputes[s]), "cost", (out["usage"] or {}).get("cost"), flush=True)

    with ThreadPoolExecutor(workers) as ex:
        list(ex.map(one, slugs))


if __name__ == "__main__":
    a = sys.argv[1:]
    opt = lambda k, d=None: a[a.index(k) + 1] if k in a else d
    if a and a[0] == "build":
        build([x for x in a[1:] if not x.startswith("--") and x != opt("--dir")],
              rv=HERE / "mendeley" / opt("--dir", "review"))
    elif a and a[0] == "run":
        rv = HERE / "mendeley" / opt("--dir", "review")
        run(a[1], model=opt("--model", "anthropic/claude-opus-5.5"), workers=int(opt("--workers", 3)),
            effort=opt("--effort", "high"), rv=rv, prefer_xml="--xml" in a,
            prompt_file=opt("--prompt", "TABLE_REVIEW_PROMPT.md" if rv.name == "tables" else "REVIEW_PROMPT.md"))
    else:
        sys.exit(__doc__)

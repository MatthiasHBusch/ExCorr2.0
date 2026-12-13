"""Opus stage of the Mendeley miner: packs of papers for Opus agents in the desktop app, one brief per paper, checks
of their answers, and the merged values (protocol: mendeley/OPUS_PROTOCOL.md).

    python -I -X utf8 tools/md_opus.py prep <run> <batch> [<batch> ...] [--force]   frozen values, briefs, papers.csv
    python -I -X utf8 tools/md_opus.py pack <run> [--target 20] [--max 10]         packs/pNN.txt for unpacked papers
    python -I -X utf8 tools/md_opus.py prompt <run> <pack>                          the agent's task text
    python -I -X utf8 tools/md_opus.py find <run> <slug> <text>                     pages / XML lines that mention text
    python -I -X utf8 tools/md_opus.py page <run> <slug> <page> [--clip x0,y0,x1,y1] [--dpi 150]   PNG of a page
    python -I -X utf8 tools/md_opus.py validate <run> <slug> [<slug> ...] [--mat]   check out/<slug>.json (out_mat/)
    python -I -X utf8 tools/md_opus.py status <run>                                 progress per pack
    python -I -X utf8 tools/md_opus.py merge <run>                                  final_values.csv, stats.txt
    python -I -X utf8 tools/md_opus.py mat-prep <run>                               add the material step to a run
    python -I -X utf8 tools/md_opus.py mat-pack <run> [--max 15]                    packs_mat/qNN.txt (answered papers)

The material and setup block (once per paper, for the MILES column) is part of every answer prepared since
2026-11-02; `mat-prep` adds it to runs prepared before: to the briefs of papers not answered yet, and as
materials-only briefs (briefs_mat/, answered in out_mat/, packs qNN) for papers answered already. `merge` writes
materials.csv, setup.csv and mendeley_material.csv, and the material entry of each value (final_values.material).

A run lives in mendeley/opus/<run>/. `prep` freezes each paper's values from its report (mendeley/reports/<slug>.json)
with ids per group (T<label>-NN for a table, X-NN for running text), so the agents' decisions do not depend on later
rebuilds of the reports. Every table is one group: "brief" when the miner's checks found nothing, "full" when a value
is flagged (level check or gap), "transcribe" for a table not transcribed or transcribed in part, "add" for the values
outside tables that papers over the limit leave out.

The paper's Mendeley rows (mendeley/source/mendeley.parquet, by title as in md_report) are matched by IE to the miner's
values; the agents give a verdict on the rows that differ or have no value, and `merge` classifies every row
(mendeley_rows.csv; the wrong ones, with Data_ID, Mendeley's fields and the checked value, in mendeley_errata.csv).
"""
import json
import re
import sys
from pathlib import Path

import fitz
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from md_compare import FAM, conc, num  # noqa: E402
from md_mendeley import MD_METHOD, MENDELEY, SCREEN, first_num, key, md_conc, md_temp  # noqa: E402

HERE = Path(__file__).resolve().parent.parent
MD = HERE / "mendeley"
OPUS = MD / "opus"
PAPERS = HERE.parent / "cache" / "papers"
FIELDS = ["compound_name", "smiles", "conc_value", "conc_unit", "temperature_C", "duration_h", "pH", "method",
          "electrolyte", "substrate", "ie_percent", "other_condition", "inferred"]
NUMERIC = {"conc_value", "temperature_C", "duration_h", "pH", "ie_percent"}
METHODS = {"weight loss", "potentiodynamic polarization", "impedance", "linear polarization resistance",
           "electrochemical frequency modulation", "H2 evolution", "galvanostatic polarization",
           "electrochemical noise", "thermometric", "other"}
DEPTHS = {"brief", "full", "transcribe", "add"}
DECISIONS = {"accept", "correct", "reject", "include"}
REJECT_AS = {"not_in_paper", "predicted", "literature", "coating", "mixture", "not_single_compound",
             "not_corrosion", "not_an_IE", "duplicate", "other"}
IN = {"accepted", "corrected", "included", "added"}
# Mendeley rows: what can be wrong, and how a rejected miner value classifies the Mendeley row matched to it
MD_FIELDS = {"compound", "smiles", "conc", "temperature", "duration", "method", "ie", "medium", "substrate",
             "not_in_paper", "not_measured", "not_corrosion", "duplicate"}
MD_VERDICTS = {"right", "wrong", "unclear"}
MD_FROM_REJECT = {"predicted": "not_measured", "literature": "not_measured", "not_in_paper": "not_in_paper",
                  "not_corrosion": "not_corrosion", "not_an_IE": "not_measured", "duplicate": None}
MD_COLS = {"inhibitor": "Corrosion_Inhibitor.Name", "smiles": "Corrosion_Inhibitor.SMILES",
           "material": "Corrosion_Material.Name", "grade": "Corrosion_Material.Grade",
           "composition": "Corrosion_Material.Composition", "processing": "Corrosion_Material.Processing",
           "heat_treatment": "Corrosion_Material.Heat_Treatment",
           "medium": "Corrosion_Environment.Medium", "medium_conc": "Corrosion_Environment.Concentration",
           "T": "Corrosion_Evaluation.Test_Temperature", "time": "Corrosion_Evaluation.Test_Time",
           "conc": "Corrosion_Evaluation.Inhibitor_Concentration", "method": "Corrosion_Evaluation.Test_Method",
           "ie": "Corrosion_Evaluation.Inhibition_Efficiency_%"}
# the material and test setup, once per paper (for the MILES column: L1 base, L2 designation and composition,
# L3 processing, heat treatment and surface preparation, L4 cell); Mendeley's material fields get a verdict per set
MAT_COLS = ("material", "grade", "composition", "processing", "heat_treatment")
MAT_FIELDS = {"name", "grade", "composition", "processing", "heat_treatment"}
MAT_HEAD = "\n## Material and setup"
MAT_KEYS = {"labels", "methods", "base", "designation", "temper", "form", "purity_percent", "composition",
            "processing", "heat_treatment", "surface_prep", "locator", "note"}
SETUP_KEYS = {"methods", "electrolyte_volume_mL", "exposed_area_cm2", "reference_electrode", "aeration", "stirring",
              "locator", "note"}
BASES = {"Fe", "Al", "Mg", "Cu", "Zn", "Ni", "Ti", "Sn", "Pb", "other"}
PROCESSING = {"cast", "wrought", "extruded", "rolled", "forged", "drawn", "cold drawn", "additively manufactured",
              "electrodeposited", "sintered", "other"}
HT_TYPES = {"annealing", "solution treatment", "quenching", "tempering", "aging", "normalizing", "stress relief",
            "other"}
AERATION = {"aerated", "deaerated", "O2-saturated", "CO2-saturated", "H2S-saturated", "other"}
COMP_UNITS = {"wt%", "at%", "ppm", "%"}
COMP_BASIS = {"measured", "stated"}
COMP_TEXT = re.compile(r"bal|rem|rest|<|>|≤|≥|~|≈|about|approx|max|min|trace|nil|\d\s*[-–]\s*\d", re.I)
ELEMENTS = set("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb "
               "Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu "
               "Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Th U".split())


def opt(args, name, default):
    return type(default)(args[args.index(name) + 1]) if name in args else default


def gid(label):
    return "T" + re.sub(r"\s+", "_", str(label).strip())


def fmt(x):
    if x is None or (isinstance(x, float) and x != x):
        return "-"
    return f"{x:g}" if isinstance(x, float) else str(x)


def paper_files(slug):
    x = MD / "xml" / f"{slug}.txt"
    pdf = PAPERS / f"{slug}.pdf"
    other = [p for ext in (".txt", ".html") if (p := PAPERS / f"{slug}{ext}").exists()]
    si = sorted(PAPERS.glob(f"{slug}_si*"))
    return x if x.exists() else None, pdf if pdf.exists() else None, other, si


def pdf_info(pdf):
    doc = fitz.open(pdf)
    chars = sum(len(pg.get_text()) for pg in doc)
    return doc.page_count, chars >= 300 * doc.page_count // 2


def groups_of(rep, expected):
    """The paper's groups: one per table, text values, gaps from the paper findings."""
    groups, values = {}, []
    for v in rep["values"]:
        # table values by their table; the passes' values (papers under the limit) by the table their locator names
        m = (re.match(r"Table (.+?), row '", v["where"] or "") if v["source"] == "table"
             else re.search(r"\bTable\s+([A-Za-z]?\d+[A-Za-z]?|[IVX]+)\b", v["where"] or ""))
        g = gid(m.group(1)) if m else "X"
        groups.setdefault(g, {"group": g, "label": m.group(1) if m else None, "values": []})["values"].append(v)
    part = {}
    for f in rep["paper_findings"]:
        if f.startswith("tables not transcribed:"):
            for lb in f.split(":", 1)[1].split(","):
                lb = lb.strip()
                groups.setdefault(gid(lb), {"group": gid(lb), "label": lb, "values": []})
        elif f.startswith("tables transcribed in part:"):
            for lb, n, mm in re.findall(r"(\S+) \((\d+) of about (\d+)\)", f):
                part[gid(lb)] = (int(n), int(mm))
        elif f.startswith("values outside tables not taken"):
            n = re.search(r"about (\d+)", f)
            groups["A"] = {"group": "A", "label": None, "values": [], "expected": int(n.group(1)) if n else None}
    if not groups:
        # the miner took nothing: the agent still needs a group to add printed values it finds (m01 p52)
        groups["A"] = {"group": "A", "label": None, "values": [], "expected": 0}
    out = []
    for g in sorted(groups.values(), key=lambda g: (g["group"] in ("X", "A"), g["group"])):
        vs = g["values"]
        nflag = sum(v["level"] != "fine" for v in vs)
        if g["group"] == "A":
            depth, note = "add", (f"values outside tables, about {g['expected']} counted by the passes" if g["expected"]
                                  else "the miner took no values from this paper; add any printed efficiency in scope")
        elif not vs:
            exp = expected.get((rep["slug"], g["label"]))
            depth, note = "transcribe", f"not transcribed; the passes counted about {exp or '?'} values"
        elif g["group"] in part:
            depth, note = "transcribe", "transcribed in part: {} of about {} values".format(*part[g["group"]])
        else:
            depth, note = ("full" if nflag else "brief"), ""
        for i, v in enumerate(vs, 1):
            values.append({"id": f"{g['group']}-{i:02d}", "group": g["group"], **v})
        out.append({"group": g["group"], "label": g["label"], "depth": depth, "n_values": len(vs), "n_flagged": nflag,
                    "note": note})
    return out, values


def mendeley_by_slug():
    """{slug: [Mendeley rows]} by the paper title (as md_report.mendeley_rows), with the fields shown to the agents."""
    plan = pd.read_csv(SCREEN / "mendeley_papers.csv")
    plan["slug"] = plan.resolved_doi.str.lower().str.replace(r'[/:<>;"|?*]', "_", regex=True)
    md = pd.read_parquet(MENDELEY)
    md["tkey"] = md["Reference.Title"].map(key)
    rows = {}
    for r in md.to_dict("records"):
        d = {"data_id": r["Data_ID"], **{k: r[c] for k, c in MD_COLS.items()}}
        mm, ppm = md_conc(d["conc"])
        d.update(ie_num=first_num(d["ie"]), mM=mm, ppm=ppm, T_C=md_temp(d["T"]), fam=MD_METHOD.get(str(d["method"]), "other"))
        rows.setdefault(r["tkey"], []).append(d)
    return {s: [x for t in sorted(set(g.mendeley_title.map(key))) for x in rows.get(t, [])]
            for s, g in plan.groupby("slug")}


def md_agree(r, v):
    """Which of concentration, temperature and method a Mendeley row shares with a value (IE already equal)."""
    mm, ppm = conc(v.get("conc_value"), v.get("conc_unit"), None)
    T = num(v.get("temperature_C"))
    # Mendeley's "room temperature" is the project's 23.3 C (the miner's and the agents' rule)
    rT = 23.3 if r["T_C"] is None and re.search(r"room|ambient|^\s*r\.?\s*t\.?\s*$", str(r.get("T") or ""), re.I) else r["T_C"]
    # parsed again from the string: rows frozen before a unit was added to md_compare.conc ("mM/L") keep None
    rmm, rppm = md_conc(r["conc"]) if r.get("conc") is not None else (r["mM"], r["ppm"])
    return {"conc": bool((rmm and mm and abs(rmm - mm) <= 0.03 * rmm) or (rppm and ppm and abs(rppm - ppm) <= 0.03 * rppm)),
            "temperature": (rT is None and T is None) or (rT is not None and T is not None and abs(rT - T) <= 0.5),
            "method": r["fam"] in ("other", FAM.get(str(v.get("method")), "other"))}


def md_prematch(rows, values):
    """Each Mendeley row with the miner value of the same IE that agrees best: agrees / differs / no value / no IE."""
    out = []
    for i, r in enumerate(rows, 1):
        m = {"id": f"M-{i:02d}", **r, "match": None, "differs": [], "prematch": "no IE"}
        if r["ie_num"] is not None:
            c = [v for v in values if num(v.get("ie_percent")) is not None and abs(num(v["ie_percent"]) - r["ie_num"]) <= 0.05]
            if not c:
                m["prematch"] = "no value"
            else:
                v = max(c, key=lambda v: sum(md_agree(r, v).values()))
                a = md_agree(r, v)
                m.update(match=v["id"], differs=[k for k, ok in a.items() if not ok])
                m["prematch"] = "differs" if m["differs"] else "agrees"
        out.append(m)
    return out


def effort(groups, scan, md_open=0):
    e = 1.4 + 0.1 * md_open  # 0.4 of it the material and setup block
    for g in groups:
        n, f = g["n_values"], g["n_flagged"]
        e += {"brief": 0.5 + 0.01 * n, "full": 1 + 0.15 * f + 0.02 * n, "transcribe": 2 + 0.03 * n,
              "add": 1.5}[g["depth"]]
    return round(e * (1.3 if scan else 1), 2)


def mendeley_md(mrows):
    if not mrows:
        return ["\n## Mendeley: no rows for this paper"]
    n = {k: sum(m["prematch"] == k for m in mrows) for k in ("agrees", "differs", "no value", "no IE")}
    lines = [f"\n## Mendeley ({len(mrows)} rows: {n['agrees']} agree with a miner value, {n['differs']} differ, "
             f"{n['no value']} have no miner value with their IE, {n['no IE']} have no IE)",
             "Verdict needed for every row marked differs or no value (OPUS_PROTOCOL.md, `mendeley`).",
             "\n| id | Data_ID | inhibitor | SMILES | conc | T | time | method | medium | material | IE | match |",
             "|" + "---|" * 12]
    for m in mrows:
        short = lambda x, k=60: (str(x)[:k] + "...") if x is not None and len(str(x)) > k else fmt(x)  # noqa: E731
        med = " ".join(str(x) for x in (m["medium_conc"], m["medium"]) if x)
        mat = " ".join(str(x) for x in (m["material"], m["grade"]) if x)
        match = {"agrees": f"agrees {m['match']}", "differs": f"differs {m['match']} ({', '.join(m['differs'])})",
                 "no value": "no value", "no IE": "no IE"}[m["prematch"]]
        row = [m["id"], str(m["data_id"]), short(m["inhibitor"], 150), short(m["smiles"], 400), fmt(m["conc"]), fmt(m["T"]),
               fmt(m["time"]), short(m["method"], 40), short(med or None, 120), short(mat or None, 80), fmt(m["ie"]), match]
        lines.append("| " + " | ".join(r.replace("|", "/").replace("\n", " ") for r in row) + " |")
    return lines


def material_sets(mrows):
    """Mendeley's distinct material descriptions of a paper (name, grade, composition, processing, heat treatment),
    each with the rows that carry it."""
    sets = {}
    for m in mrows:
        sets.setdefault(tuple(fmt(m.get(c)) for c in MAT_COLS), []).append(m["id"])
    return [{"set": f"MAT-{i}", "rows": ids, **dict(zip(MAT_COLS, k))} for i, (k, ids) in enumerate(sets.items(), 1)]


def substrates(values):
    n = {}
    for v in values:
        if v.get("substrate"):
            n[v["substrate"]] = n.get(v["substrate"], 0) + 1
    return n


def final_substrates(fz, o):
    """{substrate: values} over the values a checked paper keeps: group and value sets applied, rejected values left
    out, added values counted."""
    gs = {g.get("group"): g for g in o.get("groups", [])}
    dec = {v.get("id"): v for v in o.get("values", [])}
    keep = []
    for v in fz["values"]:
        g, d = gs.get(v["group"], {}), dec.get(v["id"], {})
        if not (g.get("reject_as") or d.get("decision") == "reject"):
            keep.append({**v, **(g.get("set") or {}), **(d.get("set") or {})})
    return substrates(keep + list(o.get("added", [])))


def material_md(subs, msets):
    lines = [MAT_HEAD + " (once per paper; OPUS_PROTOCOL.md, \"Material and setup\")",
             "Substrates the values name: " + ("; ".join(f'"{s}" ({n} values)' for s, n in subs.items()) or "none")]
    if not msets:
        return lines + ["Mendeley: no rows, so no `mendeley_material` verdicts."]
    lines += ["Mendeley's material descriptions (a verdict for each set in `mendeley_material`):",
              "\n| set | rows | name | grade | composition | processing | heat treatment |", "|" + "---|" * 7]
    for m in msets:
        r = m["rows"]
        rows = r[0] if len(r) == 1 else f"{r[0]}..{r[-1]} ({len(r)})"
        cells = [m["set"], rows] + [str(m[c])[:400] for c in MAT_COLS]
        lines.append("| " + " | ".join(x.replace("|", "/").replace("\n", " ") for x in cells) + " |")
    return lines


def brief_md(rep, groups, values, files, notes, mrows):
    xml, pdf, other, si = files
    lines = [f"# {rep['slug']}", f"Title: {rep.get('title') or '-'}"]
    src = []
    if xml:
        src.append(f"XML text {xml}")
    if pdf:
        n, text = pdf_info(pdf)
        src.append(f"PDF {pdf} ({n} pages, {'text layer' if text else 'scan, no text layer'})")
    src += [f"text {p}" for p in other] + [f"supplement {p}" for p in si]
    lines.append("Paper: " + ("; ".join(src) or "NOT CACHED"))
    runs = rep["runs"]
    lines.append(f"Route: {rep['route']}. Runs: corrosion inhibition {sum(bool(r['is_inhibition_paper']) for r in runs)}"
                 f"/{len(runs)}, over the 20-value limit {sum(bool(r['over_limit']) for r in runs)}/{len(runs)}.")
    if rep["paper_findings"]:
        lines.append("Paper findings: " + "; ".join(rep["paper_findings"]))
    if rep["route"] == "not corrosion":
        lines.append("\nThe runs classified this paper as not corrosion inhibition and took no values. Confirm from the "
                     "abstract and results (see OPUS_PROTOCOL.md, `paper.corrosion_inhibition`).")
    elif rep["route"] == "no values":
        lines.append("\nThe runs found no efficiency values. Confirm briefly; if there are printed efficiencies, say "
                     "where in `deferred`.")
    lines.append("Groups: " + (", ".join(f"{g['group']} ({g['depth']}, {g['n_values']} values"
                                         + (f", {g['n_flagged']} flagged" if g["n_flagged"] else "") + ")"
                                         for g in groups) or "none"))
    for g in groups:
        vs = [v for v in values if v["group"] == g["group"]]
        title = f"Table {g['label']}" if g["label"] else ("running text" if g["group"] == "X" else "outside tables")
        lines.append(f"\n## {g['group']}: {g['depth']} ({title}; {g['n_values']} values"
                     + (f", {g['n_flagged']} flagged" if g["n_flagged"] else "") + ")")
        if g["note"]:
            lines.append(g["note"])
        if not vs:
            continue
        const, vary = [], []
        for f in ["conc_unit", "temperature_C", "duration_h", "pH", "method", "electrolyte", "substrate",
                  "other_condition"]:
            s = {fmt(v.get(f)) for v in vs}
            (const.append(f"{f} {s.pop()}") if len(s) == 1 else vary.append(f))
        comps = {}
        for v in vs:
            comps.setdefault(v.get("compound_label") or v.get("compound_name"), (v.get("compound_name"), v.get("smiles")))
        lines.append("Compounds: " + "; ".join(f"{k} = {n} [{s or 'no SMILES'}]" + (f" {formula(s)}" if s else "")
                                               for k, (n, s) in comps.items()))
        lines.append("Same for all: " + (", ".join(const) or "-"))
        inf = {str(v.get("inferred")) for v in vs if v.get("inferred")}
        if inf:
            lines.append("Inferred by the miner: " + " | ".join(sorted(inf))[:600])
        nt = sorted({notes.get(v["key"]) for v in vs if notes.get(v["key"])})
        if nt:
            lines.append("Miner's reading notes: " + " | ".join(nt)[:1200])
        head = ["id", "where", "compound", "conc"] + vary + ["IE", "level"]
        lines.append("\n| " + " | ".join(head) + " |")
        lines.append("|" + "---|" * len(head))
        for v in vs:
            where = re.sub(r"^Table .+?, ", "", v["where"] or "-")
            row = [v["id"], where, str(v.get("compound_label") or v.get("compound_name")), fmt(v.get("conc_value"))]
            row += [fmt(v.get(f)) for f in vary] + [fmt(v.get("ie_percent")),
                                                     v["level"] + (" (out: " + v["scope"] + ")" if v.get("scope") else "")]
            lines.append("| " + " | ".join(r.replace("|", "/") for r in row) + " |")
        fl = [v for v in vs if v["level"] != "fine"]
        if fl:
            lines.append("\nFlagged:")
            for v in fl:
                r = v.get("review") or {}
                rv = (f"review: {r.get('verdict')} / {r.get('entry_type')}"
                      + (f", fields {','.join(r.get('fields') or [])}" if r.get("fields") else "")
                      + (f"; paper says: {r.get('paper_says')}" if r.get("paper_says") else "")) if r else "review: none"
                lines.append(f"- {v['id']}: {'; '.join(v['findings'])}. {rv}")
    lines += mendeley_md(mrows)
    lines += material_md(substrates(values), material_sets(mrows))
    return "\n".join(lines) + "\n"


def prep(run, batches, force=False):
    R = OPUS / run
    for d in ("frozen", "briefs", "packs", "out", "tmp"):
        (R / d).mkdir(parents=True, exist_ok=True)
    rows = []
    mdr = mendeley_by_slug()
    for b in batches:
        slugs = (MD / f"batch_{b}_slugs.txt").read_text(encoding="utf-8").split()
        sf = MD / "tables" / f"sources_all_{b}.csv"
        src = pd.read_csv(sf, dtype={"label": str}, keep_default_na=False) if sf.exists() else None
        expected = src[src.kind == "table"].groupby(["slug", "label"]).n_values.sum().to_dict() if src is not None else {}
        cf = MD / "tables" / f"checked_{b}.csv"
        chk = pd.read_csv(cf, usecols=["final_note"]) if cf.exists() else pd.DataFrame(columns=["final_note"])
        notes = {f"checked:{b}:{i}": n for i, n in chk.final_note.items() if isinstance(n, str)}
        for s in slugs:
            rep = json.loads((MD / "reports" / f"{s}.json").read_text(encoding="utf-8"))
            if rep["batch"] != b:
                print(f"skip {s}: its report is from batch {rep['batch']}")
                continue
            if (R / "out" / f"{s}.json").exists() and not force:
                print(f"keep {s}: answered already (--force rebuilds)")
                continue
            groups, values = groups_of(rep, expected)
            mrows = md_prematch(mdr.get(s.lower(), []), values)
            md_open = sum(m["prematch"] in ("differs", "no value") for m in mrows)
            files = paper_files(s)
            scan = bool(files[1]) and not files[0] and not pdf_info(files[1])[1]
            fz = {"slug": s, "batch": b, "route": rep["route"], "paper_findings": rep["paper_findings"],
                  "groups": groups, "values": values, "mendeley": mrows, "mat_sets": material_sets(mrows),
                  "ask_materials": True}
            (R / "frozen" / f"{s}.json").write_text(json.dumps(fz, indent=1, ensure_ascii=False, default=str),
                                                    encoding="utf-8")
            (R / "briefs" / f"{s}.md").write_text(brief_md(rep, groups, values, files, notes, mrows), encoding="utf-8")
            rows.append({"slug": s, "batch": b, "route": rep["route"], "level": rep["level"], "cached": any(files[:2]),
                         "scan": scan, "groups": len(groups), "values": len(values),
                         "flagged": sum(v["level"] != "fine" for v in values),
                         **{d: sum(g["depth"] == d for g in groups) for d in sorted(DEPTHS)},
                         "md_rows": len(mrows), "md_open": md_open, "effort": effort(groups, scan, md_open)})
    new = pd.DataFrame(rows)
    f = R / "papers.csv"
    if f.exists() and len(new):
        old = pd.read_csv(f)
        new = pd.concat([old[~old.slug.isin(new.slug)], new], ignore_index=True)
    elif f.exists():
        new = pd.read_csv(f)
    new.to_csv(f, index=False, encoding="utf-8")
    print(f"{len(rows)} papers prepared in {R}; effort {new.effort.sum():.0f} units over {len(new)} papers")
    print(new.groupby("route")[["values", "flagged", "brief", "full", "transcribe", "add"]].sum().to_string())


def packed(R):
    return {s for p in sorted((R / "packs").glob("p*.txt")) for s in p.read_text(encoding="utf-8").split()}


def pack(run, target=20.0, maxn=10):
    R = OPUS / run
    p = pd.read_csv(R / "papers.csv")
    done = {f.stem for f in (R / "out").glob("*.json")}
    p = p[p.cached & ~p.slug.isin(packed(R) | done)].sort_values("effort", ascending=False)
    bins = []
    for r in p.itertuples():
        for b in bins:
            if b["e"] + r.effort <= target and len(b["s"]) < maxn:
                b["s"].append(r.slug)
                b["e"] += r.effort
                break
        else:
            bins.append({"s": [r.slug], "e": r.effort})
    k0 = max([int(x.stem[1:]) for x in (R / "packs").glob("p*.txt")] or [0])
    for k, b in enumerate(bins, k0 + 1):
        (R / "packs" / f"p{k:02d}.txt").write_text("\n".join(b["s"]) + "\n", encoding="utf-8", newline="\n")
    print(f"{len(bins)} packs (p{k0 + 1:02d}..p{k0 + len(bins):02d}) for {len(p)} papers; effort per pack "
          f"{min((b['e'] for b in bins), default=0):.1f}-{max((b['e'] for b in bins), default=0):.1f}")


def mat_prep(run):
    """The material step for a run prepared before it: Mendeley's material fields on the frozen rows and the material
    sets. Papers not answered yet get the section in their brief (and must answer it); answered ones get a
    materials-only brief in briefs_mat/ for a separate pass (`mat-pack`, packs qNN)."""
    R = OPUS / run
    (R / "briefs_mat").mkdir(exist_ok=True)
    mdr = mendeley_by_slug()
    n = {"brief": 0, "briefs_mat": 0, "not corrosion": 0}
    for f in sorted((R / "frozen").glob("*.json")):
        s = f.stem
        fz = json.loads(f.read_text(encoding="utf-8"))
        src = {str(m["data_id"]): m for m in mdr.get(s.lower(), [])}
        for m in fz.get("mendeley", []):
            m.update({k: src.get(str(m["data_id"]), {}).get(k) for k in MAT_COLS})
        fz["mat_sets"] = material_sets(fz.get("mendeley", []))
        out = R / "out" / f"{s}.json"
        fz["ask_materials"] = not out.exists()
        f.write_text(json.dumps(fz, indent=1, ensure_ascii=False, default=str), encoding="utf-8")
        if fz["ask_materials"]:
            b = R / "briefs" / f"{s}.md"
            t = b.read_text(encoding="utf-8").split(MAT_HEAD)[0].rstrip("\n")
            b.write_text(t + "\n" + "\n".join(material_md(substrates(fz["values"]), fz["mat_sets"])) + "\n",
                         encoding="utf-8")
            n["brief"] += 1
            continue
        o = json.loads(out.read_text(encoding="utf-8"))
        if not o["paper"].get("corrosion_inhibition"):
            n["not corrosion"] += 1
            continue
        rep = json.loads((MD / "reports" / f"{s}.json").read_text(encoding="utf-8"))
        xml, pdf, other, si = paper_files(s)
        src_files = ([f"XML text {xml}"] if xml else []) + ([f"PDF {pdf}"] if pdf else []) + \
            [f"text {p}" for p in other] + [f"supplement {p}" for p in si]
        lines = [f"# {s} (materials only)", f"Title: {rep.get('title') or '-'}",
                 "Paper: " + ("; ".join(src_files) or "NOT CACHED"),
                 "Its values are checked already (RUN/out/<slug>.json); only the material and setup block is asked."]
        (R / "briefs_mat" / f"{s}.md").write_text("\n".join(lines + material_md(final_substrates(fz, o), fz["mat_sets"]))
                                                  + "\n", encoding="utf-8")
        n["briefs_mat"] += 1
    print(f"{run}: section added to {n['brief']} briefs (not answered yet); {n['briefs_mat']} materials-only briefs "
          f"in briefs_mat/; {n['not corrosion']} answered papers without inhibition values skipped")


def mat_pack(run, maxn=15):
    R = OPUS / run
    (R / "packs_mat").mkdir(exist_ok=True)
    have = {s for p in (R / "packs_mat").glob("q*.txt") for s in p.read_text(encoding="utf-8").split()}
    todo = [f.stem for f in sorted((R / "briefs_mat").glob("*.md"))
            if f.stem not in have and not (R / "out_mat" / f"{f.stem}.json").exists()]
    todo = [s for s in todo if any(paper_files(s)[:2])]
    k0 = max([int(x.stem[1:]) for x in (R / "packs_mat").glob("q*.txt")] or [0])
    chunks = [todo[i:i + maxn] for i in range(0, len(todo), maxn)]
    for k, c in enumerate(chunks, k0 + 1):
        (R / "packs_mat" / f"q{k:02d}.txt").write_text("\n".join(c) + "\n", encoding="utf-8", newline="\n")
    print(f"{len(chunks)} materials packs (q{k0 + 1:02d}..q{k0 + len(chunks):02d}) for {len(todo)} papers")


def prompt(run, pk):
    R = OPUS / run
    if pk.startswith("q"):
        slugs = (R / "packs_mat" / f"{pk}.txt").read_text(encoding="utf-8").split()
        print(f"""Add the material and setup block to {len(slugs)} papers whose values are checked already (Opus stage, run
"{run}", materials pack {pk}).

RECHECK = {HERE.as_posix()}
RUN = {R.as_posix()}

Read RECHECK/mendeley/OPUS_PROTOCOL.md: "How to read the paper", "Material and setup" and "Rules". Your papers are
listed in RUN/packs_mat/{pk}.txt, one slug per line. For each paper, in that order: read RUN/briefs_mat/<slug>.md,
read the paper's experimental section (and its composition table, if any), write RUN/out_mat/<slug>.json with the
keys slug, materials, setup, mendeley_material and summary, and run
`python -I -X utf8 RECHECK/tools/md_opus.py validate {run} <slug> --mat`; fix what it reports before the next paper.
Skip papers whose out_mat file already validates. Do not change RUN/out/.

Reply with one line per paper: slug, materials (designation, composition given or not), Mendeley sets right / wrong
(fields). Then list anything you could not settle.""")
        return
    slugs = (R / "packs" / f"{pk}.txt").read_text(encoding="utf-8").split()
    print(f"""Check {len(slugs)} papers of the Mendeley miner (Opus stage, run "{run}", pack {pk}).

RECHECK = {HERE.as_posix()}
RUN = {R.as_posix()}

Read RECHECK/mendeley/OPUS_PROTOCOL.md in full and follow it. Your papers are listed in RUN/packs/{pk}.txt, one slug
per line. For each paper, in that order: read RUN/briefs/<slug>.md, check every group against the paper at the depth
the brief gives, add the material and setup block, write RUN/out/<slug>.json, and run
`python -I -X utf8 RECHECK/tools/md_opus.py validate {run} <slug>`; fix what it reports before the next paper. Skip
papers whose out file already validates.

Reply with one line per paper: slug, groups checked (brief/full/transcribe/add), values accepted / corrected /
rejected / added, and the most important finding. Then list anything you could not settle.""")


def find(run, slug, text):
    xml, pdf, other, _ = paper_files(slug)
    t = text.lower()
    if xml:
        for i, line in enumerate(xml.read_text(encoding="utf-8").splitlines(), 1):
            if t in line.lower():
                print(f"xml line {i}: {line.strip()[:160]}")
    if pdf:
        doc = fitz.open(pdf)
        if not pdf_info(pdf)[1]:
            print(f"pdf: scan without a text layer ({doc.page_count} pages); read the page images")
        for i, pg in enumerate(doc, 1):
            s = pg.get_text()
            j = s.lower().find(t)
            if j >= 0:
                print(f"pdf page {i}: ...{' '.join(s[max(0, j - 40):j + 120].split())}...")
    for p in other:
        for i, line in enumerate(p.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
            if t in line.lower():
                print(f"{p.name} line {i}: {line.strip()[:160]}")


def page(run, slug, n, clip=None, dpi=150):
    if not (PAPERS / f"{slug}.pdf").exists():
        print(f"no PDF for {slug}: use the XML or text file the brief names (figures are not in the XML)")
        return
    doc = fitz.open(PAPERS / f"{slug}.pdf")
    pg = doc[n - 1]
    rect = None
    name = f"{slug}_p{n}"
    if clip:
        x0, y0, x1, y1 = map(float, clip.split(","))
        w, h = pg.rect.width, pg.rect.height
        rect = fitz.Rect(x0 * w, y0 * h, x1 * w, y1 * h)
        name += "_" + "-".join(f"{float(c):g}" for c in clip.split(","))
    out = OPUS / run / "tmp" / f"{name}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    pg.get_pixmap(dpi=dpi, clip=rect).save(out)
    print(out.as_posix())


def formula(s):
    """Molecular formula of a SMILES, as a check against the paper's structure (empty if it does not parse)."""
    from rdkit import Chem, RDLogger
    from rdkit.Chem.rdMolDescriptors import CalcMolFormula
    RDLogger.DisableLog("rdApp.*")
    m = Chem.MolFromSmiles(str(s))
    return f"({CalcMolFormula(m)})" if m else "(does not parse)"


def smiles_ok(s):
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    return Chem.MolFromSmiles(s) is not None


def net_charge(s):
    """Formal charge of a SMILES ("?" if it does not parse)."""
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    m = Chem.MolFromSmiles(str(s))
    return Chem.GetFormalCharge(m) if m else "?"


def check_fields(d, where, probs):
    for k, x in d.items():
        if k not in FIELDS:
            probs.append(f"{where}: unknown field {k!r}")
        elif k in NUMERIC and x is not None and not isinstance(x, (int, float)):
            probs.append(f"{where}: {k} must be a number or null, not {x!r}")
        elif k == "method" and x is not None and x not in METHODS:
            probs.append(f"{where}: method {x!r} not in the protocol's list")
        elif k == "smiles" and x and not smiles_ok(x):
            probs.append(f"{where}: SMILES {x!r} does not parse")
        elif k == "inferred" and not (isinstance(x, list) and all(isinstance(i, dict) and "field" in i for i in x)):
            probs.append(f"{where}: inferred must be a list of {{field, reason}}")


def is_num(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def check_materials(o, fz, subs, probs):
    """The material and setup block (materials, setup, mendeley_material) of an out or out_mat file."""
    for k in ("materials", "setup", "mendeley_material"):
        if not isinstance(o.get(k), list):
            probs.append(f"{k} must be a list")
    if any(not isinstance(o.get(k), list) for k in ("materials", "setup", "mendeley_material")):
        return
    labels = set()
    for i, m in enumerate(o["materials"]):
        w = f"materials[{i}]"
        if not isinstance(m, dict):
            probs.append(f"{w}: must be an object")
            continue
        if set(m) - MAT_KEYS:
            probs.append(f"{w}: unknown keys {sorted(set(m) - MAT_KEYS)}")
        lb = m.get("labels")
        if isinstance(lb, list) and lb and all(isinstance(x, str) and x.strip() for x in lb):
            labels |= set(lb)
        else:
            probs.append(f"{w}: labels must list the substrate wording(s) of the values that mean this material")
        if "methods" in m and not (isinstance(m["methods"], list) and m["methods"] and set(m["methods"]) <= METHODS):
            probs.append(f"{w}: methods (only where two entries share a label) must list methods of the protocol's list")
        if m.get("base") not in BASES:
            probs.append(f"{w}: base {m.get('base')!r} not in {sorted(BASES)}")
        if not m.get("locator"):
            probs.append(f"{w}: locator is required")
        for k in ("designation", "temper", "form", "note"):
            if m.get(k) is not None and not isinstance(m[k], str):
                probs.append(f"{w}: {k} must be text or null")
        pp = m.get("purity_percent")
        if pp is not None and not (is_num(pp) and 0 < pp <= 100):
            probs.append(f"{w}: purity_percent must be a number in (0, 100] or null")
        c = m.get("composition")
        if c is not None:
            if not (isinstance(c, dict) and c.get("unit") in COMP_UNITS and c.get("basis") in COMP_BASIS
                    and isinstance(c.get("elements"), dict) and c["elements"]):
                probs.append(f"{w}: composition must be null or {{unit: {sorted(COMP_UNITS)}, basis: "
                             f"{sorted(COMP_BASIS)}, elements: {{symbol: value}}}}")
            else:
                for el, x in c["elements"].items():
                    if el not in ELEMENTS:
                        probs.append(f"{w}: composition key {el!r} is not an element symbol")
                    # null: printed, but a misprint that cannot be right for this material (said in the note)
                    if not (x is None or is_num(x) or (isinstance(x, str) and COMP_TEXT.search(x))):
                        probs.append(f"{w}: composition {el} must be a number, null (a misprint) or text such as "
                                     f"'bal', '<0.01', '0.1-0.2', not {x!r}")
                tot = sum(x for x in c["elements"].values() if is_num(x))
                if c["unit"] != "ppm" and tot > 100.5:
                    probs.append(f"{w}: the composition's numbers sum to {tot:g} %")
        pr = m.get("processing", [])
        if not (isinstance(pr, list) and set(pr) <= PROCESSING):
            probs.append(f"{w}: processing must be a list from {sorted(PROCESSING)}")
        ht = m.get("heat_treatment", [])
        if not isinstance(ht, list):
            probs.append(f"{w}: heat_treatment must be a list")
        else:
            for h in ht:
                if not (isinstance(h, dict) and h.get("type") in HT_TYPES
                        and all(h.get(k) is None or is_num(h[k]) for k in ("time_h", "temperature_C"))):
                    probs.append(f"{w}: heat_treatment entries are {{type: {sorted(HT_TYPES)}, time_h, "
                                 f"temperature_C}} with numbers or null")
        sp = m.get("surface_prep")
        if sp is not None:
            ok = isinstance(sp, dict) and not set(sp) - {"abrasion", "polish", "cleaning", "note"}
            ok = ok and all(isinstance(a, dict) and isinstance(a.get("abrasive"), str)
                            and (a.get("grit") is None or isinstance(a["grit"], int)) for a in sp.get("abrasion") or [])
            ok = ok and all(isinstance(a, dict) and isinstance(a.get("abrasive"), str)
                            and (a.get("size_um") is None or is_num(a["size_um"])) for a in sp.get("polish") or [])
            if not ok:
                probs.append(f"{w}: surface_prep must be null or {{abrasion: [{{abrasive, grit (integer or null)}}], "
                             f"polish: [{{abrasive, size_um}}], cleaning, note}}")
    miss = sorted(s for s in subs if s not in labels)
    if miss:
        probs.append(f"substrates of the values in no materials entry's labels: {miss}")
    for i, u in enumerate(o["setup"]):
        w = f"setup[{i}]"
        if not isinstance(u, dict):
            probs.append(f"{w}: must be an object")
            continue
        if set(u) - SETUP_KEYS:
            probs.append(f"{w}: unknown keys {sorted(set(u) - SETUP_KEYS)}")
        ms = u.get("methods")
        if not (isinstance(ms, list) and ms and set(ms) <= METHODS | {"all"}):
            probs.append(f"{w}: methods must list methods of the protocol's list, or ['all']")
        for k in ("electrolyte_volume_mL", "exposed_area_cm2"):
            if u.get(k) is not None and not (is_num(u[k]) and u[k] > 0):
                probs.append(f"{w}: {k} must be a positive number or null")
        if u.get("aeration") is not None and u["aeration"] not in AERATION:
            probs.append(f"{w}: aeration {u['aeration']!r} not in {sorted(AERATION)}")
        if not u.get("locator"):
            probs.append(f"{w}: locator is required")
    sets = {m["set"] for m in fz.get("mat_sets", [])}
    seen = set()
    for k, v in enumerate(o["mendeley_material"]):
        i = v.get("set") if isinstance(v, dict) else None
        if i not in sets:
            probs.append(f"mendeley_material[{k}]: no such set {i!r}")
            continue
        if i in seen:
            probs.append(f"mendeley_material {i}: listed twice")
        seen.add(i)
        if v.get("verdict") not in MD_VERDICTS:
            probs.append(f"mendeley_material {i}: verdict must be right, wrong or unclear")
        bad = [f for f in v.get("fields") or [] if f not in MAT_FIELDS]
        if bad:
            probs.append(f"mendeley_material {i}: unknown fields {bad} (from {sorted(MAT_FIELDS)})")
        if v.get("verdict") == "wrong" and not v.get("fields"):
            probs.append(f"mendeley_material {i}: wrong needs fields")
    if sets - seen:
        probs.append(f"Mendeley material sets without a verdict: {', '.join(sorted(sets - seen))}")


def validate(run, slug, quiet=False):
    R = OPUS / run
    fz = json.loads((R / "frozen" / f"{slug}.json").read_text(encoding="utf-8"))
    f = R / "out" / f"{slug}.json"
    try:
        o = json.loads(f.read_text(encoding="utf-8")) if f.exists() else None
    except json.JSONDecodeError as e:
        o = f"not valid JSON: {e}"
    if not isinstance(o, dict):
        probs = [o or "no out file"]
        if not quiet:
            print(f"{slug}: {probs[0]}")
        return probs
    probs = []
    for k in ("slug", "paper", "groups", "values", "added", "deferred", "mendeley", "summary"):
        if k not in o:
            probs.append(f"missing key {k!r}")
    if probs:
        return probs
    if o["slug"] != slug:
        probs.append(f"slug is {o['slug']!r}")
    corr = o["paper"].get("corrosion_inhibition")
    if not isinstance(corr, bool):
        probs.append("paper.corrosion_inhibition must be true or false")
    vals = {v["id"]: v for v in fz["values"]}
    want = {g["group"]: g for g in fz["groups"]}
    got = [g.get("group") for g in o["groups"]]
    rejected_groups = set()
    if corr is not False:
        for g in sorted(set(want) - set(got)):
            probs.append(f"group {g} missing from groups")
    for g in o["groups"]:
        w = f"group {g.get('group')}"
        if g.get("group") not in want:
            probs.append(f"{w}: not in the brief")
            continue
        if got.count(g["group"]) > 1:
            probs.append(f"{w}: listed twice")
        if g.get("depth") not in DEPTHS:
            probs.append(f"{w}: depth {g.get('depth')!r}")
        if g.get("reading") not in ("ok", "corrected"):
            probs.append(f"{w}: reading must be ok or corrected")
        check_fields(g.get("set") or {}, w, probs)
        if g.get("reject_as"):
            rejected_groups.add(g["group"])
            if g["reject_as"] not in REJECT_AS:
                probs.append(f"{w}: reject_as {g['reject_as']!r}")
        ids = [i for i in vals if vals[i]["group"] == g["group"]]
        cc = g.get("cells_compared") or []
        if [c for c in cc if c not in ids]:
            probs.append(f"{w}: cells_compared has ids of other groups: {[c for c in cc if c not in ids]}")
        if g.get("depth") == "brief" and not g.get("reject_as") and len(set(cc)) < min(3, len(ids)):
            probs.append(f"{w}: a brief check names at least {min(3, len(ids))} ids in cells_compared")
    seen = set()
    for v in o["values"]:
        i = v.get("id")
        w = f"value {i}"
        if i not in vals:
            probs.append(f"{w}: no such id")
            continue
        if i in seen:
            probs.append(f"{w}: listed twice")
        seen.add(i)
        d = v.get("decision")
        if d not in DECISIONS:
            probs.append(f"{w}: decision {d!r}")
        if d == "correct" and not v.get("set"):
            probs.append(f"{w}: correct needs set")
        if d == "reject" and v.get("reject_as") not in REJECT_AS:
            probs.append(f"{w}: reject needs reject_as from the protocol's list")
        if d == "include" and not vals[i].get("scope"):
            probs.append(f"{w}: include is for values the miner excluded; this one is in scope")
        check_fields(v.get("set") or {}, w, probs)
    if corr is not False:
        miss = [i for i, v in vals.items() if v["level"] != "fine" and i not in seen and v["group"] not in rejected_groups]
        if miss:
            probs.append(f"flagged values without a decision: {', '.join(miss)}")
    for k, a in enumerate(o["added"]):
        w = f"added[{k}]"
        if a.get("group") not in want:
            probs.append(f"{w}: group {a.get('group')!r} is not in the brief")
        for x in ("locator", "compound_name", "ie_percent", "method"):
            if a.get(x) in (None, ""):
                probs.append(f"{w}: {x} is required")
        if "scope" in a and not (isinstance(a["scope"], str) and a["scope"].strip()):
            probs.append(f"{w}: scope must say why the value is out of ExCorr's scope")
        check_fields({x: y for x, y in a.items() if x not in ("group", "locator", "note", "inconsistent", "scope")}, w, probs)
    for k, d in enumerate(o["deferred"]):
        if not (isinstance(d, dict) and d.get("what") and d.get("why")):
            probs.append(f"deferred[{k}]: needs what and why")
    mrows = {m["id"]: m for m in fz.get("mendeley", [])}
    mseen = set()
    for k, m in enumerate(o.get("mendeley", [])):
        i = m.get("row")
        w = f"mendeley {i}"
        if i not in mrows:
            probs.append(f"mendeley[{k}]: no such row {i!r}")
            continue
        if i in mseen:
            probs.append(f"{w}: listed twice")
        mseen.add(i)
        if m.get("verdict") not in MD_VERDICTS:
            probs.append(f"{w}: verdict must be right, wrong or unclear")
        bad = [f for f in m.get("fields") or [] if f not in MD_FIELDS]
        if bad:
            probs.append(f"{w}: unknown fields {bad}")
        if m.get("verdict") == "wrong" and not m.get("fields"):
            probs.append(f"{w}: wrong needs fields")
        ref = m.get("value")
        if ref and not (ref in vals or (re.fullmatch(r"added:\d+", ref) and int(ref[6:]) < len(o["added"]))):
            probs.append(f"{w}: value {ref!r} is neither a value id nor added:<index>")
        if m.get("verdict") == "right" and not ref:
            probs.append(f"{w}: right needs the value it matches (a value id or added:<index>)")
    if corr is not False:
        open_ = [i for i, m in mrows.items() if m["prematch"] in ("differs", "no value") and i not in mseen]
        if open_:
            probs.append(f"Mendeley rows without a verdict: {', '.join(open_)}")
    # the material and setup block: asked of papers prepared with it (an answered paper gets it in out_mat/)
    if "materials" in o or (fz.get("ask_materials") and corr is not False):
        if not all(k in o for k in ("materials", "setup", "mendeley_material")):
            probs.append("missing key materials, setup or mendeley_material (OPUS_PROTOCOL.md, Material and setup)")
        else:
            check_materials(o, fz, final_substrates(fz, o), probs)
    if not quiet:
        print(f"{slug}: " + ("OK" if not probs else f"{len(probs)} problems\n  " + "\n  ".join(probs)))
    return probs


def validate_mat(run, slug, quiet=False):
    """The materials-only answer (out_mat/<slug>.json) of a paper whose values were checked before the material step."""
    R = OPUS / run
    fz = json.loads((R / "frozen" / f"{slug}.json").read_text(encoding="utf-8"))
    o = json.loads((R / "out" / f"{slug}.json").read_text(encoding="utf-8"))
    f = R / "out_mat" / f"{slug}.json"
    try:
        om = json.loads(f.read_text(encoding="utf-8")) if f.exists() else None
    except json.JSONDecodeError as e:
        om = f"not valid JSON: {e}"
    if not isinstance(om, dict):
        probs = [om or "no out_mat file"]
    else:
        probs = [f"missing key {k!r}" for k in ("slug", "materials", "setup", "mendeley_material", "summary")
                 if k not in om]
        if not probs:
            if om["slug"] != slug:
                probs.append(f"slug is {om['slug']!r}")
            check_materials(om, fz, final_substrates(fz, o), probs)
    if not quiet:
        print(f"{slug} (materials): " + ("OK" if not probs else f"{len(probs)} problems\n  " + "\n  ".join(probs)))
    return probs


def status(run):
    R = OPUS / run
    tot = {"papers": 0, "valid": 0, "invalid": 0, "open": 0}
    for p in sorted((R / "packs").glob("p*.txt")):
        slugs = p.read_text(encoding="utf-8").split()
        st = [validate(run, s, quiet=True) for s in slugs]
        n_ok = sum(not x for x in st)
        n_open = sum(x == ["no out file"] for x in st)
        print(f"{p.stem}: {len(slugs)} papers, {n_ok} valid, {len(slugs) - n_ok - n_open} invalid, {n_open} open")
        for k, v in zip(tot, (len(slugs), n_ok, len(slugs) - n_ok - n_open, n_open)):
            tot[k] += v
    print("total:", tot, "| not packed:", len(set(pd.read_csv(R / "papers.csv").slug) - packed(R)))


def skeleton(s):
    """First InChIKey block of the largest fragment, and of the whole SMILES (None if it does not parse)."""
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    m = Chem.MolFromSmiles(str(s)) if s else None
    if m is None:
        return None, None
    frags = Chem.GetMolFrags(m, asMols=True)
    top = max(x.GetNumHeavyAtoms() for x in frags)
    keys = {Chem.MolToInchiKey(x).split("-")[0] for x in frags if x.GetNumHeavyAtoms() == top}
    whole = Chem.MolToInchiKey(m).split("-")[0]
    # several different largest fragments (e.g. [K+].[I-]): no parent to compare, so the whole SMILES decides
    # (m15: a bare [K+] for KI counted as "salt form differs" and passed as right)
    return (keys.pop() if len(keys) == 1 else whole), whole


def compare(m, val):
    """Fields in which a Mendeley row differs from the checked value (concentration, temperature, method, SMILES)."""
    fields = [k for k, ok in md_agree(m, val).items() if not ok]
    note = ""
    a, b = skeleton(m["smiles"]), skeleton(val.get("smiles"))
    if a[1] and b[1] and a[1] == b[1]:
        pass  # the same compound as a whole: a metal salt written as ions or covalently (CeCl3, Ce acetate; F9)
    elif a[0] and b[0] and a[0] != b[0]:
        fields.append("smiles")
    elif a[1] and b[1] and a[1] != b[1]:
        note = "salt form differs"
    elif m["smiles"] and not a[0]:
        note = "Mendeley SMILES does not parse"
    return fields, note


def mendeley_outcomes(s, o, fz, final):
    """One line per Mendeley row of a paper: right / wrong (fields) / out of scope / unclear / unchecked / no IE.
    The agent's verdict decides where it gave one; otherwise the row is compared with the checked value its IE
    matched (concentration, temperature, method, SMILES), or classified by why that value was taken out."""
    by_id = {r["id"]: r for r in final}
    added = [r for r in final if re.search(r"-add\d+$", r["id"])]  # in the order of o["added"], in scope or not
    verdicts = {m["row"]: m for m in o.get("mendeley", [])}
    out = []
    for m in fz.get("mendeley", []):
        v = verdicts.get(m["id"])
        ref = (v or {}).get("value") or m["match"]
        if ref and ref.startswith("added:"):
            k = int(ref[6:])
            ref = added[k]["id"] if k < len(added) else None
        val = by_id.get(ref) if ref else None
        fields, note, src = [], "", "derived"
        # the agent's verdict first: on a paper without inhibition efficiencies it can be more exact than
        # not_corrosion (e.g. not_in_paper for an inhibitor study that prints no IE)
        if v:
            outcome, fields, note, src = v["verdict"], v.get("fields") or [], v.get("reason", ""), "opus"
        elif not o["paper"]["corrosion_inhibition"]:
            outcome, fields = "wrong", ["not_corrosion"]
        elif m["prematch"] in ("no IE", "no value"):
            outcome = "no IE" if m["prematch"] == "no IE" else "unchecked"
        elif val is None or val["status"] == "rejected" and MD_FROM_REJECT.get(val["why"], "") is None:
            outcome = "unchecked"
        elif val["status"] == "rejected" and val["why"] in MD_FROM_REJECT:
            outcome, fields = "wrong", [MD_FROM_REJECT[val["why"]]]
        elif val["status"] == "excluded" and re.search(r"predicted|literature|no own efficiency", str(val["why"])):
            outcome, fields = "wrong", ["not_measured"]
        elif val["status"] in ("rejected", "excluded"):
            outcome, note = "out of scope", f"the paper's value is out of ExCorr's scope ({val['why']})"
        else:
            fields, note = compare(m, val)
            outcome = "wrong" if fields else "right"
        # the automatic comparison also where the agent gave a verdict (agents leave e.g. a wrong SMILES to it):
        # what it finds is kept apart, for review against the verdict
        auto = compare(m, val)[0] if v and val is not None and val["status"] in IN else []
        if outcome == "wrong" and "smiles" in auto and "smiles" not in fields:
            fields = fields + ["smiles"]  # by InChIKey skeleton; agents leave a wrong SMILES to this comparison
        out.append({"slug": s, "row": m["id"], "data_id": m["data_id"], "outcome": outcome, "fields": ",".join(fields),
                    "auto_fields": ",".join(f for f in auto if f not in fields),
                    "source": src, "note": note, "prematch": m["prematch"], "value": ref or "",
                    **{f"md_{k}": m.get(k) for k in MD_COLS},
                    **{f"checked_{k}": (val or {}).get(k) for k in ("compound_name", "smiles", "conc_value", "conc_unit",
                                                                   "temperature_C", "duration_h", "method",
                                                                   "electrolyte", "ie_percent")},
                    "checked_where": (val or {}).get("where")})
    return out


def mat_rows(s, mo, src):
    """materials.csv and setup.csv rows of one paper: readable columns, the entry itself as JSON."""
    mats, setups = [], []
    for i, m in enumerate(mo["materials"], 1):
        c = m.get("composition") or {}
        sp = m.get("surface_prep") or {}
        mats.append({"slug": s, "material": i, "labels": " | ".join(m["labels"]), "base": m.get("base"),
                     "designation": m.get("designation"), "temper": m.get("temper"), "form": m.get("form"),
                     "purity_percent": m.get("purity_percent"),
                     "composition": ", ".join(f"{e} {fmt(x)}" for e, x in (c.get("elements") or {}).items()),
                     "comp_unit": c.get("unit"), "comp_basis": c.get("basis"),
                     "processing": ", ".join(m.get("processing") or []),
                     "heat_treatment": "; ".join(" ".join(x for x in (h["type"], f"{fmt(h.get('time_h'))} h",
                                                                       f"{fmt(h.get('temperature_C'))} C") if "-" not in x)
                                                 for h in m.get("heat_treatment") or []),
                     "abrasion": " > ".join(f"{a['abrasive']} {fmt(a.get('grit'))}".replace(" -", "")
                                            for a in sp.get("abrasion") or []),
                     "polish": " > ".join(f"{a['abrasive']} {fmt(a.get('size_um'))} um".replace(" - um", "")
                                          for a in sp.get("polish") or []),
                     "cleaning": sp.get("cleaning"), "locator": m.get("locator"), "note": m.get("note"),
                     "source": src, "json": json.dumps(m, ensure_ascii=False)})
    for u in mo["setup"]:
        setups.append({"slug": s, **{k: u.get(k) for k in sorted(SETUP_KEYS) if k != "methods"},
                       "methods": ", ".join(u["methods"]), "source": src})
    return mats, setups


def merge(run):
    R = OPUS / run
    rows, log, mrows = [], [], []
    mats, setups, msets = [], [], []
    for f in sorted((R / "out").glob("*.json")):
        s = f.stem
        if validate(run, s, quiet=True):
            log.append(f"skipped (does not validate): {s}")
            continue
        o = json.loads(f.read_text(encoding="utf-8"))
        fz = json.loads((R / "frozen" / f"{s}.json").read_text(encoding="utf-8"))
        gs = {g["group"]: g for g in o["groups"]}
        dec = {v["id"]: v for v in o["values"]}
        for v in fz["values"]:
            g = gs.get(v["group"], {})
            d = dec.get(v["id"], {})
            rec = {k: v.get(k) for k in FIELDS}
            status, why = ("excluded", v.get("scope")) if v.get("scope") else ("accepted", "")
            if g.get("set"):
                rec.update(g["set"])
                status = "corrected" if status == "accepted" else status
            if g.get("reject_as"):
                status, why = "rejected", g["reject_as"]
            if d.get("decision") == "correct":
                rec.update(d.get("set") or {})
                status = "corrected" if status != "excluded" else status
            elif d.get("decision") == "reject":
                status, why = "rejected", d["reject_as"]
            elif d.get("decision") == "include":
                rec.update(d.get("set") or {})
                status, why = "included", ""
            if not o["paper"]["corrosion_inhibition"]:
                status, why = "rejected", "not_corrosion"
            changed = sorted(k for k in FIELDS if rec.get(k) != v.get(k))
            if status == "corrected" and not changed:
                status = "accepted"
            # a SMILES change that is another structure (InChIKey skeleton), not only stereo or a salt form added
            ka, kb = skeleton(v.get("smiles"))[0], skeleton(rec.get("smiles"))[0]
            rows.append({"slug": s, "id": v["id"], "group": v["group"], "key": v["key"], "miner_level": v["level"],
                         "structure_changed": bool(ka and kb and ka != kb),
                         "miner_scope": v.get("scope") or "", "status": status, "why": why, "changed": ",".join(changed), "where": v["where"],
                         "opus_reason": d.get("reason", ""), "paper_inconsistent": d.get("inconsistent", ""), **rec})
        for k, a in enumerate(o["added"]):
            # an added value out of ExCorr's scope (only there for a Mendeley verdict to point to) is excluded
            rows.append({"slug": s, "id": f"{a['group']}-add{k + 1:02d}", "group": a["group"], "key": "",
                         "miner_level": "", "status": "excluded" if a.get("scope") else "added",
                         "why": a.get("scope") or "", "changed": "", "where": a["locator"],
                         "opus_reason": a.get("note", ""), "paper_inconsistent": a.get("inconsistent", ""),
                         **{x: a.get(x) for x in FIELDS}})
        log += [f"deferred {s} {d.get('group', '')}: {d['what']} ({d['why']})" for d in o["deferred"]]
        prows = [r for r in rows if r["slug"] == s]
        # the material block: in the out file, or in out_mat for a paper checked before the material step
        mo, fm = (o, "out") if "materials" in o else (None, R / "out_mat" / f"{s}.json")
        if mo is None and fm.exists() and not validate_mat(run, s, quiet=True):
            mo, fm = json.loads(fm.read_text(encoding="utf-8")), "out_mat"
        set_of = {i: ms["set"] for ms in fz.get("mat_sets", []) for i in ms["rows"]}
        verdict = {}
        if mo is not None:
            a, b = mat_rows(s, mo, fm)
            mats += a
            setups += b
            lab = {}
            for i, m in enumerate(mo["materials"], 1):
                for x in m["labels"]:
                    lab.setdefault(x, []).append((str(i), set(m.get("methods") or [])))
            for r in prows:
                c = lab.get(r.get("substrate"), [])
                # entries sharing a label: the one whose methods name the value's method
                c = [i for i, ms in c if not ms or r.get("method") in ms] if len(c) > 1 else [i for i, _ in c]
                r["material"] = "|".join(c)
            verdict = {v["set"]: v for v in mo["mendeley_material"]}
            msets += [{"slug": s, "set": ms["set"], "n_rows": len(ms["rows"]), "rows": ",".join(ms["rows"]),
                       **{f"md_{k}": ms[k] for k in MAT_COLS}, "verdict": verdict.get(ms["set"], {}).get("verdict"),
                       "fields": ",".join(verdict.get(ms["set"], {}).get("fields") or []),
                       "paper_says": verdict.get(ms["set"], {}).get("paper_says", ""),
                       "reason": verdict.get(ms["set"], {}).get("reason", "")} for ms in fz.get("mat_sets", [])]
        new = mendeley_outcomes(s, o, fz, prows)
        for r in new:
            v = verdict.get(set_of.get(r["row"]), {})
            r.update(material_set=set_of.get(r["row"], ""), material_outcome=v.get("verdict") or "unchecked",
                     material_fields=",".join(v.get("fields") or []))
        mrows += new
    pd.DataFrame(mats).to_csv(R / "materials.csv", index=False, encoding="utf-8")
    pd.DataFrame(setups).to_csv(R / "setup.csv", index=False, encoding="utf-8")
    msdf = pd.DataFrame(msets)
    msdf.to_csv(R / "mendeley_material.csv", index=False, encoding="utf-8")
    df = pd.DataFrame(rows)
    mdf = pd.DataFrame(mrows)
    mdf.to_csv(R / "mendeley_rows.csv", index=False, encoding="utf-8")
    if len(mdf):
        mdf[mdf.outcome == "wrong"].to_csv(R / "mendeley_errata.csv", index=False, encoding="utf-8")
    df.to_csv(R / "final_values.csv", index=False, encoding="utf-8")
    out = [f"{df.slug.nunique() if len(df) else 0} papers merged, {len(df)} values -> {R / 'final_values.csv'}"]
    if len(df):
        out.append("\nMiner level x outcome:\n" + pd.crosstab(df.miner_level.replace("", "(added)"), df.status,
                                                              margins=True).to_string())
        # the miner's fine values that it kept in scope: how many the agents changed, and in which fields
        fine = df[(df.miner_level == "fine") & (df.miner_scope.fillna("") == "")]
        if len(fine):
            out.append(f"\nFine values in scope: {len(fine)}; {fine.status.value_counts().to_dict()}; "
                       f"accepted unchanged {(fine.status == 'accepted').mean():.1%}")
            fc = fine[fine.status == "corrected"].changed.str.split(",").explode()
            out.append("  their corrected fields: " + str(fc[fc != ""].value_counts().to_dict()))
            out.append(f"  of which another structure (InChIKey skeleton): {int(fine.structure_changed.fillna(False).sum())}")
        ch = df[df.status == "corrected"].changed.str.split(",").explode()
        out.append("Corrected fields: " + str(ch[ch != ""].value_counts().to_dict()))
        out.append("Rejected as: " + str(df[df.status == "rejected"].why.value_counts().to_dict()))
        out.append(f"Values for ExCorr (accepted, corrected, included, added): {df.status.isin(IN).sum()}")
        # a compound changed without its concentration (e.g. the "0" row of a two-component table) shows up as 0
        zero = df[df.status.isin(IN) & (pd.to_numeric(df.conc_value, errors="coerce") == 0)]
        if len(zero):
            out.append(f"WARNING: {len(zero)} values for ExCorr with concentration 0: "
                       + ", ".join(f"{a} {b}" for a, b in zero[["slug", "id"]].values[:20]))
        # a bare ion (counter-ion not named in the paper, or dropped) has a net charge
        ins = df[df.status.isin(IN)]
        bad = [(sm, g) for sm, g in ins.groupby(ins.smiles.fillna(""))
               if sm and net_charge(sm) != 0]
        if bad:
            out.append(f"WARNING: {sum(len(g) for _, g in bad)} values for ExCorr with a charged or unparsable SMILES: "
                       + "; ".join(f"{sm} ({net_charge(sm)}): " + ", ".join(sorted(set(g.slug)))
                                   for sm, g in bad[:20]))
    if len(mdf):
        out.append(f"\nMendeley rows of these papers: {len(mdf)}; outcome: {mdf.outcome.value_counts().to_dict()}")
        fl = mdf[mdf.outcome == "wrong"].fields.str.split(",").explode()
        out.append("Mendeley errors by field: " + str(fl.value_counts().to_dict()))
        au = mdf[mdf.auto_fields.astype(bool)]
        if len(au):
            out.append(f"Agent verdicts where the automatic comparison finds more fields: {len(au)} rows "
                       + str(au.auto_fields.str.split(",").explode().value_counts().to_dict()))
        out.append("By source (opus verdict / derived from the checked value): "
                   + str(mdf[mdf.outcome == "wrong"].source.value_counts().to_dict()))
        out.append(f"-> {R / 'mendeley_errata.csv'}")
    if mats:
        mt = pd.DataFrame(mats)
        out.append(f"\nMaterials: {mt.slug.nunique()} papers, {len(mt)} entries; designation {mt.designation.notna().sum()}, "
                   f"composition {(mt.composition != '').sum()} ({mt.comp_basis.value_counts().to_dict()}), "
                   f"purity {mt.purity_percent.notna().sum()}, heat treatment {(mt.heat_treatment != '').sum()}, "
                   f"abrasion {(mt.abrasion != '').sum()} -> {R / 'materials.csv'}")
        if "material" in df:
            k = df[df.status.isin(IN)].material.fillna("").astype(str)
            one = k.str.fullmatch(r"\d+").sum()
            out.append(f"Values for ExCorr with one material entry: {one} of {len(k)}")
    if len(msdf):
        fl = msdf[msdf.verdict == "wrong"].fields.str.split(",").explode()
        out.append(f"Mendeley material sets: {len(msdf)}; verdicts {msdf.verdict.value_counts().to_dict()}; "
                   f"wrong by field {fl.value_counts().to_dict()} -> {R / 'mendeley_material.csv'}")
    out += log
    (R / "stats.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
    print("\n".join(out))


if __name__ == "__main__":
    a = sys.argv[1:]
    cmd, args = (a[0], a[1:]) if a else ("", [])
    if cmd == "prep":
        prep(args[0], [x for x in args[1:] if not x.startswith("--")], force="--force" in args)
    elif cmd == "pack":
        pack(args[0], opt(args, "--target", 20.0), opt(args, "--max", 10))
    elif cmd == "prompt":
        prompt(args[0], args[1])
    elif cmd == "find":
        find(args[0], args[1], " ".join(args[2:]))
    elif cmd == "page":
        page(args[0], args[1], int(args[2]), opt(args, "--clip", ""), opt(args, "--dpi", 150))
    elif cmd == "validate":
        check = validate_mat if "--mat" in args else validate
        bad = [s for s in args[1:] if not s.startswith("--") and check(args[0], s)]
        sys.exit(1 if bad else 0)
    elif cmd == "mat-prep":
        mat_prep(args[0])
    elif cmd == "mat-pack":
        mat_pack(args[0], opt(args, "--max", 15))
    elif cmd == "status":
        status(args[0])
    elif cmd == "merge":
        merge(args[0])
    else:
        print(__doc__)

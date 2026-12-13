"""Pass for the columns `application`, `substrate_kind` and `coating` (protocol: mendeley/COATING_PROTOCOL.md).

Mined values that were left out because the compound was not in the test solution (pre-formed films, compounds in a
coating, admixtures to concrete, vapour-phase tests) or because the specimen was not a bare metal are read again by
agents (Claude Sonnet 5.5), which decide per group whether the values come into the dataset and with which class.

    python -I -X utf8 tools/md_coating.py prep [--force]            candidates, frozen values, briefs, XML texts
    python -I -X utf8 tools/md_coating.py pack [--target 10] [--max 8]   packs/cNN.txt for papers not packed yet
    python -I -X utf8 tools/md_coating.py prompt <pack>              the agent's task text
    python -I -X utf8 tools/md_coating.py find <slug> <text>         pages / XML lines that mention text
    python -I -X utf8 tools/md_coating.py page <slug> <page> [--clip x0,y0,x1,y1] [--dpi 150]   PNG of a page
    python -I -X utf8 tools/md_coating.py validate <slug> [<slug> ...]   check out/<slug>.json
    python -I -X utf8 tools/md_coating.py status                     progress per pack
    python -I -X utf8 tools/md_coating.py merge                      mendeley/coating/*.csv, stats.txt

The working folder (briefs, XML texts, answers, page images) is cache/coating_pass; `merge` writes the results to mendeley/coating/ and a zip of the answers to mendeley/_archives/.
Source of the candidates: release/v2_0/mined_values_not_included.csv (every mined value the second pass took out).
"""
import json
import re
import sys
import zipfile
from pathlib import Path

import fitz
import pandas as pd

HERE = Path(__file__).resolve().parent.parent
MD = HERE / "mendeley"
AUDIT = HERE.parent
PAPERS = AUDIT / "cache" / "papers"
WORK = AUDIT / "cache" / "coating_pass"
RES = MD / "coating"
NI = HERE / "release" / "v2_0" / "mined_values_not_included.csv"
XMLZIP = MD / "_archives" / "xml.zip"
OPUS = MD / "opus"

FIELDS = ["compound_name", "smiles", "conc_value", "conc_unit", "temperature_C", "duration_h", "pH", "method",
          "electrolyte", "substrate", "ie_percent", "other_condition", "inferred"]
NUMERIC = {"conc_value", "temperature_C", "duration_h", "pH", "ie_percent"}
METHODS = {"weight loss", "potentiodynamic polarization", "impedance", "linear polarization resistance",
           "electrochemical frequency modulation", "H2 evolution", "galvanostatic polarization",
           "electrochemical noise", "thermometric", "other"}
APPS = {"in_solution", "pre_formed_film", "in_coating", "in_matrix", "vapour_phase"}
KINDS = {"bare_metal", "coated_metal", "embedded", "non_metal", "galvanic_couple"}
OUT_AS = {"coating_is_subject", "blank_differs", "mixture", "not_single_compound", "predicted", "literature",
          "not_an_IE", "not_in_paper", "duplicate", "not_corrosion", "structure_unknown", "retracted", "other"}
CLASS_KEYS = ("application", "substrate_kind", "coating", "dose", "blank")
MAX_ADDED = 40

# words in the reason of the second pass that mark a film, a coating, an admixture or a vapour-phase test
WORDS = (r"pre-?treat|pre-?formed|pre-?film|\bsam\b|self-assembled|conversion coat|sol-gel|coated|coating|primer|"
         r"paint|pigment|admix|concrete|mortar|vapou?r|\bvci\b|volatile corr|\bglass\b|bentonite")
# reasons that stand whatever the application is: the value is not a measured efficiency of one compound
STANDS = (r"mixture|polymer|plant|extract|commercial|polyphosphate|not a single|not_single|nanomaterial|duplicate|"
          r"literature|predicted|not_an_ie|not_in_paper|not_corrosion|no own efficiency|not a measured")


def opt(args, name, default):
    return type(default)(args[args.index(name) + 1]) if name in args else default


def candidates():
    """The left-out values this pass reads again, with the kind of candidate."""
    ni = pd.read_csv(NI, dtype=str, keep_default_na=False)
    why = ni.why.str.lower()
    txt = (ni.why + " | " + ni.opus_reason + " | " + ni.other_condition).str.lower()
    stands = why.str.contains(STANDS)
    kind = pd.Series("", index=ni.index)
    kind[why.str.contains("coating") & ~stands] = "coating"
    kind[(kind == "") & why.str.contains(WORDS) & ~stands] = "film_or_vapour"
    kind[(kind == "") & (why == "other") & txt.str.contains(WORDS)] = "other"
    return ni[kind != ""].assign(kind=kind[kind != ""])


def paper_files(slug):
    x = WORK / "xml" / f"{slug}.txt"
    pdf = PAPERS / f"{slug}.pdf"
    other = [p for ext in (".txt", ".html") if (p := PAPERS / f"{slug}{ext}").exists()]
    si = sorted(PAPERS.glob(f"{slug}_si*"))
    return x if x.exists() else None, pdf if pdf.exists() else None, other, si


def pdf_info(pdf):
    doc = fitz.open(pdf)
    chars = sum(len(pg.get_text()) for pg in doc)
    return doc.page_count, chars >= 300 * doc.page_count // 2


def val(r):
    d = {}
    for k in FIELDS:
        x = r[k]
        if k in NUMERIC:
            try:
                d[k] = float(x) if x != "" else None
            except ValueError:
                d[k] = None
        elif k == "inferred":
            try:
                d[k] = json.loads(x) if x else []
            except json.JSONDecodeError:
                d[k] = []
        else:
            d[k] = x or None
    return d


def fmt(x):
    if x is None or x == "" or x == []:
        return "-"
    if isinstance(x, float):
        return f"{x:g}"
    if isinstance(x, list):
        return "; ".join(f"{i.get('field')}: {i.get('reason', '')}" for i in x)
    return str(x).replace("|", "/").replace("\n", " ")


def brief_md(fz, files, included):
    xml, pdf, other, si = files
    L = [f"# {fz['slug']}", "", f"Run {fz['run']}" + (f", DOI {fz['doi']}" if fz["doi"] else ""), "", "## Files", ""]
    if xml:
        L.append(f"- XML text (exact numbers, tables as grids, no figures): `{xml.as_posix()}`")
    if pdf:
        n, text = pdf_info(pdf)
        L.append(f"- PDF, {n} pages, {'with a text layer' if text else 'a scan without a text layer'}: "
                 f"`{pdf.as_posix()}`")
    for p in other + si:
        L.append(f"- also: `{p.as_posix()}`")
    if not (xml or pdf or other):
        L.append("- no file of the paper was found: write the paper's file with every group `out` as `other`, "
                 "reason \"no file\"")
    L += ["", "## Values of this paper that are in the dataset already", ""]
    if len(included):
        for g, t in included.groupby("group", sort=False):
            r = t.iloc[0]
            L.append(f"- {g}: {len(t)} values, e.g. {r.id}: {r.compound_name}, {r.conc_value} {r.conc_unit}, "
                     f"{r.method}, {r.electrolyte}, {r.substrate}, IE {r.ie_percent}")
    else:
        L.append("- none")
    for g in fz["groups"]:
        vs = [v for v in fz["values"] if v["group"] == g["group"]]
        L += ["", f"## Group {g['group']} ({len(vs)} values)", "",
              "Left out by the second pass as: " + "; ".join(g["why"])]
        if g["reasons"]:
            L += ["", "What that pass wrote:"] + [f"- {x}" for x in g["reasons"]]
        same = [k for k in FIELDS if len({json.dumps(v[k], sort_keys=True) for v in vs}) == 1 and len(vs) > 1]
        if same:
            L += ["", "The same for every value: " + "; ".join(f"{k} = {fmt(vs[0][k])}" for k in same
                                                             if fmt(vs[0][k]) != "-")]
            empty = [k for k in same if fmt(vs[0][k]) == "-"]
            if empty:
                L.append("Empty for every value: " + ", ".join(empty))
        cols = [k for k in FIELDS if k not in same]
        L += ["", "| id | " + " | ".join(cols) + " | where |", "|" + "---|" * (len(cols) + 2)]
        for v in vs:
            L.append(f"| {v['id']} | " + " | ".join(fmt(v[k]) for k in cols) + f" | {fmt(v['where'])} |")
    return "\n".join(L) + "\n"


def prep(force=False):
    c = candidates()
    for d in ("frozen", "briefs", "xml", "out", "packs", "tmp"):
        (WORK / d).mkdir(parents=True, exist_ok=True)
    z = zipfile.ZipFile(XMLZIP)
    names = {n.split("/")[-1][:-4]: n for n in z.namelist() if n.endswith(".txt")}
    rows = []
    for slug, t in c.groupby("slug", sort=True):
        run = t.run.iloc[0]
        if slug in names and not (WORK / "xml" / f"{slug}.txt").exists():
            (WORK / "xml" / f"{slug}.txt").write_bytes(z.read(names[slug]))
        groups = []
        for g, tg in t.groupby("group", sort=False):
            groups.append({"group": g, "why": sorted(set(tg.why)),
                           "reasons": sorted({x for x in tg.opus_reason if x})[:6]})
        values = [dict(id=r.id, group=r.group, key=r.key, status=r.status, why=r.why, where=r["where"],
                       kind=r.kind, material=r.material, **val(r)) for _, r in t.iterrows()]
        fz = {"slug": slug, "run": run, "doi": t.DOI.iloc[0], "groups": groups, "values": values}
        f = WORK / "frozen" / f"{slug}.json"
        if f.exists() and not force:
            fz = json.loads(f.read_text(encoding="utf-8"))
        else:
            f.write_text(json.dumps(fz, ensure_ascii=False, indent=1), encoding="utf-8")
        files = paper_files(slug)
        fv = pd.read_csv(OPUS / run / "final_values.csv", dtype=str, keep_default_na=False)
        inc = fv[(fv.slug == slug) & fv.status.isin(["accepted", "corrected", "included", "added"])]
        (WORK / "briefs" / f"{slug}.md").write_text(brief_md(fz, files, inc), encoding="utf-8")
        scan = bool(files[1]) and not files[0] and not pdf_info(files[1])[1]
        rows.append(dict(slug=slug, run=run, values=len(values), groups=len(groups), kinds=";".join(sorted(set(t.kind))),
                         xml=bool(files[0]), pdf=bool(files[1]), scan=scan,
                         effort=round(1 + len(values) / 15 + len(groups) / 4 + (1 if scan else 0), 1)))
    p = pd.DataFrame(rows)
    p.to_csv(WORK / "papers.csv", index=False, encoding="utf-8")
    print(f"{len(p)} papers, {int(p['values'].sum())} values; by kind: {c.kind.value_counts().to_dict()}")
    print(f"files: xml {int(p.xml.sum())}, pdf {int(p.pdf.sum())}, scans {int(p.scan.sum())}, "
          f"neither {int((~p.xml & ~p.pdf).sum())}; effort {p.effort.sum():.0f}")


def packed():
    return {s for f in (WORK / "packs").glob("c*.txt") for s in f.read_text(encoding="utf-8").split()}


def pack(target=10.0, maxn=8):
    p = pd.read_csv(WORK / "papers.csv")
    done = packed()
    n = len(list((WORK / "packs").glob("c*.txt")))
    cur, eff = [], 0.0

    def flush():
        nonlocal cur, eff, n
        if cur:
            n += 1
            (WORK / "packs" / f"c{n:02d}.txt").write_text("\n".join(cur) + "\n", encoding="utf-8")
            print(f"c{n:02d}: {len(cur)} papers, effort {eff:.1f}")
        cur, eff = [], 0.0

    for r in p[~p.slug.isin(done)].itertuples():
        if cur and (eff + r.effort > target or len(cur) >= maxn):
            flush()
        cur.append(r.slug)
        eff += r.effort
    flush()


def prompt(pk):
    slugs = (WORK / "packs" / f"{pk}.txt").read_text(encoding="utf-8").split()
    print(f"""Read {len(slugs)} corrosion papers again for the columns application, substrate_kind and coating of the
dataset ExCorr 2.0 (coating pass, pack {pk}).

RECHECK = {HERE.as_posix()}
WORK = {WORK.as_posix()}

Read RECHECK/mendeley/COATING_PROTOCOL.md in full and follow it. Your papers are listed in WORK/packs/{pk}.txt, one
slug per line. For each paper, in that order: read WORK/briefs/<slug>.md, read the parts of the paper the groups
need, decide every group, write WORK/out/<slug>.json, and run
`python -I -X utf8 RECHECK/tools/md_coating.py validate <slug>`; fix what it reports before the next paper. Skip
papers whose out file already validates.

Reply with one line per paper: slug, groups in / out (with the class or the reason), values in / corrected / out /
added, and the most important finding. Then list anything you could not settle.""")


def find(slug, text):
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


def page(slug, n, clip=None, dpi=150):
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
    out = WORK / "tmp" / f"{name}.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    pg.get_pixmap(dpi=dpi, clip=rect).save(out)
    print(out.as_posix())


def smiles_ok(s):
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
    return isinstance(s, str) and bool(s) and Chem.MolFromSmiles(s) is not None


def check_fields(d, where, probs):
    if not isinstance(d, dict):
        probs.append(f"{where}: set must be an object")
        return
    for k, x in d.items():
        if k not in FIELDS:
            probs.append(f"{where}: unknown field {k!r}")
        elif k in NUMERIC and x is not None and (isinstance(x, bool) or not isinstance(x, (int, float))):
            probs.append(f"{where}: {k} must be a number or null, not {x!r}")
        elif k == "method" and x is not None and x not in METHODS:
            probs.append(f"{where}: method {x!r} not in the protocol's list")
        elif k == "smiles" and x and not smiles_ok(x):
            probs.append(f"{where}: SMILES {x!r} does not parse")
        elif k == "inferred" and not (isinstance(x, list) and all(isinstance(i, dict) and "field" in i for i in x)):
            probs.append(f"{where}: inferred must be a list of {{field, reason}}")


def check_class(c, where, probs):
    """The class of a value that comes in: application, substrate_kind, coating, dose, blank."""
    a, k = c.get("application"), c.get("substrate_kind")
    if a not in APPS:
        probs.append(f"{where}: application {a!r} not one of {sorted(APPS)}")
    if k not in KINDS:
        probs.append(f"{where}: substrate_kind {k!r} not one of {sorted(KINDS)}")
    if (a in {"pre_formed_film", "in_coating", "in_matrix"} or k in {"coated_metal", "embedded"}) \
            and not str(c.get("coating") or "").strip():
        probs.append(f"{where}: coating (the film, coating or matrix in the paper's words) is empty")
    if a in APPS - {"in_solution"} and not str(c.get("dose") or "").strip():
        probs.append(f"{where}: dose (how much of the compound was applied, and how) is empty")
    if not str(c.get("blank") or "").strip():
        probs.append(f"{where}: blank (what the efficiency is measured against) is empty")
    if a == "in_matrix" and k not in {"embedded", None}:
        probs.append(f"{where}: in_matrix goes with substrate_kind embedded")


def resolve(fz, o):
    """Every frozen value with its outcome: (value id, 'in' | 'out', fields, class, out_as, reason, locator)."""
    G = {g.get("group"): g for g in o.get("groups", []) if isinstance(g, dict)}
    V = {v.get("id"): v for v in o.get("values", []) if isinstance(v, dict)}
    res = []
    for fv in fz["values"]:
        g = G.get(fv["group"], {})
        v = V.get(fv["id"], {})
        dec = v.get("decision") or g.get("decision")
        fields = {k: fv[k] for k in FIELDS}
        fields.update(g.get("set") or {})
        fields.update(v.get("set") or {})
        cls = {k: v.get(k) if v.get(k) is not None else g.get(k) for k in CLASS_KEYS}
        res.append(dict(id=fv["id"], group=fv["group"], outcome="out" if dec == "out" else "in",
                        corrected=bool(v.get("set") or g.get("set")), fields=fields, cls=cls,
                        out_as=v.get("out_as") or g.get("out_as"),
                        reason=v.get("reason") or g.get("reason") or g.get("note") or "",
                        locator=v.get("locator") or fv.get("where") or "",
                        inconsistent=v.get("inconsistent") or ""))
    return res


def check_in(fields, cls, where, probs):
    check_class(cls, where, probs)
    if not fields.get("compound_name"):
        probs.append(f"{where}: no compound_name")
    if not smiles_ok(fields.get("smiles")):
        probs.append(f"{where}: a value that comes in needs a SMILES that parses (else out as structure_unknown)")
    if fields.get("ie_percent") is None:
        probs.append(f"{where}: no ie_percent")
    if fields.get("method") not in METHODS:
        probs.append(f"{where}: method {fields.get('method')!r} not in the protocol's list")
    if not fields.get("substrate"):
        probs.append(f"{where}: no substrate")
    if cls.get("application") == "in_solution" and fields.get("conc_value") is None \
            and "concentration" not in str(fields.get("other_condition") or "").lower():
        probs.append(f"{where}: in_solution without conc_value (if the paper prints none, say so in other_condition "
                     f"with the word 'concentration')")


def validate(slug, quiet=False):
    fz = json.loads((WORK / "frozen" / f"{slug}.json").read_text(encoding="utf-8"))
    f = WORK / "out" / f"{slug}.json"
    try:
        o = json.loads(f.read_text(encoding="utf-8")) if f.exists() else None
    except json.JSONDecodeError as e:
        o = f"not valid JSON: {e}"
    if not isinstance(o, dict):
        probs = [o or "no out file"]
        if not quiet:
            print(f"{slug}: {probs[0]}")
        return probs
    probs = [f"missing key {k!r}" for k in ("slug", "paper", "groups", "values", "added", "deferred", "summary")
             if k not in o]
    if probs:
        if not quiet:
            print(f"{slug}: " + "; ".join(probs))
        return probs
    if o["slug"] != slug:
        probs.append(f"slug is {o['slug']!r}")
    if not (isinstance(o["paper"], dict) and str(o["paper"].get("subject") or "").strip()):
        probs.append("paper.subject (one sentence: what is tested and how the compound is applied) is empty")
    want = {g["group"] for g in fz["groups"]}
    got = [g.get("group") for g in o["groups"] if isinstance(g, dict)]
    for g in sorted(want - set(got)):
        probs.append(f"group {g} missing from groups")
    for g in sorted(x for x in set(got) if got.count(x) > 1):
        probs.append(f"group {g} listed twice")
    ids = {v["id"] for v in fz["values"]}
    for g in o["groups"]:
        w = f"group {g.get('group')}"
        if g.get("group") not in want:
            probs.append(f"{w}: not in the brief")
            continue
        if g.get("decision") not in {"in", "out"}:
            probs.append(f"{w}: decision must be in or out")
        if g.get("decision") == "out":
            if g.get("out_as") not in OUT_AS:
                probs.append(f"{w}: out_as {g.get('out_as')!r} not one of {sorted(OUT_AS)}")
            if not str(g.get("reason") or "").strip():
                probs.append(f"{w}: reason is empty")
        if g.get("decision") == "in":
            if not str(g.get("evidence") or "").strip():
                probs.append(f"{w}: evidence (where the paper shows the application and the blank) is empty")
            if g.get("values_compared") != "all":
                probs.append(f"{w}: values_compared must be \"all\" (every value of a group that comes in is "
                             f"compared with the print)")
        check_fields(g.get("set") or {}, w + " set", probs)
    for v in o["values"]:
        w = f"value {v.get('id')}"
        if v.get("id") not in ids:
            probs.append(f"{w}: not in the brief")
            continue
        if v.get("decision") not in {"in", "correct", "out"}:
            probs.append(f"{w}: decision must be in, correct or out")
        if v.get("decision") == "correct" and not v.get("set"):
            probs.append(f"{w}: correct without set")
        if v.get("decision") == "out":
            if v.get("out_as") not in OUT_AS:
                probs.append(f"{w}: out_as {v.get('out_as')!r} not one of {sorted(OUT_AS)}")
            if not str(v.get("reason") or "").strip():
                probs.append(f"{w}: reason is empty")
        check_fields(v.get("set") or {}, w + " set", probs)
    if not any(p.startswith(("group", "value")) for p in probs):
        for r in resolve(fz, o):
            if r["outcome"] == "in":
                check_in(r["fields"], r["cls"], f"value {r['id']}", probs)
                if r["cls"].get("application") == "in_solution" and r["cls"].get("substrate_kind") == "bare_metal" \
                        and not r["reason"]:
                    probs.append(f"value {r['id']}: in_solution on bare_metal: say in the group's note why the "
                                 f"second pass was wrong to leave it out")
    if not isinstance(o["added"], list) or len(o["added"]) > MAX_ADDED:
        probs.append(f"added: a list of at most {MAX_ADDED} values (more goes to deferred)")
    else:
        for i, a in enumerate(o["added"], 1):
            w = f"added {i}"
            if not isinstance(a, dict):
                probs.append(f"{w}: not an object")
                continue
            if not str(a.get("group") or "").strip() or not str(a.get("locator") or "").strip():
                probs.append(f"{w}: group and locator are required")
            fields = {k: a.get(k) for k in FIELDS}
            fields["inferred"] = fields["inferred"] or []
            check_fields(fields, w, probs)
            G = {g.get("group"): g for g in o["groups"]}
            cls = {k: a.get(k) if a.get(k) is not None else G.get(a.get("group"), {}).get(k) for k in CLASS_KEYS}
            check_in(fields, cls, w, probs)
    if not isinstance(o["deferred"], list) or not all(isinstance(d, dict) and d.get("what") for d in o["deferred"]):
        probs.append("deferred: a list of {what, where, why}")
    if not str(o["summary"]).strip():
        probs.append("summary is empty")
    if not quiet:
        res = resolve(fz, o)
        n_in = sum(r["outcome"] == "in" for r in res)
        print(f"{slug}: " + ("ok" if not probs else f"{len(probs)} problem(s)")
              + f" | {len(res)} values of the brief: {n_in} in, {len(res) - n_in} out; "
                f"{len(o['added']) if isinstance(o['added'], list) else '?'} added")
        for p in probs[:40]:
            print("  - " + p)
    return probs


def status():
    for f in sorted((WORK / "packs").glob("c*.txt")):
        slugs = f.read_text(encoding="utf-8").split()
        ok = sum(not validate(s, quiet=True) for s in slugs)
        there = sum((WORK / "out" / f"{s}.json").exists() for s in slugs)
        print(f"{f.stem}: {ok}/{len(slugs)} valid" + (f", {there - ok} with problems" if there > ok else ""))


def overrides():
    """Decisions taken after reading the agents' answers that take a value out although the agent took it in
    (mendeley/coating/coordinator_overrides.csv: slug, group, id ('*' for the whole group), out_as, reason)."""
    f = RES / "coordinator_overrides.csv"
    if not f.exists():
        return {}
    o = pd.read_csv(f, dtype=str, keep_default_na=False)
    return {(r.slug, r.group, r.id): (r.out_as, r.reason) for r in o.itertuples()}


def value_fixes():
    """Fixes to single fields of values that come in (mendeley/coating/value_fixes.csv: slug, id, field, value,
    reason; written by tools/coating_audit_fixes.py)."""
    f = RES / "value_fixes.csv"
    if not f.exists():
        return {}
    o = pd.read_csv(f, dtype=str, keep_default_na=False)
    assert set(o.field) <= {"dose", "smiles", "compound_name", "paper_inconsistent", "method", "other_condition",
                            "coating", "blank"}, set(o.field)
    out = {}
    for r in o.itertuples():
        out.setdefault((r.slug, r.id), {})[r.field] = r.value
    return out


def merge():
    RES.mkdir(exist_ok=True)
    p = pd.read_csv(WORK / "papers.csv")
    ins, outs, deferred, papers = [], [], [], []
    OV = overrides()
    used = set()
    for slug in p.slug:
        fz = json.loads((WORK / "frozen" / f"{slug}.json").read_text(encoding="utf-8"))
        if validate(slug, quiet=True):
            papers.append(dict(slug=slug, run=fz["run"], state="not answered or not valid"))
            continue
        o = json.loads((WORK / "out" / f"{slug}.json").read_text(encoding="utf-8"))
        by_id = {v["id"]: v for v in fz["values"]}
        n_in = n_out = 0
        for r in resolve(fz, o):
            fv = by_id[r["id"]]
            for k in ((slug, r["group"], r["id"]), (slug, r["group"], "*")):
                if k in OV and r["outcome"] == "in":
                    r["outcome"], r["out_as"] = "out", OV[k][0]
                    r["reason"] = f"coordinator: {OV[k][1]} (agent: in as {r['cls'].get('application')})"
                    used.add(k)
                elif k in OV and k[2] != "*" and r["outcome"] == "out" and r["out_as"] != OV[k][0]:      # another reason for an out value, named by its id
                    r["reason"] = f"coordinator: {OV[k][1]} (agent: {r['out_as']}: {r['reason']})"
                    r["out_as"] = OV[k][0]
                    used.add(k)
            base = dict(slug=slug, run=fz["run"], DOI=fz["doi"], id=r["id"], group=r["group"], key=fv["key"],
                        earlier_why=fv["why"], where=r["locator"])
            f = dict(r["fields"])
            f["inferred"] = json.dumps(f["inferred"] or [], ensure_ascii=False)
            if r["outcome"] == "in":
                n_in += 1
                c = r["cls"]
                if c["application"] != "in_solution":   # the dose is not a concentration in the test solution
                    f["conc_value"] = f["conc_unit"] = None
                ins.append({**base, "status": "corrected" if r["corrected"] else "accepted", **f,
                            "application": c["application"], "substrate_kind": c["substrate_kind"],
                            "coating": c.get("coating") or "", "dose": c.get("dose") or "", "blank": c["blank"],
                            "paper_inconsistent": r["inconsistent"], "note": r["reason"], "material": fv["material"]})
            else:
                n_out += 1
                outs.append({**base, "out_as": r["out_as"], "reason": r["reason"], **f})
        G = {g["group"]: g for g in o["groups"]}
        for i, a in enumerate(o["added"], 1):
            c = {k: a.get(k) if a.get(k) is not None else G.get(a.get("group"), {}).get(k) for k in CLASS_KEYS}
            f = {k: a.get(k) for k in FIELDS}
            f["inferred"] = json.dumps(f["inferred"] or [], ensure_ascii=False)
            if c["application"] != "in_solution":
                f["conc_value"] = f["conc_unit"] = None
            k = (slug, a["group"], "*")
            if (slug, a["group"], f"{a['group']}-A{i:02d}") in OV:      # an added value taken out on its own
                k = (slug, a["group"], f"{a['group']}-A{i:02d}")
            if k in OV:      # a group taken out by the coordinator takes its added values with it
                used.add(k)
                outs.append(dict(slug=slug, run=fz["run"], DOI=fz["doi"], id=f"{a['group']}-A{i:02d}",
                                 group=a["group"], key=f"coating_added:{slug}:{i}", earlier_why="",
                                 where=a["locator"], out_as=OV[k][0], reason=f"coordinator: {OV[k][1]}", **f))
                continue
            ins.append(dict(slug=slug, run=fz["run"], DOI=fz["doi"], id=f"{a['group']}-A{i:02d}", group=a["group"],
                            key=f"coating_added:{slug}:{i}", earlier_why="", where=a["locator"], status="added", **f,
                            application=c["application"], substrate_kind=c["substrate_kind"],
                            coating=c.get("coating") or "", dose=c.get("dose") or "", blank=c["blank"],
                            paper_inconsistent=a.get("inconsistent") or "", note=a.get("note") or "", material=""))
        for d in o["deferred"]:
            deferred.append(dict(slug=slug, run=fz["run"], what=d.get("what"), where=d.get("where", ""),
                                 why=d.get("why", "")))
        papers.append(dict(slug=slug, run=fz["run"], state="answered", subject=o["paper"].get("subject", ""),
                           note=o["paper"].get("note", ""), values_in=n_in, values_out=n_out, added=len(o["added"]),
                           deferred=len(o["deferred"]), summary=o["summary"]))
    ins, outs, papers = pd.DataFrame(ins), pd.DataFrame(outs), pd.DataFrame(papers)
    VF = value_fixes()
    at = {(s_, i_): n for n, (s_, i_) in enumerate(zip(ins.slug, ins.id))}
    gone = sorted(k for k in VF if k not in at)
    assert not gone, f"value_fixes.csv names values that do not come in: {gone[:5]}"
    for k, fields in VF.items():
        for field, value in fields.items():
            ins.at[ins.index[at[k]], field] = value
        if ins.at[ins.index[at[k]], "status"] == "accepted":
            ins.at[ins.index[at[k]], "status"] = "corrected"
    ins.to_csv(RES / "final_values.csv", index=False, encoding="utf-8")
    outs.to_csv(RES / "out_values.csv", index=False, encoding="utf-8")
    pd.DataFrame(deferred, columns=["slug", "run", "what", "where", "why"]).to_csv(RES / "deferred.csv", index=False,
                                                                                    encoding="utf-8")
    papers.to_csv(RES / "papers.csv", index=False, encoding="utf-8")
    L = [f"papers: {len(papers)}, answered {int((papers.state == 'answered').sum())}",
         f"values in: {len(ins)} ({int((ins.status == 'added').sum()) if len(ins) else 0} added), "
         f"in {ins.slug.nunique() if len(ins) else 0} papers", f"values out: {len(outs)}"]
    if len(ins):
        L += ["", "in, by application and substrate_kind:",
              ins.groupby(["application", "substrate_kind"]).agg(values=("id", "size"), papers=("slug", "nunique"))
              .to_string()]
    if len(outs):
        L += ["", "out, by reason:",
              outs.groupby("out_as").agg(values=("id", "size"), papers=("slug", "nunique")).to_string()]
    L += ["", f"deferred entries: {len(deferred)}",
          f"value fixes: {sum(len(v) for v in VF.values())} fields of {len(VF)} values",
          f"coordinator overrides: {len(OV)} lines, {len(used)} used"
          + (f"; NOT USED: {sorted(set(OV) - used)}" if set(OV) - used else "")]
    (RES / "stats.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    with zipfile.ZipFile(MD / "_archives" / "coating_pass.zip", "w", zipfile.ZIP_DEFLATED) as z:
        for d in ("frozen", "briefs", "out", "packs"):
            for f in sorted((WORK / d).glob("*")):
                z.write(f, f"coating_pass/{d}/{f.name}")
        z.write(WORK / "papers.csv", "coating_pass/papers.csv")


def numcheck():
    """Is the efficiency of every value that comes in printed in the paper's text? A script's look, independent of
    the agents: the number is searched in the XML text or the PDF's text layer (not in images). Writes
    mendeley/coating/numcheck.csv and prints the share found per paper file kind."""
    fv = pd.read_csv(RES / "final_values.csv", dtype=str, keep_default_na=False)
    rows, cache = [], {}
    for r in fv.itertuples():
        if r.slug not in cache:
            xml, pdf, other, si = paper_files(r.slug)
            t, kind = "", "none"
            if xml:
                t, kind = xml.read_text(encoding="utf-8"), "xml"
            if pdf and (not xml or True):
                try:
                    t += "\n" + "\n".join(pg.get_text() for pg in fitz.open(pdf))
                    kind = "xml+pdf" if xml else "pdf"
                except Exception:
                    pass
            for p in other:
                t += "\n" + p.read_text(encoding="utf-8", errors="replace")
            for ch in ",⋅·∙":      # decimal signs some journals print
                t = t.replace(ch, ".")
            cache[r.slug] = (t.replace("−", "-").replace("–", "-"), kind)
        t, kind = cache[r.slug]
        try:
            x = abs(float(r.ie_percent))
        except ValueError:
            rows.append(dict(slug=r.slug, id=r.id, ie=r.ie_percent, file=kind, found="no number"))
            continue
        s = f"{x:.4f}".rstrip("0").rstrip(".")
        whole, _, frac = s.partition(".")
        pat = rf"(?<![\d.]){re.escape(whole)}" + (rf"\.{frac}0*" if frac else r"(\.0+)?") + r"(?![\d])"
        # 0.94 printed for 94 % (fractions) counts as found, marked
        found = "yes" if re.search(pat, t) else ""
        if not found and x <= 100:
            f2 = f"{x / 100:.6f}".rstrip("0").rstrip(".")
            if re.search(rf"(?<![\d.]){re.escape(f2)}0*(?![\d])", t) or re.search(
                    rf"(?<![\d.]){re.escape(f2[1:] if f2.startswith('0.') else f2)}0*(?![\d])", t):
                found = "as a fraction"
        rows.append(dict(slug=r.slug, id=r.id, ie=r.ie_percent, file=kind,
                         found=found or ("no text layer" if len(t) < 2000 else "no")))
    c = pd.DataFrame(rows)
    c.to_csv(RES / "numcheck.csv", index=False, encoding="utf-8")
    print(c.groupby(["file", "found"]).size().to_string())
    miss = c[c.found == "no"]
    print(f"\nnot found: {len(miss)} values in {miss.slug.nunique()} papers")
    print(miss.groupby("slug").size().sort_values(ascending=False).head(40).to_string())


if __name__ == "__main__":
    a = sys.argv[1:]
    cmd = a[0] if a else ""
    if cmd == "prep":
        prep(force="--force" in a)
    elif cmd == "pack":
        pack(opt(a, "--target", 10.0), opt(a, "--max", 8))
    elif cmd == "prompt":
        prompt(a[1])
    elif cmd == "find":
        find(a[1], " ".join(a[2:]))
    elif cmd == "page":
        page(a[1], int(a[2]), opt(a, "--clip", "") or None, opt(a, "--dpi", 150))
    elif cmd == "validate":
        bad = [s for s in a[1:] if validate(s)]
        sys.exit(1 if bad else 0)
    elif cmd == "status":
        status()
    elif cmd == "merge":
        merge()
    elif cmd == "numcheck":
        numcheck()
    else:
        print(__doc__)

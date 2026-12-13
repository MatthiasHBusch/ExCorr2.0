"""Reading run for the open stereo entries: tasks per paper, tools for the reading agents, check and merge.

    python stereo_run.py prep                    tasks, briefs and packs for the entries that are still open
    python stereo_run.py prompt <pack>           the task text of one pack
    python stereo_run.py status                  packs and papers done

  for the agents (see STEREO_PROTOCOL.md):
    python stereo_run.py scan <slug>             lines of the paper that may state a configuration, with pages
    python stereo_run.py find <slug> "<text>"    pages that mention a string
    python stereo_run.py text <slug> <page>[-<page>]   the text of pages
    python stereo_run.py page <slug> <page> [--clip x0,y0,x1,y1] [--dpi 150]   a page as an image (prints the path)
    python stereo_run.py isomers "<SMILES>"      the stereoisomers over the open elements, with R/S and E/Z
    python stereo_run.py name "<name>" "<SMILES>"   the configuration a name states, put on the structure
    python stereo_run.py check <slug>            validate RUN/out/<slug>.json

    python stereo_run.py merge                   take the checked answers into stereo_entries.csv
"""
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import stereo_lib as L  # noqa: E402

RUN = HERE / "run1"
PAPERS = HERE.parent / "cache" / "papers"
PAGES = L.WORK / "pages"
PDF_PY = "python"      # an interpreter with PyMuPDF (fitz)
XML = L.WORK / "xml"                             # Elsevier full text as plain text (tables as grids, no figures)
VERDICTS = ("stated", "mixture", "not_stated", "unsure")
BASES = ("name", "drawing", "text", "supplier", "trivial_name")
SCAN = re.compile(
    r"racem|enantio|diastereo|stereo|isomer|chiral|optical|levo|dextro|configur|(?<![A-Za-z])[DL]-[A-Za-z(]|\bDL\b"
    r"|\([RSEZ]\)|\(\d*[a-z]?[RSEZ](?:,\s*\d*[a-z]?[RSEZ])*\)|(?<![A-Za-z])(?:cis|trans|syn|anti)[- ]"
    r"|\([+\u2212\u2013-]\)|\(\u00b1\)|Sigma|Aldrich|Merck|Fluka|Acros|Alfa Aesar|TCI|purchased|supplied|obtained from"
    r"|procured|commercial|synthes|prepared (?:by|from|according)|recrystalli|extracted|isolated from", re.I)


# ---- the paper ----------------------------------------------------------------------------------------------

def files(slug):
    pdf = PAPERS / f"{slug}.pdf"
    other = [p for ext in (".txt", ".html") if (p := PAPERS / f"{slug}{ext}").exists()]
    if (XML / f"{slug}.txt").exists():
        other.append(XML / f"{slug}.txt")
    si = sorted(p for p in PAPERS.glob(f"{slug}_si*") if p.suffix.lower() in (".pdf", ".txt", ".html", ".docx"))
    return (pdf if pdf.exists() else None), other, si


def _pages(pdf):
    import fitz
    doc = fitz.open(pdf)
    return [pg.get_text() for pg in doc]


def _sources(slug):
    """[(label, [text per page or per block])] of the paper and its supplements."""
    pdf, other, si = files(slug)
    out = []
    if pdf:
        out.append(("pdf", _pages(pdf)))
    for p in other:
        t = re.sub(r"<[^>]+>", " ", p.read_text(encoding="utf-8", errors="replace")) if p.suffix == ".html" \
            else p.read_text(encoding="utf-8", errors="replace")
        lines = t.splitlines()
        out.append(("xml" if p.parent == XML else p.name, ["\n".join(lines[i:i + 60]) for i in range(0, len(lines), 60)]))
    for p in si:
        if p.suffix.lower() == ".pdf":
            out.append((p.name, _pages(p)))
    return out


def scan(slug):
    src = _sources(slug)
    if not src:
        print("no file of this paper in the cache")
        return
    for label, pages in src:
        chars = sum(len(t) for t in pages)
        print(f"== {label}: {len(pages)} pages, {chars} characters of text"
              + ("  (a scan without a text layer: read the page images)" if chars < 150 * len(pages) else ""))
        n = 0
        for i, t in enumerate(pages, 1):
            lines = [" ".join(x.split()) for x in t.splitlines()]
            for j, line in enumerate(lines):
                if SCAN.search(line) and len(line) > 3:
                    ctx = " ".join(lines[max(0, j - 1):j + 2])
                    print(f"p{i}: {ctx[:300]}")
                    n += 1
                    if n >= 120:
                        break
            if n >= 120:
                print("... (more hits; use find)")
                break


def find(slug, text):
    t = text.lower()
    for label, pages in _sources(slug):
        for i, s in enumerate(pages, 1):
            low = s.lower()
            j = low.find(t)
            k = 0
            while j >= 0 and k < 4:
                print(f"{label} page {i}: ...{' '.join(s[max(0, j - 80):j + 220].split())}...")
                j = low.find(t, j + 1)
                k += 1


def text(slug, rng, which="pdf"):
    a, _, b = rng.partition("-")
    a, b = int(a), int(b or a)
    for label, pages in _sources(slug):
        if label != which:
            continue
        for i in range(a, min(b, len(pages)) + 1):
            print(f"----- {label} page {i} -----")
            print(pages[i - 1])
        return
    print("no such file; files:", [x[0] for x in _sources(slug)])


def page(slug, n, clip=None, dpi=150, which=None):
    import fitz
    pdf, _, si = files(slug)
    src = pdf
    if which:
        src = next((p for p in si if p.name == which), None)
    if src is None:
        print("no PDF for this paper")
        return
    doc = fitz.open(src)
    pg = doc[int(n) - 1]
    rect = None
    name = f"{src.stem}_p{n}"
    if clip:
        x0, y0, x1, y1 = map(float, clip.split(","))
        w, h = pg.rect.width, pg.rect.height
        rect = fitz.Rect(x0 * w, y0 * h, x1 * w, y1 * h)
        name += "_" + "-".join(f"{float(c):g}" for c in clip.split(","))
    PAGES.mkdir(parents=True, exist_ok=True)
    out = PAGES / f"{name}_{dpi}.png"
    pg.get_pixmap(dpi=int(dpi), clip=rect).save(out)
    print(out.as_posix())


# ---- structures ---------------------------------------------------------------------------------------------

def isomers_cmd(smiles):
    from rdkit import Chem
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        print("the SMILES cannot be parsed")
        return
    for i, d in L.describe(m):
        print(f"{i}: {d}")
    iso, why = L.isomers(smiles, cap=64)
    if iso is None:
        print("not listed:", why, "- use the name command with a name that states the configuration")
        return
    for k, (s, lab) in enumerate(iso, 1):
        print(f"{k:2d}  {' '.join(f'{a}={b}' for a, b in lab.items()):30s} {s}")


def name_cmd(name, smiles):
    done = False
    for src in ("OPSIN", "PubChem"):
        ref, got = L.resolve_name(name, source=src)
        if ref is None:
            print(f"{src}: {got}")
            continue
        new, why = L.transfer(smiles, ref)
        if new:
            e = L.elements(new)
            print(f"{src} reads the name as {ref}")
            print(f"on the dataset structure: {new}   (still open: {e[1]} centres, {e[3]} double bonds)")
            done = True
            break
        print(f"{src} reads the name as {ref}, but: {why}")
    L.save_cache()
    if not done:
        print("no configuration could be taken from this name")


# ---- tasks --------------------------------------------------------------------------------------------------

def open_entries():
    import pandas as pd
    import stereo_resolve as R
    e = R.load()
    e["final"] = [R.final_status(r) for r in e.itertuples()]
    return e[e.final.isin(R.OPEN)].copy()


def plain_candidates(name):
    out = [name]
    for g in re.findall(r"\(([^()]{4,})\)", name):
        out.append(g)
    out.append(re.sub(r"\([^()]*\)", " ", name))
    for sep in (", ", "; "):
        if sep in name:
            out += name.split(sep)[:2]
    seen, res = set(), []
    for c in out:
        c = " ".join(c.split()).strip(" ,;")
        if 4 <= len(c) <= 200 and c.lower() not in seen:
            seen.add(c.lower())
            res.append(c)
    return res[:4]


def pubchem_hint(name, smiles):
    """A fully assigned structure that PubChem gives for the name of the row (a hint for the agent, not a result)."""
    for c in plain_candidates(name):
        ref, _ = L.resolve_name(c, source="PubChem")
        if ref is None:
            continue
        new, _ = L.transfer(smiles, ref)
        if new:
            return c, new
    return None


def prep():
    o = open_entries()
    (RUN / "tasks").mkdir(parents=True, exist_ok=True)
    (RUN / "briefs").mkdir(exist_ok=True)
    (RUN / "out").mkdir(exist_ok=True)
    (RUN / "packs").mkdir(exist_ok=True)
    from rdkit import Chem
    hints, missing, efforts = {}, [], {}
    todo = o[["name", "smiles_now"]].drop_duplicates()
    for k, (name, smi) in enumerate(zip(todo.name, todo.smiles_now)):
        if name:
            hints[(name, smi)] = pubchem_hint(name, smi)
        if k % 100 == 99:
            L.save_cache()
            print(f"  name lookups {k + 1} of {len(todo)}", flush=True)
    L.save_cache()
    for slug, g in o.groupby("slug"):
        pdf, other, si = files(slug)
        if not (pdf or other):
            missing.append((slug, g.DOI.iloc[0], len(g), int(g.rows.astype(int).sum())))
            continue
        task = {"slug": slug, "doi": g.DOI.iloc[0], "entries": []}
        md = [f"# {slug}", "", f"DOI {g.DOI.iloc[0]}", "",
              "Files: " + ", ".join([f"{slug}.pdf"] * bool(pdf) + [p.name for p in other] + [p.name for p in si]), ""]
        if not pdf:
            md += ["No PDF of this paper, only its text: label `xml`, in blocks of 60 lines that the tools call pages",
                   "(`text <slug> 3 --file xml`). It has no figures, so a drawing cannot be checked: say so in `where`.", ""]
        for r in g.itertuples():
            m = Chem.MolFromSmiles(r.smiles_now)
            desc = L.describe(m)
            iso, why = L.isomers(r.smiles_now, cap=16)
            hint = hints.get((r.name, r.smiles_now))
            task["entries"].append({"entry": r.entry, "name": r.name, "smiles": r.smiles_now, "set_before": r.basis,
                                    "open": [i for i, _ in desc]})
            md += [f"## {r.entry}", "", f"- name in the dataset: {r.name or '(none)'}",
                   f"- values: {r.rows}; where: {r.locators or '-'}", f"- structure: `{r.smiles_now}`"]
            if r.basis:
                md.append(f"- set before: {r.basis}")
            md.append("- open:")
            md += [f"  - {i}: {d}" for i, d in desc]
            if iso:
                md.append("- stereoisomers over the open elements:")
                md += [f"  - `{s}`  ({', '.join(f'{a}={b}' for a, b in lab.items())})" for s, lab in iso]
            else:
                md.append(f"- stereoisomers: not listed here ({why or 'too many'}); use the `isomers` or the `name` command")
            if hint:
                md.append(f'- PubChem\'s record for "{hint[0]}" would give `{hint[1]}`. Use it only as the protocol says '
                          f"(a name that denotes one stereoisomer).")
            md.append("")
        (RUN / "tasks" / f"{slug}.json").write_text(json.dumps(task, ensure_ascii=False, indent=1), encoding="utf-8")
        (RUN / "briefs" / f"{slug}.md").write_text("\n".join(md), encoding="utf-8")
        efforts[slug] = 1.0 + 0.35 * len(g)
    # packs
    packs, cur, load = [], [], 0.0
    for slug in sorted(efforts):
        if cur and (load + efforts[slug] > 16.0 or len(cur) >= 10):
            packs.append(cur)
            cur, load = [], 0.0
        cur.append(slug)
        load += efforts[slug]
    if cur:
        packs.append(cur)
    for old in (RUN / "packs").glob("p*.txt"):
        old.unlink()
    for k, pk in enumerate(packs, 1):
        (RUN / "packs" / f"p{k:02d}.txt").write_text("\n".join(pk) + "\n", encoding="utf-8")
    with open(RUN / "no_paper.csv", "w", encoding="utf-8", newline="\n") as f:
        f.write("slug,doi,entries,rows\n")
        for row in missing:
            f.write(",".join(str(x) for x in row) + "\n")
    print("papers with a task:", len(efforts), "| entries:", sum(len(json.loads(p.read_text(encoding='utf-8'))['entries'])
                                                                  for p in (RUN / 'tasks').glob('*.json') if p.stem in efforts),
          "| packs:", len(packs), "| papers without a file:", len(missing),
          "| entries with a PubChem hint:", sum(1 for v in hints.values() if v))


def prompt(pk):
    slugs = (RUN / "packs" / f"{pk}.txt").read_text(encoding="utf-8").split()
    py = "python -I -X utf8"
    print(f"""Find out what {len(slugs)} corrosion-inhibition papers state about the stereochemistry of their compounds
(stereo run of ExCorr 2.0, pack {pk}).

STEREO = {HERE.as_posix()}
RUN = {RUN.as_posix()}
TOOL = {py} {HERE.as_posix()}/stereo_run.py

Read STEREO/STEREO_PROTOCOL.md in full and follow it. Your papers are listed in RUN/packs/{pk}.txt, one slug per line.
For each paper, in that order: read RUN/briefs/<slug>.md, read in the paper what it says about each entry, write
RUN/out/<slug>.json, and run `TOOL check <slug>`; fix what it reports before the next paper. Skip papers whose out file
already passes the check. Write nothing else and change no other file.

Reply with one line per paper: slug, entries stated / mixture / not_stated / unsure. Then list what you could not
settle and why.""")


# ---- check and merge ----------------------------------------------------------------------------------------

def check(slug, quiet=False):
    probs = []
    tp, op = RUN / "tasks" / f"{slug}.json", RUN / "out" / f"{slug}.json"
    if not tp.exists():
        probs.append("no task for this slug")
    if not op.exists():
        probs.append("no out file")
    if probs:
        if not quiet:
            print("\n".join(probs))
        return probs
    task = json.loads(tp.read_text(encoding="utf-8"))
    try:
        out = json.loads(op.read_text(encoding="utf-8"))
    except Exception as ex:
        probs.append(f"the out file is not valid JSON: {ex}")
        if not quiet:
            print("\n".join(probs))
        return probs
    ans = {a.get("entry"): a for a in out.get("entries", []) if isinstance(a, dict)}
    if out.get("slug") != slug:
        probs.append('key "slug" missing or wrong')
    for t in task["entries"]:
        a = ans.get(t["entry"])
        w = t["entry"]
        if a is None:
            probs.append(f"{w}: no answer")
            continue
        v = a.get("verdict")
        if v not in VERDICTS:
            probs.append(f"{w}: verdict must be one of {VERDICTS}")
            continue
        if not str(a.get("where", "")).strip():
            probs.append(f"{w}: 'where' is empty (say which pages, sections or figures you read)")
        if v in ("stated", "mixture") and len(str(a.get("evidence", "")).strip()) < 8:
            probs.append(f"{w}: 'evidence' is empty (quote the paper or describe the drawing)")
        smi = str(a.get("smiles", "") or "").strip()
        if v == "stated":
            if a.get("basis") not in BASES:
                probs.append(f"{w}: basis must be one of {BASES}")
            if not smi:
                probs.append(f"{w}: verdict stated needs 'smiles' (from the isomers or the name command)")
                continue
            if not L.same_connectivity(smi, t["smiles"]):
                probs.append(f"{w}: 'smiles' is not the structure of the brief with a configuration added")
                continue
            if not L.more_assigned(t["smiles"], smi):
                probs.append(f"{w}: 'smiles' assigns nothing that was open")
                continue
            old, _ = L.isomers(t["smiles"], cap=4096)
            new, _ = L.isomers(smi, cap=4096)
            if old is not None and new is not None:
                full = {s for s, _ in old}
                part = {s for s, _ in new} or {smi}
                if not part <= full:
                    probs.append(f"{w}: 'smiles' is not one of the stereoisomers of the brief's structure "
                                 f"(take it from the isomers or the name command, do not write it by hand)")
            left = L.elements(smi)
            if left[1] + left[3] and a.get("rest") not in ("not_stated", "mixture"):
                probs.append(f"{w}: 'smiles' leaves {left[1]} centres and {left[3]} double bonds open: "
                             f"say in 'rest' whether they are not_stated or a mixture")
        elif smi:
            probs.append(f"{w}: 'smiles' must be empty unless the verdict is stated")
        if v == "mixture" and a.get("mixture_of") not in ("enantiomers", "diastereomers", "E/Z", "anomers", "isomers"):
            probs.append(f"{w}: mixture needs 'mixture_of': enantiomers, diastereomers, E/Z, anomers or isomers")
        cc = str(a.get("convention_check", "") or "")
        if cc and cc not in ("confirmed", "contradicted"):
            probs.append(f"{w}: convention_check must be empty, confirmed or contradicted")
    extra = set(ans) - {t["entry"] for t in task["entries"]}
    if extra:
        probs.append(f"answers for entries that are not in the task: {sorted(extra)}")
    if not quiet:
        print("\n".join(probs) if probs else f"ok: {len(task['entries'])} entries")
    return probs


def status():
    done = tot = 0
    for p in sorted((RUN / "packs").glob("p*.txt")):
        slugs = p.read_text(encoding="utf-8").split()
        ok = sum(1 for s in slugs if not check(s, quiet=True))
        done += ok
        tot += len(slugs)
        print(f"{p.stem}: {ok} of {len(slugs)}")
    print(f"papers done: {done} of {tot}")


def merge():
    import stereo_resolve as R
    e = R.load()
    for c in ("natural_form", "racemic_by_synthesis", "agent_comment", "convention_check", "verdict"):
        if c not in e.columns:
            e[c] = ""
    idx = {x: i for i, x in enumerate(e.entry)}
    n = dict.fromkeys(VERDICTS, 0)
    papers = 0
    for tp in sorted((RUN / "tasks").glob("*.json")):
        slug = tp.stem
        if check(slug, quiet=True):
            continue
        papers += 1
        out = json.loads((RUN / "out" / f"{slug}.json").read_text(encoding="utf-8"))
        for a in out["entries"]:
            i = idx.get(a["entry"])
            if i is None or e.at[i, "verdict"]:
                continue
            v = a["verdict"]
            n[v] += 1
            e.at[i, "verdict"] = v
            ev = f'{a.get("where", "")}: {a.get("evidence", "")}'.strip(": ")
            if v == "stated":
                e.at[i, "smiles_now"] = a["smiles"]
                e.at[i, "basis"] = R.add_basis(e.at[i, "basis"], f'paper ({a["basis"]})')
                e.at[i, "evidence"] = ev
                if a.get("rest") == "not_stated":
                    e.at[i, "not_stated"] = "1"
                elif a.get("rest") == "mixture":
                    e.at[i, "mixture"] = "1"
            elif v == "mixture":
                e.at[i, "mixture"] = "all" if a.get("mixture_of") in ("E/Z", "isomers") else "1"
                e.at[i, "basis"] = R.add_basis(e.at[i, "basis"], f'paper: mixture of {a.get("mixture_of")}')
                e.at[i, "evidence"] = ev
            elif v == "not_stated":
                e.at[i, "not_stated"] = "1"
                e.at[i, "evidence"] = ev
            e.at[i, "natural_form"] = str(a.get("natural_form", "") or "")
            e.at[i, "racemic_by_synthesis"] = str(a.get("racemic_by_synthesis", "") or "")
            e.at[i, "agent_comment"] = str(a.get("comment", "") or "")
            e.at[i, "convention_check"] = str(a.get("convention_check", "") or "")
    R.save(e)
    print("papers merged:", papers, "|", n)


if __name__ == "__main__":
    a = sys.argv[1:]
    cmd = a[0]

    def opt(name, default=None):
        return a[a.index(name) + 1] if name in a else default

    if cmd in ("scan", "find", "text", "page"):
        try:
            import fitz  # noqa: F401
        except ImportError:                        # PyMuPDF and RDKit may live in two environments
            import subprocess
            sys.exit(subprocess.run([PDF_PY, "-I", "-X", "utf8", str(Path(__file__).resolve()), *a]).returncode)
    if cmd == "prep":
        prep()
    elif cmd == "prompt":
        prompt(a[1])
    elif cmd == "status":
        status()
    elif cmd == "scan":
        scan(a[1])
    elif cmd == "find":
        find(a[1], a[2])
    elif cmd == "text":
        text(a[1], a[2], opt("--file", "pdf"))
    elif cmd == "page":
        page(a[1], a[2], opt("--clip"), opt("--dpi", 150), opt("--file"))
    elif cmd == "isomers":
        isomers_cmd(a[1])
    elif cmd == "name":
        name_cmd(a[1], a[2])
    elif cmd == "check":
        sys.exit(1 if check(a[1]) else 0)
    elif cmd == "merge":
        merge()
    else:
        sys.exit("unknown command")

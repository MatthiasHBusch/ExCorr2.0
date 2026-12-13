"""Coating pass, second part: rows that are in ExCorr 2.0 already (blocks excorr_v1, excorr_added, cordata,
mined_search) and whose paper may hold coatings, films formed beforehand, concrete, vapour-phase tests, galvanic
couples or coated substrates. Agents (Claude Sonnet 5.5) read the paper and give every row its `application`,
`substrate_kind` and `coating` (protocol: mendeley/COATING_PROTOCOL.md, section "Rows that are in the dataset").

    python -I -X utf8 tools/md_coating_rows.py prep            briefs for the candidates of blocks_screen.csv
    python -I -X utf8 tools/md_coating_rows.py pack [--max 6]  packs/rNN.txt
    python -I -X utf8 tools/md_coating_rows.py prompt <pack>
    python -I -X utf8 tools/md_coating_rows.py validate <slug> [...]
    python -I -X utf8 tools/md_coating_rows.py status
    python -I -X utf8 tools/md_coating_rows.py merge           mendeley/coating/rows_classes.csv

Candidates: papers the text screen marks (tools/coating_screen_blocks.py), and papers with a row whose own text
(locator, substrate, other_condition) names a coating, a SAM or a film. Papers with more than MAX_ROWS rows are not
given to an agent (listed by `prep`). Working folder: cache/coating_pass/rows.
"""
import json
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import md_coating as mc  # noqa: E402

WORK = mc.WORK / "rows"
SCREEN = mc.RES / "blocks_screen.csv"
BLOCKS = ("excorr_v1", "excorr_added", "cordata", "mined_search")
MAX_ROWS = 200
SHOW = ["IUPAC", "conc_value", "conc_unit", "AggressiveComponent", "substrate_as_reported", "Alloy", "Method",
        "Temperatue_Celsius", "duration_h", "pH", "IE", "other_condition", "locator"]
ROWWORDS = (r"coated|coating|self-assembl|\bsams?\b|pre-?treat|pre-?formed|pre-?film|sol-gel|primer|paint|"
            r"vapou?r|\bvci\b|galvani|coupled|concrete|mortar|conversion|anodi[sz]")


def dataset():
    d = pd.read_parquet(mc.AUDIT / "corrected" / "v2_0" / "excorr_v2_0.parquet")
    return d[d.source_block.isin(BLOCKS)].copy()


def stem_of(doi):
    """The stem of the paper's file in the cache (the DOI's case is not uniform in the dataset)."""
    s = re.sub(r"[/:]", "_", doi)
    for c in (s, s.lower()):
        if any((mc.PAPERS / f"{c}{e}").exists() for e in (".pdf", ".txt", ".html")):
            return c
    return None


def fmt(x):
    if x is None or (isinstance(x, float) and x != x) or str(x).strip() in ("", "nan", "None"):
        return "-"
    return (f"{x:g}" if isinstance(x, float) else str(x)).replace("|", "/").replace("\n", " ")


def prep():
    for sub in ("briefs", "out", "packs", "frozen"):
        (WORK / sub).mkdir(parents=True, exist_ok=True)
    d = dataset()
    s = pd.read_csv(SCREEN, keep_default_na=False)
    cand = set(s.DOI[s.candidate != ""])
    low = d[["locator", "substrate_as_reported", "Alloy", "other_condition"]].fillna("").astype(str).agg(" | ".join, axis=1)
    rowhit = d[low.str.lower().str.contains(ROWWORDS) & (d.DOI.fillna("") != "")]
    cand |= set(rowhit.DOI)
    rows, big, nofile = [], [], []
    seen = set()
    for doi in sorted(cand, key=str.lower):
        if doi.lower() in seen:      # the same paper under a DOI of another case: one brief, one file
            continue
        seen.add(doi.lower())
        g = d[d.DOI.str.lower() == doi.lower()]
        stem = stem_of(doi)
        if stem is None:
            nofile.append((doi, len(g)))
            continue
        if len(g) > MAX_ROWS:
            big.append((doi, len(g)))
            continue
        slug = re.sub(r"[/:]", "_", doi)
        sc = s[s.DOI == doi]
        why = sc.candidate.iloc[0] if len(sc) and sc.candidate.iloc[0] else "a row names a coating, a film or a couple"
        L = [f"# {slug}", "", f"DOI {doi}; blocks: {', '.join(sorted(set(g.source_block)))}; {len(g)} rows", "",
             "## File", ""]
        for e in (".pdf", ".txt", ".html"):
            if (mc.PAPERS / f"{stem}{e}").exists():
                L.append(f"- `{(mc.PAPERS / (stem + e)).as_posix()}` (for `find` and `page` use the slug `{stem}`)")
        L += ["", f"Why this paper is looked at: {why}", "", "## Rows of the dataset", ""]
        same = [c for c in SHOW if g[c].astype(str).nunique() == 1 and len(g) > 1]
        if same:
            L += ["The same for every row: " + "; ".join(f"{c} = {fmt(g[c].iloc[0])}" for c in same
                                                         if fmt(g[c].iloc[0]) != "-"), ""]
        cols = [c for c in SHOW if c not in same]
        L += ["| sample_id | " + " | ".join(cols) + " |", "|" + "---|" * (len(cols) + 1)]
        for _, r in g.iterrows():
            L.append(f"| {r.sample_id} | " + " | ".join(fmt(r[c])[:140] for c in cols) + " |")
        (WORK / "briefs" / f"{slug}.md").write_text("\n".join(L) + "\n", encoding="utf-8")
        (WORK / "frozen" / f"{slug}.json").write_text(json.dumps(
            {"slug": slug, "doi": doi, "sample_ids": [str(x) for x in g.sample_id],
             "sample_doi": {str(i): x for i, x in zip(g.sample_id, g.DOI)}}), encoding="utf-8")
        rows.append(dict(slug=slug, doi=doi, rows=len(g), blocks=";".join(sorted(set(g.source_block))), why=why))
    pd.DataFrame(rows).to_csv(WORK / "papers.csv", index=False, encoding="utf-8")
    print(f"{len(rows)} papers, {sum(r['rows'] for r in rows)} rows")
    print("too many rows for an agent:", big)
    print("no file:", nofile)


def pack(maxn=6):
    p = pd.read_csv(WORK / "papers.csv")
    done = {s for f in (WORK / "packs").glob("r*.txt") for s in f.read_text(encoding="utf-8").split()}
    todo = [s for s in p.slug if s not in done]
    n = len(list((WORK / "packs").glob("r*.txt")))
    for i in range(0, len(todo), maxn):
        n += 1
        (WORK / "packs" / f"r{n:02d}.txt").write_text("\n".join(todo[i:i + maxn]) + "\n", encoding="utf-8")
        print(f"r{n:02d}: {len(todo[i:i + maxn])} papers")


def prompt(pk):
    print(f"""Classify rows of the dataset ExCorr 2.0 for its new columns application, substrate_kind and coating
(coating pass, rows pack {pk}).

RECHECK = {mc.HERE.as_posix()}
ROWS = {WORK.as_posix()}

Read RECHECK/mendeley/COATING_PROTOCOL.md in full; the section "Rows that are in the dataset" is your task. Your
papers are listed in ROWS/packs/{pk}.txt, one slug per line. For each paper, in that order: read
ROWS/briefs/<slug>.md, read the parts of the paper that show how the compound is applied and what the specimen is,
write ROWS/out/<slug>.json, and run `python -I -X utf8 RECHECK/tools/md_coating_rows.py validate <slug>`; fix what
it reports before the next paper. Skip papers whose out file already validates.

Reply with one line per paper: slug, the default class, how many rows differ from it and how, and any doubt. Then
list anything you could not settle.""")


def validate(slug, quiet=False):
    fz = json.loads((WORK / "frozen" / f"{slug}.json").read_text(encoding="utf-8"))
    f = WORK / "out" / f"{slug}.json"
    try:
        o = json.loads(f.read_text(encoding="utf-8")) if f.exists() else None
    except json.JSONDecodeError as e:
        o = f"not valid JSON: {e}"
    if not isinstance(o, dict):
        if not quiet:
            print(f"{slug}: {o or 'no out file'}")
        return [o or "no out file"]
    probs = [f"missing key {k!r}" for k in ("slug", "subject", "default", "rows", "doubts", "summary") if k not in o]
    if not probs:
        if str(o["slug"]).lower() != slug.lower():
            probs.append(f"slug is {o['slug']!r}")
        if not str(o["subject"]).strip():
            probs.append("subject is empty")

        def cls(c, where):
            if not isinstance(c, dict):
                probs.append(f"{where}: not an object")
                return
            a, k = c.get("application"), c.get("substrate_kind")
            if a not in mc.APPS:
                probs.append(f"{where}: application {a!r} not one of {sorted(mc.APPS)}")
            if k not in mc.KINDS:
                probs.append(f"{where}: substrate_kind {k!r} not one of {sorted(mc.KINDS)}")
            if (a in {"pre_formed_film", "in_coating", "in_matrix"} or k in {"coated_metal", "embedded"}) \
                    and not str(c.get("coating") or "").strip():
                probs.append(f"{where}: coating is empty")
            if a in mc.APPS - {"in_solution"} and not str(c.get("dose") or "").strip():
                probs.append(f"{where}: dose is empty")
            if not str(c.get("evidence") or c.get("reason") or "").strip():
                probs.append(f"{where}: evidence (default) or reason (row) is empty")

        cls(o["default"], "default")
        ids = set(fz["sample_ids"])
        if not isinstance(o["rows"], list):
            probs.append("rows must be a list")
        else:
            for r in o["rows"]:
                w = f"row {r.get('sample_id') if isinstance(r, dict) else r}"
                if not isinstance(r, dict) or str(r.get("sample_id")) not in ids:
                    probs.append(f"{w}: not a sample_id of the brief")
                    continue
                cls(r, w)
        if not isinstance(o["doubts"], list):
            probs.append("doubts must be a list (may be empty)")
        if not str(o["summary"]).strip():
            probs.append("summary is empty")
    if not quiet:
        n = len(o.get("rows", [])) if isinstance(o.get("rows"), list) else "?"
        print(f"{slug}: " + ("ok" if not probs else f"{len(probs)} problem(s)")
              + f" | {len(fz['sample_ids'])} rows of the brief, {n} differ from the default")
        for p in probs[:30]:
            print("  - " + p)
    return probs


def status():
    for f in sorted((WORK / "packs").glob("r*.txt")):
        slugs = f.read_text(encoding="utf-8").split()
        print(f"{f.stem}: {sum(not validate(s, quiet=True) for s in slugs)}/{len(slugs)} valid")


def merge():
    p = pd.read_csv(WORK / "papers.csv")
    out, doubts = [], []
    for slug in p.slug:
        if validate(slug, quiet=True):
            print("not answered or not valid:", slug, validate(slug, quiet=True)[:3])
            continue
        fz = json.loads((WORK / "frozen" / f"{slug}.json").read_text(encoding="utf-8"))
        o = json.loads((WORK / "out" / f"{slug}.json").read_text(encoding="utf-8"))
        R = {str(r["sample_id"]): r for r in o["rows"]}
        for sid in fz["sample_ids"]:
            c = R.get(sid, o["default"])
            out.append(dict(sample_id=sid, DOI=fz.get("sample_doi", {}).get(sid, fz["doi"]),
                            application=c["application"],
                            substrate_kind=c["substrate_kind"], coating=c.get("coating") or "",
                            dose=c.get("dose") or "", basis=c.get("reason") or c.get("evidence") or "",
                            from_default=sid not in R))
        for x in o["doubts"]:
            doubts.append(dict(slug=slug, DOI=fz["doi"], doubt=x if isinstance(x, str) else json.dumps(x)))
    out = pd.DataFrame(out)
    out.to_csv(mc.RES / "rows_classes.csv", index=False, encoding="utf-8")
    pd.DataFrame(doubts, columns=["slug", "DOI", "doubt"]).to_csv(mc.RES / "rows_doubts.csv", index=False,
                                                                  encoding="utf-8")
    print(len(out), "rows of", out.DOI.nunique(), "papers;", len(doubts), "doubts")
    print(out.groupby(["application", "substrate_kind"]).agg(rows=("sample_id", "size"), papers=("DOI", "nunique"))
          .to_string())


if __name__ == "__main__":
    a = sys.argv[1:]
    cmd = a[0] if a else ""
    if cmd == "prep":
        prep()
    elif cmd == "pack":
        pack(mc.opt(a, "--max", 6))
    elif cmd == "prompt":
        prompt(a[1])
    elif cmd == "validate":
        sys.exit(1 if [s for s in a[1:] if validate(s)] else 0)
    elif cmd == "status":
        status()
    elif cmd == "merge":
        merge()
    else:
        print(__doc__)

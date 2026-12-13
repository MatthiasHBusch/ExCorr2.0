"""Galvanised steel and tinplate: is the tested surface the intact metal layer?

Rule: galvanised steel stands in the database as zinc, provided the test conditions refer to an intact
galvanised surface and not (also) to a damaged one. Agents (Claude Sonnet 5.5) read the papers and say per row
whether the surface is intact; intact rows become `substrate_kind = bare_metal` (the base material is the metal of
the layer already), the others stay `coated_metal`. Tinplate is treated the same way by analogy.

    python -I -X utf8 tools/coating_galvanised.py prep      briefs in cache/coating_pass/galv/
    python -I -X utf8 tools/coating_galvanised.py validate <slug> [...]
    python -I -X utf8 tools/coating_galvanised.py merge     mendeley/coating/galvanised_surface.csv
"""
import json
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import md_coating as mc  # noqa: E402

WORK = mc.WORK / "galv"
PAT = (r"galvani[sz]ed|galvanneal|electro-?galvan|hot[- ]dip(ped)? (zn|5%al|55%al)|zn-mg coated|zinc[- ]coated|"
       r"zn-2mg|tin ?plate|tin coated")
SURF = {"intact", "damaged", "unclear"}


def rows():
    d = pd.read_parquet(mc.AUDIT / "corrected" / "v2_0" / "excorr_v2_0.parquet")
    sub = (d.substrate_as_reported.fillna("") + " | " + d.Alloy.fillna("")).str.lower()
    d = d[sub.str.contains(PAT) & (d.DOI.fillna("") != "")]
    d = d.assign(src="dataset")
    cv = pd.read_csv(mc.RES / "final_values.csv", dtype=str, keep_default_na=False)
    cv = cv[(cv.substrate.str.lower() + " " + cv.coating.str.lower()).str.contains(PAT)]
    k = pd.DataFrame({"sample_id": cv.slug + "#" + cv.id, "DOI": cv.DOI, "substrate_as_reported": cv.substrate,
                      "other_condition": cv.other_condition + " | coating: " + cv.coating, "locator": cv["where"],
                      "IUPAC": cv.compound_name, "IE": cv.ie_percent, "src": "coating pass"})
    return pd.concat([d[["sample_id", "DOI", "substrate_as_reported", "other_condition", "locator", "IUPAC", "IE",
                         "src"]], k], ignore_index=True)


def stem_of(doi):
    s = re.sub(r"[/:]", "_", doi)
    for c in (s, s.lower()):
        if any((mc.PAPERS / f"{c}{e}").exists() for e in (".pdf", ".txt", ".html")) or (mc.MD / "xml").exists():
            return c
    return s.lower()


def prep():
    for sub in ("briefs", "out", "frozen", "xml"):
        (WORK / sub).mkdir(parents=True, exist_ok=True)
    import zipfile
    z = zipfile.ZipFile(mc.XMLZIP)
    names = {n.split("/")[-1][:-4]: n for n in z.namelist() if n.endswith(".txt")}
    r = rows()
    out = []
    for doi, g in r.groupby("DOI"):
        slug = re.sub(r"[/:]", "_", doi).lower()
        files = []
        if slug in names:
            f = WORK / "xml" / f"{slug}.txt"
            f.write_bytes(z.read(names[slug]))
            files.append(f"XML text: `{f.as_posix()}`")
        for c in (slug, re.sub(r"[/:]", "_", doi)):
            for e in (".pdf", ".txt", ".html"):
                p = mc.PAPERS / f"{c}{e}"
                if p.exists() and f"`{p.as_posix()}`" not in " ".join(files):
                    files.append(f"`{p.as_posix()}`")
        L = [f"# {slug}", "", f"DOI {doi}; {len(g)} rows", "", "## Files", ""] + [f"- {x}" for x in files] + \
            ["", "## Rows", "", "| sample_id | compound | substrate | other_condition | locator | IE |", "|---|---|---|---|---|---|"]
        for x in g.itertuples():
            L.append(f"| {x.sample_id} | {str(x.IUPAC)[:40]} | {x.substrate_as_reported} | "
                     f"{str(x.other_condition or '')[:160].replace('|', '/')} | {str(x.locator)[:80].replace('|', '/')} | {x.IE} |")
        (WORK / "briefs" / f"{slug}.md").write_text("\n".join(L) + "\n", encoding="utf-8")
        (WORK / "frozen" / f"{slug}.json").write_text(json.dumps({"slug": slug, "doi": doi,
                                                                  "sample_ids": [str(s) for s in g.sample_id]}),
                                                      encoding="utf-8")
        out.append(dict(slug=slug, doi=doi, rows=len(g), files=len(files)))
    p = pd.DataFrame(out)
    p.to_csv(WORK / "papers.csv", index=False, encoding="utf-8")
    print(p.to_string())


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
    probs = [f"missing key {k!r}" for k in ("slug", "layer", "default", "evidence", "rows", "summary") if k not in o]
    if not probs:
        if o["default"] not in SURF:
            probs.append(f"default must be one of {sorted(SURF)}")
        if not str(o["evidence"]).strip() or not str(o["layer"]).strip():
            probs.append("layer and evidence must not be empty")
        ids = set(fz["sample_ids"])
        for r in o["rows"] if isinstance(o["rows"], list) else [None]:
            if not isinstance(r, dict) or str(r.get("sample_id")) not in ids:
                probs.append(f"row {r}: not a sample_id of the brief")
            elif r.get("surface") not in SURF or not str(r.get("reason") or "").strip():
                probs.append(f"row {r.get('sample_id')}: surface from {sorted(SURF)} and a reason are required")
    if not quiet:
        print(f"{slug}: " + ("ok" if not probs else "; ".join(probs[:8])))
    return probs


def merge():
    out = []
    for slug in pd.read_csv(WORK / "papers.csv").slug:
        if validate(slug, quiet=True):
            print("not answered or not valid:", slug)
            continue
        fz = json.loads((WORK / "frozen" / f"{slug}.json").read_text(encoding="utf-8"))
        o = json.loads((WORK / "out" / f"{slug}.json").read_text(encoding="utf-8"))
        R = {str(r["sample_id"]): r for r in o["rows"]}
        for sid in fz["sample_ids"]:
            r = R.get(sid)
            out.append(dict(sample_id=sid, DOI=fz["doi"], surface=r["surface"] if r else o["default"],
                            layer=o["layer"], basis=(r["reason"] if r else o["evidence"])))
    out = pd.DataFrame(out)
    out.to_csv(mc.RES / "galvanised_surface.csv", index=False, encoding="utf-8")
    print(out.groupby(["DOI", "surface"]).size().to_string())
    print(out.surface.value_counts().to_dict())


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["prep"]:
        prep()
    elif a[:1] == ["validate"]:
        sys.exit(1 if [s for s in a[1:] if validate(s)] else 0)
    elif a[:1] == ["merge"]:
        merge()
    else:
        print(__doc__)

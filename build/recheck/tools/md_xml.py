"""Elsevier full-text XML (TDM API, cache/elsevier/<slug>.xml) -> text and exact table grids.

    python -I -X utf8 tools/md_xml.py parse [<slug> ...]      (all cached XML if no slug is given)

For subscription papers the API serves XML, not PDF. Its tables are CALS tables (tgroup / colspec / row /
entry, spans as `morerows` and `namest`/`nameend`), so the cells can be read exactly instead of transcribed from
an image. Per paper this writes mendeley/xml/<slug>.json:
- `title`, `doi`;
- `tables`: label, caption, footnotes, `n_header`, and `grid` (rows x columns of cell strings; a spanned cell's
  text is repeated in every cell it covers, and `spans` records [row, col, n_rows, n_cols] of each span);
- `checks`: the parser's own consistency checks (see `self_check`).
It also writes mendeley/xml/<slug>.txt: the paper's text (abstract, sections, figure and table captions, each
table rendered with row and column numbers) for the text-route extraction. The bibliography is left out.
Inline markup becomes plain text: sub- and superscripts as _x / ^x, MathML linearised, the minus sign kept.
"""
import json
import re
import sys
from pathlib import Path

from lxml import etree

HERE = Path(__file__).resolve().parent.parent
XML = HERE.parent / "cache" / "elsevier"
OUT = HERE / "mendeley" / "xml"
NUM = re.compile(r"[-−–]?\d+(?:[.,]\d+)?")


def local(tag):
    return tag.rsplit("}", 1)[-1] if isinstance(tag, str) else ""


def linear(e):
    """A formula (Elsevier math or MathML) as one line: fractions as (a)/(b), sub- and superscripts as _x / ^x."""
    t = local(e.tag)
    kids = [c for c in e]
    if t in ("fr", "mfrac") and len(kids) >= 2:
        s = f"({linear(kids[0])})/({linear(kids[1])})"
    elif t == "inf":
        s = "_" + (e.text or "") + "".join(linear(c) for c in kids)
    elif t == "sup":
        s = "^" + (e.text or "") + "".join(linear(c) for c in kids)
    elif t in ("msub", "msup", "msubsup") and kids:
        mark = {"msub": ["", "_"], "msup": ["", "^"], "msubsup": ["", "_", "^"]}[t]
        s = "".join(m + linear(c) for m, c in zip(mark, kids))
    elif t == "label":
        s = ""
    else:
        s = (e.text or "") + "".join(linear(c) for c in kids)
    return re.sub(r"\s+", " ", s + (e.tail or "")).strip() if t != "label" else (e.tail or "").strip()


def text_of(el):
    """Plain text of an element with its inline markup flattened; display equations as [Eq. (n): ...]."""
    out = []

    def walk(e):
        t = local(e.tag)
        if t == "display":
            for f in e.iter():
                if local(f.tag) == "formula":
                    lab = next((text_of(c) for c in f if local(c.tag) == "label"), "")
                    out.append(f" [Eq. {lab}: {linear(f)}] ")
            out.append(e.tail or "")
            return
        if t in ("math",) or (t == "math" and e.prefix == "mml"):
            out.append(linear(e))
            out.append(e.tail or "")
            return
        if t in ("hsp", "vsp", "br"):
            out.append(" ")
        elif t in ("inf", "sub"):
            out.append("_" + "".join(text_of_children(e)))
            out.append(e.tail or "")
            return
        elif t in ("sup",):
            out.append("^" + "".join(text_of_children(e)))
            out.append(e.tail or "")
            return
        elif t in ("bib-reference", "bibliography", "table", "figure", "float-anchor"):
            out.append(e.tail or "")
            return
        out.append(e.text or "")
        for c in e:
            walk(c)
        out.append(e.tail or "")

    out.append(el.text or "")
    for c in el:
        walk(c)
    return re.sub(r"\s+", " ", "".join(out)).strip()


def text_of_children(e):
    parts = [e.text or ""]
    for c in e:
        parts.append(text_of(c) if local(c.tag) not in ("hsp",) else " ")
        parts.append(c.tail or "")
    return [re.sub(r"\s+", " ", "".join(parts)).strip()]


def cell_text(entry):
    s = [entry.text or ""]
    for c in entry:
        t = local(c.tag)
        if t in ("inf", "sub"):
            s.append("_" + text_of_children(c)[0])
        elif t == "sup":
            s.append("^" + text_of_children(c)[0])
        elif t in ("hsp", "vsp", "br"):
            s.append(" ")
        else:
            s.append(text_of(c) if len(c) or c.text else "")
        s.append(c.tail or "")
    return re.sub(r"\s+", " ", "".join(s)).strip()


def grid_of(tgroup):
    """CALS tgroup -> (grid, n_header, spans). Spanned cells repeat their text."""
    # `cols` is a count, but some files write a column name there ("col7"): take its digits
    ncols = int(re.sub(r"\D", "", str(tgroup.get("cols") or "")) or 0)
    names = {}
    for i, cs in enumerate(c for c in tgroup if local(c.tag) == "colspec"):
        cn = str(cs.get("colnum") or "")
        names[cs.get("colname") or f"col{i + 1}"] = (int(cn) if cn.isdigit() else i + 1) - 1
    spannames = {sp.get("spanname"): (sp.get("namest"), sp.get("nameend"))
                 for sp in tgroup if local(sp.tag) == "spanspec"}
    rows, n_header = [], 0
    for part in tgroup:
        if local(part.tag) not in ("thead", "tbody"):
            continue
        for r in part:
            if local(r.tag) == "row":
                rows.append(r)
                if local(part.tag) == "thead":
                    n_header += 1
    grid = [[None] * ncols for _ in rows]
    spans = []
    for ri, r in enumerate(rows):
        ci = 0
        own = set()  # cells this row's own entries filled (not a span from a row above)
        for e in (x for x in r if local(x.tag) == "entry"):
            st, en = e.get("namest"), e.get("nameend")
            if e.get("spanname") in spannames:
                st, en = spannames[e.get("spanname")]
            if st and en and st in names and en in names:
                c0, c1 = names[st], names[en]
            elif e.get("colname") in names and names[e.get("colname")] not in own:
                c0 = c1 = names[e.get("colname")]
            else:
                # no column name, or one this row already used (a publisher error seen in the XML): next free cell
                ci = max([ci] + [c + 1 for c in own])
                while ci < ncols and grid[ri][ci] is not None:
                    ci += 1
                c0 = c1 = ci
            nrows = int(e.get("morerows") or 0) + 1
            txt = cell_text(e)
            if c1 >= ncols or ri + nrows > len(rows):
                ncols = max(ncols, c1 + 1)
                for g in grid:
                    g.extend([None] * (ncols - len(g)))
            for rr in range(ri, min(ri + nrows, len(rows))):
                for cc in range(c0, c1 + 1):
                    grid[rr][cc] = txt
            if nrows > 1 or c1 > c0:
                spans.append([ri, c0, nrows, c1 - c0 + 1])
            own.update(range(c0, c1 + 1))
            ci = c1 + 1
    return [[c if c is not None else "" for c in g] for g in grid], n_header, spans


def self_check(table_el, grid):
    """Every number printed in the XML table appears in the grid (widths: checked per tgroup by the caller)."""
    raw = [cell_text(e) for e in table_el.iter() if local(e.tag) == "entry"]
    want = [n for t in raw for n in NUM.findall(t)]
    have = [n for row in grid for c in row for n in NUM.findall(c)]
    missing = [n for n in set(want) if n not in set(have)]
    return {"entries": len(raw), "numbers": len(want), "numbers_missing": missing,
            "widths": sorted({len(r) for r in grid})}


def render(t):
    """A table as text for a model: caption, then one line per row with row and column numbers."""
    lines = [f"{t['label']}: {t['caption']}"]
    ncols = max((len(r) for r in t["grid"]), default=0)
    lines.append("columns: " + " | ".join(f"c{j}" for j in range(ncols)))
    for i, row in enumerate(t["grid"]):
        tag = "h" if i < t["n_header"] else "r"
        lines.append(f"{tag}{i}: " + " | ".join(row))  # an empty cell stays empty
    for fn in t["footnotes"]:
        lines.append("footnote: " + fn)
    return "\n".join(lines)


def table_xml(slug, label):
    """The raw XML of one table (namespace declarations dropped), for the model to check the grid against."""
    root = etree.parse(str(XML / f"{slug}.xml"), etree.XMLParser(recover=True, huge_tree=True)).getroot()
    for tb in (e for e in root.iter() if local(e.tag) == "table" and e.prefix == "ce"):
        lab = next((text_of(c) for c in tb if local(c.tag) == "label"), "")
        if re.sub(r"(?i)^\s*(table|tab\.)\s*", "", lab).strip().upper() == str(label).upper():
            s = etree.tostring(tb, encoding="unicode")
            s = re.sub(r'\s+xmlns(:\w+)?="[^"]*"', "", s)
            return re.sub(r"[ \t]*\n\s*", "\n", s)
    return None


def load(slug):
    p = OUT / f"{slug}.json"
    return json.loads(p.read_text(encoding="utf-8")) if p.exists() else None


def parse(slug):
    p = XML / f"{slug}.xml"
    root = etree.parse(str(p), etree.XMLParser(recover=True, huge_tree=True)).getroot()
    title = next((text_of(e) for e in root.iter() if local(e.tag) == "title" and e.prefix == "dc"), "")
    doi = next((e.text for e in root.iter() if local(e.tag) == "doi" and e.text), "")
    tables = []
    for tb in (e for e in root.iter() if local(e.tag) == "table" and e.prefix == "ce"):
        label = next((text_of(c) for c in tb if local(c.tag) == "label"), "")
        caption = next((text_of(c) for c in tb if local(c.tag) == "caption"), "")
        foot = [text_of(c) for c in tb.iter() if local(c.tag) in ("table-footnote", "legend")]
        tgs = [c for c in tb.iter() if local(c.tag) == "tgroup"]
        grid, n_header, spans, bad_width = [], 0, [], False
        for tg in tgs:
            g, nh, sp = grid_of(tg)
            spans += [[r + len(grid), c, a, b] for r, c, a, b in sp]
            n_header = n_header or nh
            bad_width |= len({len(r) for r in g}) > 1  # widths may differ between tgroups, not within one
            grid += g
        t = {"label": label, "caption": caption, "footnotes": foot, "n_header": n_header, "grid": grid,
             "spans": spans, "has_grid": bool(tgs)}
        t["checks"] = dict(self_check(tb, grid), width_mismatch=bad_width) if tgs else {"image_only": True}
        tables.append(t)
    # running text: abstract, sections (titles and paragraphs), figure captions; no bibliography
    parts = [f"Title: {title}", f"DOI: {doi}"]
    for e in root.iter():
        t = local(e.tag)
        if t == "abstract":
            parts.append("Abstract: " + text_of(e))
        elif t == "section-title":
            parts.append("\n## " + text_of(e))
        elif t == "para" and not any(local(a.tag) in ("abstract", "bibliography", "table-footnote", "legend")
                                     for a in e.iterancestors()):
            parts.append(text_of(e))
        elif t == "figure" and e.prefix == "ce":
            lab = next((text_of(c) for c in e if local(c.tag) == "label"), "")
            cap = next((text_of(c) for c in e if local(c.tag) == "caption"), "")
            parts.append(f"[{lab}: {cap}]")
    parts += ["\n" + render(t) for t in tables if t["has_grid"]]
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / f"{slug}.json").write_text(json.dumps({"slug": slug, "doi": doi, "title": title, "tables": tables},
                                                 ensure_ascii=False, indent=1), encoding="utf-8")
    (OUT / f"{slug}.txt").write_text("\n".join(parts), encoding="utf-8")
    return tables


def main(slugs):
    slugs = slugs or sorted(p.stem for p in XML.glob("*.xml"))
    n_t = n_bad = 0
    bad = []
    for s in slugs:
        try:
            tabs = parse(s)
        except Exception as e:  # a broken file is reported, not fatal
            bad.append((s, repr(e)[:120]))
            continue
        for t in tabs:
            n_t += 1
            c = t["checks"]
            if c.get("numbers_missing") or c.get("width_mismatch"):
                n_bad += 1
                bad.append((s, t["label"], c.get("numbers_missing", [])[:5], c.get("widths")))
    print(f"{len(slugs)} papers, {n_t} tables; parser checks failed on {n_bad}")
    for b in bad[:20]:
        print("  ", b)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "parse":
        main(a[1:])
    else:
        sys.exit(__doc__)

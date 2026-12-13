"""Text-layer number check: is an extracted value printed in the paper?

    python -I -X utf8 tools/md_numcheck.py <run> [<run> ...]      (checks every extracted IE of the runs)

For a born-digital PDF the text layer holds the exact characters, so a correctly read efficiency must appear
there as a number (92.5 as "92.5", "92,5" or "92.50"). The check looks first in the region of the table the
locator names (from its caption to the next caption, on the page where the caption is), else on the whole
paper. Results per value: `table` (found in the named table), `paper` (found elsewhere in the paper only),
`missing` (not printed anywhere: misread, computed or invented), `n/a` (scan without text layer, or a value read
from a figure). Writes mendeley/runs/<run>/numcheck.csv and prints the counts.
"""
import functools
import json
import re
import sys
from pathlib import Path

import fitz
import pandas as pd

HERE = Path(__file__).resolve().parent.parent
PAPERS = HERE.parent / "cache" / "papers"
NUM = re.compile(r"(?<![\d.,])[-−–]?\d+(?:[.,]\d+)?")
CAPTION = re.compile(r"^\s*(Tabelle|Table|Tab\.|TABLE|Fig\.|Figure|FIGURE|Bild|Abb\.)\s*([IVX]+|\d+)", re.M)


def to_floats(text):
    out = set()
    for t in NUM.findall(text):
        t = t.replace("−", "-").replace("–", "-").replace(",", ".")
        try:
            out.add(round(float(t), 3))
        except ValueError:
            pass
    return out


@functools.lru_cache(maxsize=64)
def paper_text(slug):
    """(numbers of the whole paper, {table label: numbers of its region}) or None for scans / non-PDFs."""
    p = PAPERS / f"{slug}.pdf"
    if not p.exists():
        # Elsevier XML (tools/md_xml.py): the text and the exact table grids
        x = HERE / "mendeley" / "xml" / f"{slug}.json"
        if not x.exists():
            return None
        j = json.loads(x.read_text(encoding="utf-8"))
        txt = (HERE / "mendeley" / "xml" / f"{slug}.txt").read_text(encoding="utf-8")
        tables = {}
        for t in j["tables"]:
            m = re.search(r"([IVX]+|\d+)\s*$", t["label"] or "")
            if m:
                tables.setdefault(m.group(1).upper(), set()).update(
                    to_floats(" ".join(c for row in t["grid"] for c in row).replace("−", "-")))
        return to_floats(txt), tables
    doc = fitz.open(p)
    if sum(len(pg.get_text()) for pg in doc) < 1500 * max(1, doc.page_count // 2):
        return None
    allnums, tables = set(), {}
    for pg in doc:
        allnums |= to_floats(pg.get_text())
        blocks = sorted(pg.get_text("blocks"), key=lambda b: (b[1], b[0]))
        caps = [(b[1], m.group(1).lower().startswith("t"), m.group(2)) for b in blocks
                for m in [CAPTION.match(b[4])] if m]
        for i, (y, is_table, label) in enumerate(caps):
            if not is_table:
                continue
            y_end = next((c[0] for c in caps[i + 1:] if c[0] > y + 5), pg.rect.y1)
            clip = fitz.Rect(pg.rect.x0, y - 2, pg.rect.x1, y_end)
            tables.setdefault(label.upper(), set()).update(to_floats(pg.get_text("text", clip=clip)))
    return allnums, tables


def table_of(locator):
    m = re.search(r"\b(?:Tabelle|Table|Tab\.)\s*([IVX]+|\d+)", str(locator or ""), re.I)
    return m.group(1).upper() if m else None


def check(slug, value, locator=None, source=None):
    if source == "figure":
        return "n/a"
    pt = paper_text(slug)
    if pt is None or value is None:
        return "n/a"
    allnums, tables = pt
    v = round(float(value), 3)
    cands = {v, round(v, 2), round(v, 1)}
    t = table_of(locator)
    if t and t in tables and cands & tables[t]:
        return "table"
    if cands & allnums:
        return "paper"
    # some fonts store the minus sign as a control character: the digits are printed, the sign is not verifiable
    if v < 0:
        a = {abs(c) for c in cands}
        if t and t in tables and a & tables[t]:
            return "table_abs"
        if a & allnums:
            return "paper_abs"
    # a table region with (almost) no numbers in the text layer is an image: nothing to check against
    if t and t in tables and len(tables[t]) < 5:
        return "n/a"
    return "missing"


def main(runs):
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from md_compare import model_rows
    for run in runs:
        rd = HERE / "mendeley" / "runs" / run
        out = []
        for f in sorted((rd / "results").glob("*.json")):
            rows, _ = model_rows(rd, f.stem)
            for i, m in enumerate(rows or []):
                out.append({"slug": f.stem, "row": i, "ie": m.get("ie_percent"), "locator": m.get("locator"),
                            "source": m.get("value_source"),
                            "check": check(f.stem, m.get("ie_percent"), m.get("locator"), m.get("value_source"))})
        d = pd.DataFrame(out)
        d.to_csv(rd / "numcheck.csv", index=False, encoding="utf-8")
        print(f"== {run}: {len(d)} values; {d.check.value_counts().to_dict()}")
        miss = d[d.check == "missing"]
        if len(miss):
            print("   missing by paper:", miss.slug.value_counts().head(8).to_dict())


if __name__ == "__main__":
    main(sys.argv[1:])

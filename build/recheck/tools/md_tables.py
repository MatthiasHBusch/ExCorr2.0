"""Transcription of the large tables of over-limit papers (more than 20 efficiency values; prompt v3 overview).

    python -I -X utf8 tools/md_tables.py list <run1> <run2> <run3> [--out todo.csv]
    python -I -X utf8 tools/md_tables.py run <todo.csv> [--model anthropic/claude-haiku-5.5] [--reps 2] [--workers 4]
    python -I -X utf8 tools/md_tables.py check [<todo.csv>]
    python -I -X utf8 tools/md_tables.py context <todo.csv> [--reps 2]
    python -I -X utf8 tools/md_tables.py apply          (the reviewer's decisions -> reviewed.csv)
    python -I -X utf8 tools/md_tables.py score [checked.csv | reviewed.csv]   (against the verified v1_2 rows)

`list` writes mendeley/tables/todo.csv: per over-limit paper the tables its overviews name (the run that names
the most sources), with their value counts; figures and text are left out (precision first).
`run` transcribes each table `--reps` times independently: the table region (from its caption to the next caption
on the page, plus a "continued" part on the next page) is rendered at 288 dpi, cut into strips if tall, and sent
with the region's text-layer words; the model returns every efficiency of the table with the row and column that
define it, the blank rows, and the measured quantity it is computed from (corrosion rate, icorr, Rct, ...).
`score` matches each verified v1_2 row whose locator names the table to a transcribed value (IE, concentration,
temperature, method family) and counts found / missing / contradicting values; durations are reported apart (v1_2
holds immersion times a table does not print). Writes mendeley/tables/score.csv.
`check` compares the transcriptions value by value, looks every IE up in the text layer of the table region
(tools/md_numcheck.py) and recomputes the IE from the measured quantity and the blank where the table prints both.
A value passes when both transcriptions agree, the number is printed in the table and the context answers agree
on the table and the compound; everything else goes to the review (mendeley/tables/disputes.json, decided by
tools/md_review.py run all --dir tables). An arithmetic failure is kept as a flag (`arith` false): in the test all
46 were the paper's own inconsistency or an IE computed from another quantity, none a misreading. Writes
mendeley/tables/checked.csv.
"""
import base64
import json
import re
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import fitz
import pandas as pd
import requests

sys.path.insert(0, str(Path(__file__).resolve().parent))
from md_compare import HERE, celsius, conc, conc_exponent, num  # noqa: E402
from md_extract import API, EFFORT, MAX_OUT, METHODS, NUM, PAPERS, STR, api_key, fitz_locked, post  # noqa: E402
from md_numcheck import paper_text, to_floats  # noqa: E402

TB = HERE / "mendeley" / "tables"
CAP = re.compile(r"^\s*(Tabelle|Table|Tab\.|TABLE|Fig\.|Figure|FIGURE|Bild|Abb\.)\s*([IVX]+|\d+)", re.M)
ZOOM = 4.0  # 288 dpi
STRIP = 1400  # px per image strip (the model downsamples above ~1568 px)

ENTRY = {"type": "object", "additionalProperties": False, "properties": {
    "row_label": {"type": "string"}, "col_label": {"type": "string"}, "compound": {"type": "string"},
    "is_blank": {"type": "boolean"}, "conc_value": NUM, "conc_unit": STR, "temperature_C": NUM, "duration_h": NUM,
    "method": {"type": "string", "enum": METHODS}, "other_condition": STR, "ie_percent": NUM,
    "basis_name": STR, "basis_value": NUM}}
ENTRY["required"] = list(ENTRY["properties"])
SCHEMA = {"type": "object", "additionalProperties": False, "properties": {
    "table_found": {"type": "boolean"}, "n_values": {"type": "integer"}, "notes": {"type": "string"},
    "entries": {"type": "array", "items": ENTRY}}, "required": ["table_found", "n_values", "notes", "entries"]}
PROMPT = """You transcribe one table of a corrosion-inhibition paper into JSON, exactly as printed. The images are
the table (cut into strips from top to bottom if it is tall; the first strip holds the header); the text below
them is the text layer of the same region (exact characters, but the layout may be scrambled). Use the images for
the structure and the text layer to confirm each number.

Give one entry per inhibition-efficiency value in the table (IE, %, eta, P%, Z%; theta x 100 only if theta is the
efficiency the table reports), with `row_label` and `col_label` as printed and the conditions that row and column
(or the caption) define: compound, concentration (value + unit as printed, a scale factor in the header such as
"C x 10^4 / M" applied), temperature in C (298 K -> 25), duration in h, method. The concentration is the
inhibitor's only: a varied concentration of the corrosive medium (chloride, acid) goes in `other_condition`, and
the inhibitor's concentration stays empty unless the table or caption prints it. A second additive tested
together with the inhibitor (a synergist such as KI, a surfactant, another inhibitor) is part of the compound:
write it "A + B". Also give one entry with `is_blank` true and `ie_percent` null for each blank / uninhibited
row, so the efficiency can be recomputed. In `basis_name` / `basis_value` give the measured quantity printed in the same row and condition that the IE is
computed from (e.g. "CR mg cm-2 h-1", "icorr uA cm-2", "Rct Ohm cm2", "weight loss mg"), else null. Do not skip
rows, do not merge rows, do not compute anything. `n_values`: how many efficiency values the table holds.
If the requested table is not in the images, set `table_found` false."""


XENTRY = {"type": "object", "additionalProperties": False, "properties": dict(
    ENTRY["properties"], ie_row={"type": ["integer", "null"]}, ie_col={"type": ["integer", "null"]})}
XENTRY["required"] = list(XENTRY["properties"])
XSCHEMA = {"type": "object", "additionalProperties": False, "properties": {
    "table_found": {"type": "boolean"}, "grid_ok": {"type": "boolean"},
    "grid_problems": {"type": "array", "items": {"type": "string"}}, "n_values": {"type": "integer"},
    "notes": {"type": "string"}, "entries": {"type": "array", "items": XENTRY}},
    "required": ["table_found", "grid_ok", "grid_problems", "n_values", "notes", "entries"]}
XPROMPT = """You check and interpret one table of a corrosion-inhibition paper. A script parsed the publisher's
XML of the table into the grid below (rows r0, r1, ... and columns c0, c1, ...; h marks header rows; a cell
spanning several rows or columns is repeated in each of them). The raw XML of the table follows the grid.

First check the grid against the XML: every cell in the right row and column, spans placed correctly, the
header rows right, nothing lost or garbled (sub- and superscripts are written _x and ^x; an empty XML entry is an
empty cell). Set `grid_ok` false and list each problem in `grid_problems` only if the grid differs from the XML;
a value that looks like a misprint in the paper itself goes in `notes`, not in `grid_problems`.

Then give one entry per inhibition-efficiency value in the table (IE, %, eta, P%, Z%; theta x 100 only if theta
is the efficiency the table reports), with `ie_row` / `ie_col` the grid cell that holds it (the numbers of the grid:
row "r3" -> 3, column "c3" -> 3; columns count from c0 at the left), `row_label` and
`col_label` as printed, and the conditions that row and column (or the caption) define: compound, concentration
(value + unit as printed, a scale factor in the header such as "C x 10^4 / M" applied), temperature in C
(298 K -> 25), duration in h, method. The concentration is the inhibitor's only: a varied concentration of the
corrosive medium (chloride, acid) goes in `other_condition`, and the inhibitor's concentration stays empty unless
the table or caption prints it. A second additive tested together with the inhibitor (a synergist such as KI, a
surfactant, another inhibitor) is part of the compound: write it "A + B". Also give one entry with `is_blank` true and `ie_percent` null for
each blank / uninhibited row, so the efficiency can be recomputed. In `basis_name` / `basis_value` give the
measured quantity printed in the same row and condition that the IE is computed from (e.g. "CR mg cm-2 h-1",
"icorr uA cm-2", "Rct Ohm cm2"), else null. Copy every number exactly from its cell; do not compute anything.
`n_values`: how many efficiency values the table holds. If the grid is not the requested table, set
`table_found` false."""


def regions(doc, label):
    """Clips of the table: from its caption to the next caption on that page, plus a continuation on the next page."""
    cands = []
    for pno, pg in enumerate(doc):
        blocks = sorted(pg.get_text("blocks"), key=lambda b: (b[1], b[0]))
        caps = [(b[1], m, b[4], b) for b in blocks for m in [CAP.match(b[4])] if m]
        for i, (y, m, txt, cb) in enumerate(caps):
            if m.group(1).lower().startswith("t") and m.group(2).upper() == label.upper():
                # a caption is followed by ".", ":" or a line break; "Table 3 shows ..." in running text is not
                caption_like = bool(re.match(r"[\s.:]*(\n|$|[A-Z(])", txt[m.end():m.end() + 3])) and len(txt) < 600
                y_end = next((c[0] for c in caps[i + 1:] if c[0] > y + 5), pg.rect.y1)
                # the table ends where running text starts in its own column: a long block with few digits
                # below the caption that overlaps the caption horizontally (two-column pages)
                prose = [b[1] for b in blocks if y + 20 < b[1] < y_end and len(b[4]) > 250
                         and sum(ch.isdigit() for ch in b[4]) < 0.08 * len(b[4]) and b[0] < cb[2] and b[2] > cb[0]]
                if prose:
                    y_end = min(prose)
                # some journals (Scientific Reports) print the caption below the table: when the region under the
                # caption holds (almost) no numbers but the space above it does, the table is above
                # (page header and footer lines, with journal numbers and DOIs, do not count)
                digits = lambda y0, y1: sum(ch.isdigit() for b in blocks if y0 <= b[1] < y1 and b is not cb
                                            and b[0] < cb[2] + 50 and b[2] > cb[0] - 50
                                            and pg.rect.y0 + 40 < b[1] and b[3] < pg.rect.y1 - 40 for ch in b[4])
                above = False
                if digits(y + 5, y_end) < 20:
                    prev = [b[3] for b in blocks if b[3] <= y and (CAP.match(b[4]) or (
                        len(b[4]) > 250 and sum(ch.isdigit() for ch in b[4]) < 0.08 * len(b[4])))]
                    y_top = max(prev) if prev else pg.rect.y0
                    if digits(y_top, y - 1) > max(40, 2 * digits(y + 5, y_end)):
                        y, y_end, above = y_top, cb[3] + 2, True
                # a table in one column of a two-column page: clip to that column unless a block of the region
                # crosses the middle (a full-width table)
                mid, x0, x1 = (pg.rect.x0 + pg.rect.x1) / 2, pg.rect.x0, pg.rect.x1
                crosses = any(b[0] < mid - 15 and b[2] > mid + 15 for b in blocks if y - 2 <= b[1] < y_end)
                if not crosses and cb[2] <= mid + 10:
                    x1 = mid + 5
                elif not crosses and cb[0] >= mid - 10:
                    x0 = mid - 5
                cands.append((not caption_like, pno, y, y_end, x0, x1, above))
    if not cands:
        return []
    _, pno, y, y_end, x0, x1, above = sorted(cands)[0]
    pg = doc[pno]
    out = [(pno, fitz.Rect(x0, y - 2, x1, y_end))]
    # a table running to the page foot continues at the top of the next page, up to its first caption
    if not above and y_end >= pg.rect.y1 - 1 and pno + 1 < len(doc):
        nxt = doc[pno + 1]
        ncap = [b[1] for b in sorted(nxt.get_text("blocks"), key=lambda b: (b[1], b[0])) if CAP.match(b[4])]
        first = ncap[0] if ncap else nxt.rect.y1
        if first > nxt.rect.y0 + 80:
            out.append((pno + 1, fitz.Rect(nxt.rect.x0, nxt.rect.y0, nxt.rect.x1, first)))
    return out


@fitz_locked
def region_numbers(slug, label):
    """The numbers in the text layer of the region the transcription read (caption above or below the table)."""
    p = PAPERS / f"{slug}.pdf"
    if not p.exists():
        return set()
    doc = fitz.open(p)
    return set().union(*[to_floats(doc[pno].get_text("text", clip=clip)) for pno, clip in regions(doc, label)] or [set()])


@fitz_locked
def images_and_text(slug, label):
    doc = fitz.open(PAPERS / f"{slug}.pdf")
    regs = regions(doc, label)
    imgs, texts = [], []
    for pno, clip in regs:
        pg = doc[pno]
        pix = pg.get_pixmap(matrix=fitz.Matrix(ZOOM, ZOOM), clip=clip)
        png = pix.tobytes("png")
        if pix.height > STRIP:
            # cut into strips with overlap; a tall table keeps its header in the first strip
            import io
            from PIL import Image
            im = Image.open(io.BytesIO(png))
            for top in range(0, pix.height, STRIP - 150):
                part = im.crop((0, top, pix.width, min(pix.height, top + STRIP)))
                buf = io.BytesIO()
                part.save(buf, format="PNG")
                imgs.append(buf.getvalue())
                if top + STRIP >= pix.height:
                    break
        else:
            imgs.append(png)
        words = sorted(pg.get_text("words", clip=clip), key=lambda w: (round(w[3]), w[0]))
        lines, cur, ly = [], [], None
        for w in words:
            if ly is not None and abs(w[3] - ly) > 3:
                lines.append(" ".join(cur))
                cur = []
            cur.append(w[4])
            ly = w[3]
        if cur:
            lines.append(" ".join(cur))
        texts.append(f"[page {pno + 1}]\n" + "\n".join(lines))
    return regs, imgs, "\n".join(texts)


def listing(runs, out="todo.csv"):
    rows = []
    dirs = [HERE / "mendeley" / "runs" / r for r in runs]
    slugs = sorted(set.intersection(*[{f.stem for f in (d / "results").glob("*.json")} for d in dirs]))
    for s in slugs:
        ovs = []
        for d in dirs:
            p = json.loads((d / "results" / f"{s}.json").read_text(encoding="utf-8")).get("parsed") or {}
            ovs.append(p.get("overview") or {})
        if not any(o.get("over_limit") for o in ovs):
            continue
        best = max(ovs, key=lambda o: len(o.get("sources") or []))
        for src in best.get("sources") or []:
            m = re.match(r"\s*(?:Tabelle|Table|Tab\.)\s*([IVX]+|\d+)", src["locator"], re.I)
            kind = "table" if m else ("figure" if re.match(r"\s*(Fig|Figure|Bild|Abb)", src["locator"], re.I) else "text")
            rows.append({"slug": s, "kind": kind, "label": m.group(1).upper() if m else "", "locator": src["locator"],
                         "n_values": src["n_values"], "counts_runs": "|".join(str(o.get("n_values")) for o in ovs)})
    t = pd.DataFrame(rows)
    TB.mkdir(parents=True, exist_ok=True)
    tt = t[t.kind == "table"].drop_duplicates(["slug", "label"])
    tt.to_csv(TB / out, index=False, encoding="utf-8")
    t.to_csv(TB / out.replace("todo", "sources_all"), index=False, encoding="utf-8")
    print(f"{t.slug.nunique()} over-limit papers; sources: {t.kind.value_counts().to_dict()}; "
          f"values by kind: {t.groupby('kind').n_values.sum().to_dict()}; tables to transcribe {len(tt)}")


def xml_table(slug, label):
    """(rendered grid, raw XML) of a table from the paper's parsed Elsevier XML (tools/md_xml.py), else None."""
    from md_xml import load, render, table_xml
    x = load(slug)
    t = next((t for t in (x or {}).get("tables", []) if t.get("has_grid")
              and table_norm(t["label"]) == str(label).upper()), None)
    if t is None:
        return None
    return render(t), table_xml(slug, label) or ""


def xml_cell_ok(slug, label, e):
    """True / False: the IE is the number in the grid cell the entry names; None without an XML grid."""
    from md_xml import NUM, load
    x = load(slug)
    t = next((t for t in (x or {}).get("tables", []) if table_norm(t["label"]) == str(label).upper()), None)
    r, c, ie = e.get("ie_row"), e.get("ie_col"), num(e.get("ie_percent"))
    if t is None or r is None or c is None:
        return None
    try:
        cell = t["grid"][r][c]
    except (IndexError, TypeError):
        return False
    vals = {round(abs(float(n.replace(",", ".").replace("−", "-").replace("–", "-"))), 4) for n in NUM.findall(cell)}
    return ie is not None and round(abs(ie), 4) in vals


def run(todo, model="anthropic/claude-haiku-5.5", reps=2, workers=4):
    t = pd.read_csv(todo, dtype=str, keep_default_na=False)
    (TB / "results").mkdir(parents=True, exist_ok=True)
    hdr = {"Authorization": f"Bearer {api_key()}", "Content-Type": "application/json"}
    jobs = [(r.slug, r.label, k) for r in t.itertuples() for k in range(1, reps + 1)]

    def one(job):
        s, label, k = job
        out_p = TB / "results" / f"{s}__T{label}__{k}.json"
        if out_p.exists():
            old = json.loads(out_p.read_text(encoding="utf-8"))
            if old.get("parsed") and old.get("effort", "medium") == EFFORT:
                return
        xt = xml_table(s, label)
        if xt is not None:
            # publisher XML: the cells are exact; the model checks the parse and says which cell holds what
            regs, imgs = [], []
            content = [{"type": "text", "text": f"Table {label} of the paper.\n\nParsed grid:\n{xt[0]}\n\n"
                                                f"XML of the table:\n{xt[1]}"}]
            prompt, schema = XPROMPT, XSCHEMA
        else:
            if not (PAPERS / f"{s}.pdf").exists():
                return
            regs, imgs, text = images_and_text(s, label)
            if not imgs:
                out_p.write_text(json.dumps({"slug": s, "label": label, "error": "table region not found"}),
                                 encoding="utf-8")
                print(s, label, k, "region not found", flush=True)
                return
            content = [{"type": "image_url", "image_url": {"url": "data:image/png;base64,"
                                                                  + base64.b64encode(i).decode()}} for i in imgs]
            content.append({"type": "text", "text": f"Transcribe Table {label}.\n\nText layer of the region:\n{text}"})
            prompt, schema = PROMPT, SCHEMA
        b = {"model": model, "usage": {"include": True}, "max_tokens": 100000, "reasoning": {"effort": EFFORT},
             "provider": {"only": ["anthropic"], "allow_fallbacks": False, "data_collection": "deny"},
             "messages": [{"role": "system", "content": prompt}, {"role": "user", "content": content}],
             "response_format": {"type": "json_schema", "json_schema": {"name": "table", "strict": True,
                                                                         "schema": schema}}}
        t0 = time.time()
        try:
            resp = post(hdr, b)
            j = resp.json() if resp.content else {}
        except (requests.RequestException, ValueError) as e:
            j, resp = {"error": repr(e)}, None
        out = {"slug": s, "label": label, "rep": k, "model": model, "effort": EFFORT,
               "status": getattr(resp, "status_code", None),
               "seconds": round(time.time() - t0), "regions": [[p, list(c)] for p, c in regs], "n_images": len(imgs),
               "usage": j.get("usage"), "error": j.get("error"), "parsed": None}
        try:
            out["parsed"] = json.loads(j["choices"][0]["message"]["content"])
        except (KeyError, IndexError, TypeError, json.JSONDecodeError) as e:
            out["parse_error"] = repr(e)
        out_p.write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")
        n = len((out["parsed"] or {}).get("entries") or [])
        print(s, label, k, out["status"], "entries", n, "cost", (out["usage"] or {}).get("cost"), flush=True)

    with ThreadPoolExecutor(workers) as ex:
        list(ex.map(one, jobs))


LOWER_IS_BETTER = re.compile(r"cr\b|rate|icorr|i_?corr|j_?corr|current|weight|mass|loss|h2|hydrogen|volume|w\b", re.I)
HIGHER_IS_BETTER = re.compile(r"rct|rp\b|r_?p|resistance|lpr", re.I)


def ekey(e):
    """A table value's identity across transcriptions: its compound, concentration and conditions."""
    mm, ppm = conc(e.get("conc_value"), e.get("conc_unit"), None)
    r = lambda v, d: None if v is None else round(float(v), d)
    return (re.sub(r"[^a-z0-9]", "", str(e.get("compound") or "").lower()), r(mm, 6), r(ppm, 3),
            r(num(e.get("temperature_C")), 0), r(num(e.get("duration_h")), 3), e.get("method"),
            re.sub(r"\s+", "", str(e.get("other_condition") or "").lower()), bool(e.get("is_blank")))


def half_unit(v):
    """Half a unit of the last printed digit (22.5 -> 0.05; 22.0 counts as 22 -> 0.5, the safe side)."""
    t = repr(float(v)).rstrip("0").rstrip(".")
    return 0.5 * 10 ** -(len(t.split(".")[1]) if "." in t else 0)


def arith_ok(e, blanks):
    """Recompute the IE from the measured quantity and the blank of the same conditions. True / False, or None when
    the table gives no basis. Rounding-aware: the IE must lie in the range the printed (rounded) values allow."""
    ie, bv, bn = num(e.get("ie_percent")), num(e.get("basis_value")), e.get("basis_name")
    if ie is None or not bv or not bn:
        return None
    hi, lo = HIGHER_IS_BETTER.search(bn), LOWER_IS_BETTER.search(bn)
    if not (hi or lo):
        return None
    norm = lambda x: re.sub(r"[^a-z0-9]", "", str(x).lower())
    same = lambda b, f, tol: (num(b.get(f)) is None or num(e.get(f)) is None
                              or abs(num(b.get(f)) - num(e.get(f))) <= tol)
    b0s = {num(b.get("basis_value")) for b in blanks if num(b.get("basis_value"))
           and norm(b.get("basis_name")) == norm(bn) and b.get("method") == e.get("method")
           and same(b, "temperature_C", 0.5) and same(b, "duration_h", 0.01)}
    if not b0s:
        return None
    for b0 in b0s:
        corners = [100 * (1 - x0 / x) if hi else 100 * (1 - x / x0)
                   for x0 in (b0 - half_unit(b0), b0 + half_unit(b0)) for x in (bv - half_unit(bv), bv + half_unit(bv))
                   if x > 0 and x0 > 0]
        if corners and min(corners) - 0.15 <= ie <= max(corners) + 0.15:
            return True
    return False


def entry_diff(a, b):
    """Fields in which two transcriptions of one table value differ (empty list: they agree)."""
    ca, cb = conc(a.get("conc_value"), a.get("conc_unit"), None), conc(b.get("conc_value"), b.get("conc_unit"), None)
    out = []
    if any((x is None) != (y is None) or (x is not None and abs(x - y) > 0.01 * max(abs(x), 1e-12))
           for x, y in zip(ca, cb)):
        out.append("conc")
    for f, tol in (("temperature_C", 0.5), ("duration_h", 0.01), ("ie_percent", 0.0005)):
        x, y = num(a.get(f)), num(b.get(f))
        if (x is None) != (y is None) or (x is not None and abs(x - y) > tol):
            out.append(f)
    if a.get("method") != b.get("method"):
        out.append("method")
    la, lb = (lab_norm(e.get("compound")) for e in (a, b))
    if not (la == lb or (len(la) >= 3 and len(lb) >= 3 and (la in lb or lb in la))):
        out.append("compound")
    return out


def pair_reps(e1, e2):
    """Pair the entries of two transcriptions: same IE, then the pairing with the fewest differing fields.
    Order-independent (one transcription may go row by row, the other column by column)."""
    pairs, free = [], list(range(len(e2)))
    for x in e1:
        ie = num(x.get("ie_percent"))
        cands = [j for j in free if ie is not None and num(e2[j].get("ie_percent")) is not None
                 and abs(num(e2[j].get("ie_percent")) - ie) <= 0.0005]
        if cands:
            j = min(cands, key=lambda j: len(entry_diff(x, e2[j])))
            free.remove(j)
            pairs.append((x, e2[j]))
        else:
            pairs.append((x, None))
    return pairs + [(None, e2[j]) for j in free]


def lab_norm(x):
    """A compound label without "Comp." / "compound" / "inhibitor", parentheses and punctuation: "Comp. (1)" -> "1"."""
    x = str(x or "").lower()
    for g, w in (("α", "alpha"), ("β", "beta"), ("γ", "gamma"), ("δ", "delta"), ("ω", "omega")):
        x = x.replace(g, w)
    x = re.sub(r"\b(compounds?|comp|inhibitors?|inh)\b\.?", "", x)
    return re.sub(r"[^a-z0-9]", "", x)


def table_norm(x):
    return re.sub(r"^\s*(?:tabelle|table|tab\.)\s*", "", str(x or ""), flags=re.I).strip().upper()


def load_context(s):
    """The context answers of a paper: [(compounds by normalised label, tables by label)] per rep."""
    out = []
    for f in sorted((TB / "context").glob(f"{s}__*.json")):
        p = json.loads(f.read_text(encoding="utf-8")).get("parsed")
        if p:
            out.append(({lab_norm(c["label"]): c for c in p.get("compounds") or []},
                        {table_norm(t["label"]): t for t in p.get("tables") or []}))
    return out


def is_single(kind):
    """The context's compound kind is free text: "single compound", also "single compound (ionic liquid)"."""
    return kind is None or str(kind).strip().lower().startswith("single compound")


def combination(cpds, label, sep):
    """A label made of known compounds joined by `sep` ("A + B"): kind "mixture"; else None."""
    parts = [p for p in re.split(sep, str(label or "")) if p.strip()]
    found = [find_compound(cpds, p) for p in parts] if len(parts) > 1 else []
    if found and all(found):
        return {"label": label, "compound_name": " + ".join(f.get("compound_name") or f["label"] for f in found),
                "compound_kind": "mixture", "smiles": None, "parts": [f["label"] for f in found]}
    return None


def find_compound(cpds, label):
    """The context compound behind a table's compound label: by label, then by full name; a combination "A + B"
    whose parts are all known comes back as kind "mixture"; then by a unique containment; a generic label
    ("inhibitor") in a paper with exactly one compound is that compound."""
    n = lab_norm(label)
    if n in cpds:
        return cpds[n]
    names = {lab_norm(c.get("compound_name")): c for c in cpds.values() if c.get("compound_name")}
    if n and n in names:
        return names[n]
    # a combination "A + B" before any containment ("CYS + TX" is a mixture, not CYS); other separators only
    # after it, since commas and slashes also occur inside names ("3,4-dihydro...")
    mix = combination(cpds, label, r"\s*\+\s*")
    if mix:
        return mix
    if re.search(r"\s\+\s", str(label or "")):
        return None  # a combination with an unknown part is never one of its parts
    # a short label of the paper inside the table's label ("... (HM-1223)") first, then the longest full name
    hits = sorted(((len(k), c) for k, c in cpds.items() if len(k) >= 3 and k in n), key=lambda x: -x[0])
    if hits and (len(hits) == 1 or hits[0][0] > hits[1][0]):
        return hits[0][1]
    by_name = sorted(((len(k), c) for k, c in names.items() if len(k) >= 3 and (k in n or (len(n) >= 3 and n in k))),
                     key=lambda x: -x[0])
    if by_name and (len(by_name) == 1 or by_name[0][0] > by_name[1][0]):
        return by_name[0][1]
    mix = combination(cpds, label, r"\s*(?:\+|/| and |&|,)\s*")
    if mix:
        return mix
    single = [c for c in cpds.values() if is_single(c.get("compound_kind"))]
    # a paper with one compound: every inhibitor label of its tables is that compound, also an empty one (a table
    # that does not name it)
    if len(cpds) == 1 and not re.search(r"blank|none|uninhibited|without", str(label or ""), re.I):
        return next(iter(cpds.values()))
    return None


def merged(e, ctx, label):
    """Final fields of a transcribed value: the table's own (concentration, T or time if the table has them) plus
    the context (compound identity, method, conditions). `issues` lists what disagrees: between the context
    answers, or between table and context."""
    from md_compare import skel
    from md_review import elec_key
    issues, per = [], []
    for cpds, tabs in ctx:
        t = tabs.get(table_norm(label)) or {}
        c = find_compound(cpds, e.get("compound")) or {}
        per.append({"method": t.get("method"), "T": num(t.get("temperature_C")), "t": num(t.get("duration_h")),
                    "pH": num(t.get("pH")), "elec": t.get("electrolyte"), "substrate": t.get("substrate"),
                    "has_eff": t.get("has_efficiency"), "smiles": c.get("smiles"), "name": c.get("compound_name"),
                    "skel": skel(c.get("smiles"))[0], "found_c": bool(c), "found_t": bool(t),
                    "kind": c.get("compound_kind"), "inferred": t.get("inferred") or [],
                    "notes": [t.get("note") or ""]})
    if not per:
        return {"issues": "no context", "scope": ""}
    a = per[0]
    # out of scope for single-compound rows (as in the CORDATA pass): kept with the reason, not reviewed
    scope = ""
    if all(p["has_eff"] is False for p in per):
        scope = "no own efficiency"
    elif all(p["found_c"] and not is_single(p["kind"]) for p in per):
        scope = f"not a single compound ({a['kind']})"
    # a series the table plan calls predicted or literature (tools/md_plan.py)
    if e.get("value_type") not in (None, "measured"):
        scope = f"not a measured value ({e['value_type']})"
    if not a["found_t"]:
        issues.append("table not in context")
    if not a["found_c"]:
        issues.append("compound label not in context")
    if a["has_eff"] is False and not scope:
        issues.append("context: no own efficiency")
    for b in per[1:]:
        if a["has_eff"] != b["has_eff"]:
            issues.append("context has_eff")
        if a["method"] != b["method"]:
            issues.append("context method")
        for f, tol in (("T", 0.5), ("t", 0.01), ("pH", 0.01)):
            if (a[f] is None) != (b[f] is None) or (a[f] is not None and abs(a[f] - b[f]) > tol):
                issues.append(f"context {f}")
        if a["skel"] != b["skel"]:
            issues.append("context structure")
        if elec_key(a["elec"]) != elec_key(b["elec"]):
            issues.append("context electrolyte")
    # a Kelvin value copied unconverted (333 for 60 C) or converted with 273.15 (24.85); 150-250 is a real Celsius
    # value (md_compare.celsius)
    T = celsius(e.get("temperature_C"), e.get("row_label"), e.get("col_label"), e.get("other_condition"))
    tt = num(e.get("duration_h"))
    a["T"] = celsius(a["T"], *(n for p in per for n in p["notes"]))
    # a context note that the table's compound or row assignment contradicts the text (labels swapped) is a
    # question for the review; other noted oddities (a misprinted blank, Tafel slopes) are kept as notes only
    if any(re.search(r"(?:label|block|row|column|compound|inhibitor)s?\b[^.]{0,60}\b(?:swap|interchang|revers)"
                     r"|(?:swap|interchang|revers)\w*[^.]{0,40}\b(?:label|block|compound|inhibitor)", n, re.I)
           for p in per for n in p["notes"]):
        issues.append("context note: assignment contradicts the text")
    if T is not None and a["T"] is not None and abs(T - a["T"]) > 0.5:
        issues.append("T table vs context")
    if tt is not None and a["t"] is not None and abs(tt - a["t"]) > 0.01:
        issues.append("time table vs context")
    # the method: the entry's where a table plan gave it per series (it read the paper; mixed-method tables), else
    # the context's (the transcriber of the older route saw only the table and might guess)
    tm, cm = e.get("method"), a["method"]
    if tm not in (None, "other") and cm not in (None, "other") and tm != cm:
        issues.append("method table vs context")
    method = (tm or cm) if "value_type" in e else (cm if cm not in (None, "other") else tm)
    if method in (None, "other"):
        issues.append("method unknown")
    elif cm not in (None, "other") and any(str(i.get("field", "")).lower().startswith("method")
                                           for p in per for i in p["inferred"]):
        issues.append("method inferred")
    if a["found_c"] and not a["smiles"] and not scope:
        issues.append("no structure")
    # the table prints no inhibitor concentration (it varies another species, e.g. chloride): the review fills it
    if num(e.get("conc_value")) is None:
        issues.append("no concentration")
    if scope:
        issues = []
    return {"scope": scope, "final_compound": a["name"], "final_smiles": a["smiles"], "final_method": method,
            "final_T": T if T is not None else a["T"], "final_t": tt if tt is not None else a["t"], "final_pH": a["pH"],
            "final_electrolyte": a["elec"], "final_substrate": a["substrate"],
            "final_inferred": json.dumps(a["inferred"], ensure_ascii=False) if a["inferred"] else "",
            "final_note": " | ".join(n for p in per for n in p["notes"] if n)[:600],
            "issues": "; ".join(dict.fromkeys(issues))}


def check(todo=None):
    files = sorted((TB / "results").glob("*.json"))
    by_table = {}
    for f in files:
        r = json.loads(f.read_text(encoding="utf-8"))
        # a concentration whose power of ten the reading dropped while its row label prints it ("2.5 9 10-3")
        for e in (r.get("parsed") or {}).get("entries") or []:
            e["conc_value"] = conc_exponent(e.get("conc_value"), e.get("conc_unit"), e.get("row_label"),
                                            e.get("col_label"))
        by_table.setdefault((r["slug"], r["label"]), []).append(r)
    if todo:
        keep = {(r.slug, r.label) for r in pd.read_csv(todo, dtype=str, keep_default_na=False).itertuples()}
        by_table = {k: v for k, v in by_table.items() if k in keep}
    out, cost = [], 0.0
    ctx_cost = sum(float((json.loads(f.read_text(encoding="utf-8")).get("usage") or {}).get("cost") or 0)
                   for f in (TB / "context").glob("*.json") if f.name.split("__")[0] in {s for s, _ in by_table})
    for (s, label), reps in by_table.items():
        cost += sum(float((r.get("usage") or {}).get("cost") or 0) for r in reps)
        pt = paper_text(s)
        # the numbers of the region the transcription read, plus the caption-to-caption region of the number check
        tnums = ((pt[1].get(label.upper()) if pt else None) or set()) | region_numbers(s, label)
        if pt is None and not (PAPERS / f"{s}.pdf").exists():
            tnums = set()  # XML papers: the cell check applies instead
        ctx = load_context(s)
        ents = [[e for e in ((r.get("parsed") or {}).get("entries") or []) if not e.get("is_blank")] for r in reps]
        blanks = [e for r in reps for e in ((r.get("parsed") or {}).get("entries") or []) if e.get("is_blank")]
        pairs = pair_reps(ents[0], ents[1] if len(ents) > 1 else [])
        xml_grid = all(r.get("n_images") == 0 for r in reps) and xml_table(s, label) is not None
        grid_bad = xml_grid and any((r.get("parsed") or {}).get("grid_ok") is False for r in reps)
        for x, y in pairs:
            e = x or y
            diff = ["unpaired"] if x is None or y is None else entry_diff(x, y)
            # two wordings of the same paper compound ("inhibitor (unnamed)" / "inhibitor (not named in table)")
            if "compound" in diff and ctx:
                cx, cy = (find_compound(ctx[0][0], z.get("compound")) for z in (x, y))
                if cx and cy and cx.get("label") == cy.get("label"):
                    diff = [f for f in diff if f != "compound"]
            # a method or condition the two readings give differently is settled when both context answers give
            # the table's value and one reading matches it (the other left it empty or guessed)
            tctx = [tabs.get(table_norm(label)) or {} for _, tabs in ctx]
            if (tctx and all(tc.get("method") == tctx[0].get("method") for tc in tctx)
                    and tctx[0].get("method") not in (None, "other")):
                diff = [f for f in diff if f != "method"]
            for f, cf, tol in (("duration_h", "duration_h", 0.01), ("temperature_C", "temperature_C", 0.5)):
                cv = [num(tc.get(cf)) for tc in tctx]
                if f in diff and cv and all(v is not None and abs(v - cv[0]) <= tol for v in cv) and x and y:
                    vals = [num(z.get(f)) for z in (x, y)]
                    if all(v is None or abs(v - cv[0]) <= tol for v in vals):
                        diff = [g for g in diff if g != f]
            agree = not diff
            ie = num(e.get("ie_percent"))
            if xml_grid:
                # XML: the IE must be the number in the cell the entry names, in both transcriptions
                # (a reading may be off by one in its cell numbers while its values agree with the other's)
                cells = [xml_cell_ok(s, label, z) for z in (x, y) if z is not None]
                printed = True if any(cells) else (None if any(c is None for c in cells) else False)
            else:
                printed = None if not tnums else (ie is not None and bool({round(ie, 3), round(ie, 2), round(ie, 1),
                                                                          round(abs(ie), 3)} & tnums))
            arith = arith_ok(e, blanks)
            m = merged(e, ctx, label)
            if grid_bad:
                m["issues"] = "; ".join(i for i in (m["issues"], "grid parse questioned") if i)
            # an arithmetic failure on a value both transcriptions read alike and the text layer prints is a flag
            # of the paper (its own numbers disagree, or the IE uses another quantity), not a review item
            status = ("excluded" if m.get("scope") else
                      "pass" if agree and printed is not False and not m["issues"] else "review")
            out.append({"slug": s, "label": label, "status": status, "agree": agree, "printed": printed,
                        "arith": arith, "diff": " ".join(diff), "issues": m["issues"], "scope": m.get("scope", ""),
                        "ie_2": None if y is None or x is None else num(y.get("ie_percent")),
                        **{c: e.get(c) for c in ("row_label", "col_label", "compound", "conc_value", "conc_unit",
                                                 "temperature_C", "duration_h", "method", "other_condition",
                                                 "ie_percent", "basis_name", "basis_value")},
                        **{k: v for k, v in m.items() if k.startswith("final_")}})
    d = pd.DataFrame(out)
    d.to_csv(TB / "checked.csv", index=False, encoding="utf-8")
    # todo_<b>.csv: also the batch's own copy (two batches checked at once would race on the shared file)
    b = re.match(r"todo_(.+)\.csv$", Path(todo).name) if todo else None
    if b:
        d.to_csv(TB / f"checked_{b.group(1)}.csv", index=False, encoding="utf-8")
    if len(d):
        print(f"{len(by_table)} tables, {len(d)} values, cost ${cost:.3f} transcription + ${ctx_cost:.3f} context: "
              f"pass {int((d.status == 'pass').sum())}, review {int((d.status == 'review').sum())}, excluded "
              f"{int((d.status == 'excluded').sum())} {d.scope[d.scope != ''].value_counts().to_dict()}; transcriptions "
              f"agree {d.agree.mean():.1%}, printed in the table {d.printed.mean():.1%} of "
              f"{int(d.printed.notna().sum())}, arithmetic holds {d.arith.mean():.1%} of {int(d.arith.notna().sum())}, "
              f"context issues on {int((d.issues != '').sum())}")
        print(d.groupby(["slug", "label"]).status.value_counts().unstack(fill_value=0).to_string())
        iss = d.issues[d.issues.fillna("") != ""].str.split("; ").explode().value_counts()
        print("issues:", iss.to_dict())
        write_disputes(d, by_table, b.group(1) if b else None)


def write_disputes(d, by_table, batch=None):
    """Review items for the reviewer (tools/md_review.py run --dir tables), per paper:
    - one item per table whose context answers differ or leave the method open (decided once for the table),
    - one item per compound without a structure or whose structure differs between the context answers,
    - one item per value whose transcriptions differ or whose check failed (number not printed, arithmetic)."""
    disputes = {}
    tab_fields = ("has_efficiency", "method", "method_evidence", "temperature_C", "duration_h", "pH", "electrolyte",
                  "substrate", "conc_unit", "inferred", "note")
    for s, g in d[d.status == "review"].groupby("slug"):
        items, ctx_raw = [], []
        for f in sorted((TB / "context").glob(f"{s}__*.json")):
            p = json.loads(f.read_text(encoding="utf-8")).get("parsed")
            if p:
                ctx_raw.append(p)
        table_wide = set()
        for label, t in g.groupby("label"):
            tab_iss = sorted({i for x in t.issues.fillna("") for i in x.split("; ")
                              if i.startswith("context ") and i != "context structure" or i in (
                                  "method unknown", "method inferred", "table not in context")})
            # a table-vs-context conflict on most of the table's values is one question about the table
            for kind in ("T table vs context", "time table vs context", "method table vs context"):
                if t.issues.fillna("").str.contains(kind).sum() >= max(3, 0.5 * len(t)):
                    tab_iss.append(kind)
                    table_wide.add((str(label), kind))
            if tab_iss:
                items.append({"id": f"T{label}", "kind": "table", "table": f"Table {label}",
                              "n_values": int(len(t)), "reasons": tab_iss,
                              "question": "the method and the conditions that hold for all values of this table",
                              "readings": [dict({"id": f"R{k}"}, **{f: tt.get(f) for f in tab_fields})
                                           for k, c in enumerate(ctx_raw, 1)
                                           for tt in [next((x for x in c["tables"] if table_norm(x["label"])
                                                            == table_norm(label)), {})]]})
        labels = {}
        for x in g.itertuples():
            if any(i in str(x.issues) for i in ("no structure", "context structure", "compound label not in context")):
                labels.setdefault(lab_norm(x.compound), x.compound)
        if len(labels) > 25:
            # the tables name their compounds by drawn structures: a table-level mapping is needed (not built yet);
            # these values stay in review without a reviewer item
            print(f"   {s}: {len(labels)} compound labels without a match; left for a table-level mapping")
            labels = {}
            disputes[s] = [i for i in items if i["kind"] == "table"]  # values wait for the mapping
            continue
        for n, lab in labels.items():
            items.append({"id": f"C{len(items) + 1}", "kind": "compound", "compound_label": lab,
                          "question": "the structure (SMILES of the tested species) behind this label",
                          "readings": [dict({"id": f"R{k}"}, **{f: (find_compound(
                              {lab_norm(cc["label"]): cc for cc in c["compounds"]}, lab) or {}).get(f)
                              for f in ("label", "compound_name", "smiles", "formula_printed")})
                              for k, c in enumerate(ctx_raw, 1)]})
        for label, reps in ((lb, r) for (sl, lb), r in by_table.items() if sl == s):
            ents = [[e for e in ((r.get("parsed") or {}).get("entries") or []) if not e.get("is_blank")] for r in reps]
            blanks = [e for e in ((reps[0].get("parsed") or {}).get("entries") or []) if e.get("is_blank")]
            rows = g[g.label.astype(str) == str(label)]
            bad = {(round(float(r.ie_percent), 3) if r.ie_percent == r.ie_percent else None, str(r.row_label),
                    str(r.col_label)): r for r in rows.itertuples()
                   if not r.agree or r.printed is False
                   or any(i in str(r.issues) for i in ("table vs context",))}
            for x, y in pair_reps(ents[0], ents[1] if len(ents) > 1 else []):
                e = x or y
                ie = num(e.get("ie_percent"))
                r = bad.get((None if ie is None else round(ie, 3), str(e.get("row_label")), str(e.get("col_label"))))
                if r is None:
                    continue
                why = ([f"transcriptions differ: {r.diff}"] if not r.agree else []) + \
                      (["number not in the table's text layer"] if r.printed is False else []) + \
                      (["IE does not follow from the printed quantity and the blank"] if r.arith is False else []) + \
                      [i for i in str(r.issues).split("; ") if "table vs context" in i
                       and (str(label), i) not in table_wide]
                if not why or why == ["IE does not follow from the printed quantity and the blank"]:
                    continue
                fields = ("row_label", "col_label", "compound", "conc_value", "conc_unit", "temperature_C",
                          "duration_h", "method", "other_condition", "ie_percent", "basis_name", "basis_value")
                items.append({"id": f"V{len(items) + 1}", "kind": "value", "table": f"Table {label}", "reasons": why,
                              "blanks": [{f: b.get(f) for f in ("temperature_C", "duration_h", "basis_name",
                                                                "basis_value")} for b in blanks][:6]
                              if r.arith is False else [],
                              "readings": [dict({"id": f"R{k}"}, **{f: z.get(f) for f in fields})
                                           for k, z in enumerate((x, y), 1) if z is not None]})
        if items:
            disputes[s] = items
    for name in ["disputes.json"] + ([f"disputes_{batch}.json"] if batch else []):
        (TB / name).write_text(json.dumps(disputes, indent=1, ensure_ascii=False, default=str), encoding="utf-8")
    kinds =pd.Series([i["kind"] for v in disputes.values() for i in v]).value_counts().to_dict()
    print(f"review items: {sum(len(v) for v in disputes.values())} in {len(disputes)} papers {kinds}")


CTX_CPD = {"type": "object", "additionalProperties": False, "properties": {
    "label": {"type": "string"}, "compound_name": STR, "compound_kind": STR, "smiles": STR, "formula_printed": STR,
    "molar_mass_printed": NUM}}
CTX_CPD["required"] = list(CTX_CPD["properties"])
CTX_TAB = {"type": "object", "additionalProperties": False, "properties": {
    "label": {"type": "string"}, "has_efficiency": {"type": "boolean"},
    "method": {"type": "string", "enum": METHODS}, "method_evidence": {"type": "string"},
    "temperature_C": NUM, "duration_h": NUM, "pH": NUM, "electrolyte": STR, "substrate": STR, "conc_unit": STR,
    "inferred": {"type": "array", "items": {"type": "object", "additionalProperties": False,
                                            "properties": {"field": {"type": "string"}, "reason": {"type": "string"}},
                                            "required": ["field", "reason"]}},
    "note": {"type": "string"}}}
CTX_TAB["required"] = list(CTX_TAB["properties"])
CTX_SCHEMA = {"type": "object", "additionalProperties": False, "properties": {
    "compounds": {"type": "array", "items": CTX_CPD}, "tables": {"type": "array", "items": CTX_TAB}},
    "required": ["compounds", "tables"]}


def context(todo, model="anthropic/claude-haiku-5.5", reps=2, workers=4):
    """Per paper: the compounds behind the table labels and each listed table's method and conditions, from the
    whole paper (the transcription sees only the table). `reps` independent answers."""
    from md_extract import paper_part
    t = pd.read_csv(todo, dtype=str, keep_default_na=False)
    (TB / "context").mkdir(parents=True, exist_ok=True)
    prompt = (HERE / "mendeley" / "TABLE_CONTEXT_PROMPT.md").read_text(encoding="utf-8")
    hdr = {"Authorization": f"Bearer {api_key()}", "Content-Type": "application/json"}
    labels = t.groupby("slug").label.apply(list).to_dict()
    jobs = [(s, k) for s in labels for k in range(1, reps + 1)]

    def one(job):
        s, k = job
        out_p = TB / "context" / f"{s}__{k}.json"
        if out_p.exists():
            old = json.loads(out_p.read_text(encoding="utf-8"))
            if old.get("parsed") and old.get("effort", "medium") == EFFORT:
                return
        part, why = paper_part(s, prefer_xml=True)
        if part is None:
            print(s, "skipped:", why)
            return
        task = "Give the context of these tables: " + ", ".join(f"Table {x}" for x in labels[s])
        b = {"model": model, "usage": {"include": True}, "max_tokens": MAX_OUT, "reasoning": {"effort": EFFORT},
             "provider": {"only": ["anthropic"], "allow_fallbacks": False, "data_collection": "deny"},
             "messages": [{"role": "system", "content": prompt},
                          {"role": "user", "content": [part, {"type": "text", "text": task}]}],
             "response_format": {"type": "json_schema", "json_schema": {"name": "context", "strict": True,
                                                                         "schema": CTX_SCHEMA}}}
        if part["type"] == "file":
            b["plugins"] = [{"id": "file-parser", "pdf": {"engine": "native"}}]
        t0 = time.time()
        try:
            resp = post(hdr, b)
            j = resp.json() if resp.content else {}
        except (requests.RequestException, ValueError) as e:
            j, resp = {"error": repr(e)}, None
        out = {"slug": s, "rep": k, "model": model, "effort": EFFORT, "status": getattr(resp, "status_code", None),
               "seconds": round(time.time() - t0), "usage": j.get("usage"), "error": j.get("error"), "parsed": None}
        try:
            out["parsed"] = json.loads(j["choices"][0]["message"]["content"])
        except (KeyError, IndexError, TypeError, json.JSONDecodeError) as e:
            out["parse_error"] = repr(e)
        out_p.write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")
        print(s, k, out["status"], "tables", len((out["parsed"] or {}).get("tables") or []), "cost",
              (out["usage"] or {}).get("cost"), flush=True)

    with ThreadPoolExecutor(workers) as ex:
        list(ex.map(one, jobs))


def apply_review():
    """checked.csv + the reviewer's decisions (mendeley/tables/review/<slug>.json) -> reviewed.csv. A table decision
    sets the method and conditions of all its values, a compound decision the structure behind a label; a value
    whose open issues are all decided (in the paper, confidence not low) passes. Low-confidence decisions stay in
    review."""
    d = pd.read_csv(TB / "checked.csv")
    d["issues"] = d.issues.fillna("")
    d["review_note"] = ""
    for f in sorted((TB / "review").glob("*.json")):
        r = json.loads(f.read_text(encoding="utf-8"))
        items = {i["id"]: i for i in r.get("items") or []}
        for dc in r.get("decisions") or []:
            it = items.get(dc["id"]) or {}
            ok = dc.get("in_paper") and dc.get("confidence") != "low"
            if it.get("kind") == "table":
                sel = (d.slug == r["slug"]) & (d.label.astype(str) == table_norm(it["table"]))
                for col, key in (("final_t", "duration_h"), ("final_pH", "pH"),
                                 ("final_electrolyte", "electrolyte"), ("final_substrate", "substrate_label")):
                    d.loc[sel, col] = dc.get(key)
                if dc.get("method") not in (None, "other"):
                    d.loc[sel, "final_method"] = dc["method"]
                # a table temperature only where the row has none of its own
                d.loc[sel & d.temperature_C.isna(), "final_T"] = celsius(dc.get("temperature_C"))
                if dc.get("inferred"):
                    d.loc[sel, "final_inferred"] = json.dumps(dc["inferred"], ensure_ascii=False)
                tab_iss = (r"context (?:method|T|t|pH|electrolyte|has_eff)|method unknown|method inferred"
                           r"|table not in context")
            elif it.get("kind") == "compound":
                sel = (d.slug == r["slug"]) & (d.compound.map(lab_norm) == lab_norm(it["compound_label"]))
                d.loc[sel, "final_smiles"] = dc.get("smiles")
                tab_iss = r"no structure|context structure|compound label not in context"
            elif it.get("kind") == "value":
                # the cell of the first reading; the decision gives its values
                r1 = (it.get("readings") or [{}])[0]
                ie = num(r1.get("ie_percent"))
                sel = ((d.slug == r["slug"]) & (d.label.astype(str) == table_norm(it["table"]))
                       & (d.row_label.astype(str) == str(r1.get("row_label")))
                       & (d.col_label.astype(str) == str(r1.get("col_label")))
                       & ((d.ie_percent - ie).abs() < 0.0005 if ie is not None else d.ie_percent.isna()))
                if ok and dc.get("ie_percent") is not None and ie is not None and abs(dc["ie_percent"] - ie) > 0.0005:
                    d.loc[sel, "ie_percent"] = dc["ie_percent"]
                for col, key in (("conc_value", "conc_value"), ("conc_unit", "conc_unit"), ("final_t", "duration_h")):
                    d.loc[sel, col] = dc.get(key)
                if dc.get("temperature_C") is not None:
                    d.loc[sel, "final_T"] = celsius(dc["temperature_C"])
                if dc.get("method") not in (None, "other"):
                    d.loc[sel, "final_method"] = dc["method"]
                if dc.get("inferred"):
                    d.loc[sel, "final_inferred"] = json.dumps(dc["inferred"], ensure_ascii=False)
                if ok:
                    d.loc[sel, "agree"] = True
                    d.loc[sel, "printed"] = d.loc[sel, "printed"].where(d.loc[sel, "printed"] != False, None)
                tab_iss = r"(?:method|T|time) table vs context" + (
                    r"|no concentration" if num(dc.get("conc_value")) is not None else "")
            else:
                continue
            d.loc[sel, "review_note"] += f"[{dc['id']} {dc.get('confidence')}] {dc.get('note', '')[:200]} "
            if ok:
                d.loc[sel, "issues"] = (d.loc[sel, "issues"].str.replace(tab_iss, "", regex=True)
                                        .str.replace(r"(;\s*)+", "; ", regex=True).str.strip("; "))
    # a value whose method is still open after the review stays in review
    open_m = d.final_method.isna() | d.final_method.isin(["other"])
    d.loc[open_m & ~d.issues.str.contains("method unknown"), "issues"] = (
        d.loc[open_m & ~d.issues.str.contains("method unknown"), "issues"].map(lambda i: "; ".join(
            x for x in (i, "method unknown") if x)))
    sc = d["scope"].fillna("") if "scope" in d else pd.Series("", index=d.index)
    d["status"] = ["excluded" if c else "pass" if a and p is not False and not i else "review"
                   for a, p, i, c in zip(d.agree, d.printed, d.issues, sc)]
    d.to_csv(TB / "reviewed.csv", index=False, encoding="utf-8")
    print(f"after review: pass {int((d.status == 'pass').sum())}, review {int((d.status == 'review').sum())}; "
          f"open issues {d.issues[d.issues != ''].str.split('; ').explode().value_counts().to_dict()}")


def score(name="checked.csv"):
    from md_compare import FAM, gold_rows, skel
    d = pd.read_csv(TB / name)
    gold = gold_rows(sorted(d.slug.unique()))
    lines = []
    # per paper: a verified row's locator may name several tables ("stored IE = Table 1; PDP = Table 3")
    for s, t in d.groupby("slug"):
        labs = "|".join(re.escape(str(x).upper()) for x in t.label.unique())
        gl = gold[(gold.slug == s.lower()) & gold.recheck_locator.astype(str).str.contains(
            rf"\bTab(?:le|\.)?\s*(?:{labs})\b", case=False, regex=True)]
        cands = [dict(r._asdict(), mm_ppm=conc(r.conc_value, r.conc_unit, None)) for r in t.itertuples()]
        used = set()
        for g in gl.itertuples():
            gie, gmm, gppm = num(g.IE), num(g.Operating_Concentration_mM), num(g.Operating_Concentration_ppm)
            gT = num(g.Temperatue_Celsius)
            gfam = FAM.get(str(g.Method), "other")
            gsk = skel(g.SMILES)[0]
            hit, why = None, "missing"
            for i, c in enumerate(cands):
                if i in used or num(c["ie_percent"]) is None or abs(num(c["ie_percent"]) - gie) > 0.05:
                    continue
                mm, ppm = c["mm_ppm"]
                ok_c = ((mm is not None and gmm is not None and abs(mm - gmm) <= 0.01 * gmm)
                        or (ppm is not None and gppm is not None and abs(ppm - gppm) <= 0.01 * gppm))
                fT = num(c.get("final_T"))
                ok_T = (fT is None) if gT is None else (fT is not None and abs(fT - gT) <= 0.5)
                ok_m = FAM.get(str(c.get("final_method")), "other") == gfam
                csk = skel(c.get("final_smiles"))[0] if isinstance(c.get("final_smiles"), str) else None
                ok_s = csk is None or gsk is None or csk == gsk
                if ok_c and ok_T and ok_m and ok_s:
                    hit, why = i, "found"
                    break
                if hit is None:
                    hit, why = i, "contradicts:" + ",".join(k for k, v in (("conc", ok_c), ("T", ok_T), ("method", ok_m),
                                                                          ("structure", ok_s)) if not v)
            if hit is not None and why == "found":
                used.add(hit)
            c = cands[hit] if hit is not None else {}
            lines.append({"slug": s, "label": c.get("label"), "sample_id": g.sample_id, "gold_ie": gie, "result": why,
                          "status": c.get("status"), "compound": c.get("compound"), "gold_smiles": g.SMILES,
                          "gold_T": gT, "T": c.get("final_T"), "gold_t": num(g.duration_h), "t": c.get("final_t"), "issues": c.get("issues"), "structure": c.get("final_smiles"),
                          "gold_method": g.Method, "method": c.get("final_method"),
                          "gold_c": f"{gmm} mM / {gppm} ppm", "c": f"{c.get('conc_value')} {c.get('conc_unit')}"})
    o = pd.DataFrame(lines)
    o.to_csv(TB / "score.csv", index=False, encoding="utf-8")
    if not len(o):
        print("no verified rows name these tables")
        return
    o["found"] = o.result == "found"
    f = o[o.found]
    # one transcribed compound label should stand for one verified structure, and two labels for two
    lab = f.groupby(["slug", "label", "compound"]).gold_smiles.nunique()
    print(f"verified rows naming the tables: {len(o)}; found {int(o.found.sum())} "
          f"(pass {int((f.status == 'pass').sum())}, review {int((f.status == 'review').sum())}); "
          f"{o.result.value_counts().to_dict()}; compound labels with more than one verified structure: "
          f"{int((lab > 1).sum())} of {len(lab)}; duration differs on {int((f.gold_t.fillna(-1) != f.t.fillna(-1)).sum())}")
    print(o.groupby(["slug"]).result.value_counts().unstack(fill_value=0).to_string())


if __name__ == "__main__":
    a = sys.argv[1:]
    opt = lambda k, dflt=None: a[a.index(k) + 1] if k in a else dflt
    if a and a[0] == "list":
        listing([x for x in a[1:] if not x.startswith("--") and x != opt("--out")], out=opt("--out", "todo.csv"))
    elif a and a[0] == "run":
        run(a[1], model=opt("--model", "anthropic/claude-haiku-5.5"), reps=int(opt("--reps", 2)),
            workers=int(opt("--workers", 4)))
    elif a and a[0] == "context":
        context(a[1], model=opt("--model", "anthropic/claude-haiku-5.5"), reps=int(opt("--reps", 2)),
                workers=int(opt("--workers", 4)))
    elif a and a[0] == "apply":
        apply_review()
    elif a and a[0] == "score":
        score(a[1] if len(a) > 1 else "checked.csv")
    elif a and a[0] == "check":
        check(a[1] if len(a) > 1 else None)
    else:
        sys.exit(__doc__)

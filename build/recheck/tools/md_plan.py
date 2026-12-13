"""Table plan and plan-driven extraction (Mendeley pilot, table route).

    python -I -X utf8 tools/md_plan.py plan <todo.csv> [--workers 4]      two plans per table -> tables/plan/
    python -I -X utf8 tools/md_plan.py extract <todo.csv> [--workers 4]   one reading per plan -> tables/results/

Plan: per table, Haiku gets the paper (best format, cached; md_extract.paper_part) and the table as a grid of
numbered cells (`r3c6=55.79`): the publisher's XML grid, or for PDF papers a grid PyMuPDF reads from the text layer
of the table region, with the table images. It describes the table's structure, not its numbers
(mendeley/TABLE_PLAN_PROMPT.md): layout, the columns (or rows) that say what each value is (compound, inhibitor
concentration with unit and scale, temperature, time, a varied species of the medium, a co-additive, section rows)
and each efficiency series (method; measured, predicted or literature; conditions fixed for it). Two plans, made
independently; the tables of a paper run one after another so the paper is read from the cache.

Extraction, one reading per plan, written where the table check reads them (tables/results/<slug>__T<label>__<k>.json):
- grid and plan fit (an XML grid, or a PDF grid the plan accepts): a script reads the cells (no model call);
- otherwise (a PDF without a usable grid, a layout the plan cannot express): Haiku transcribes the table in parts of
  at most 40 values, with the table (grid or images and text layer) and the plan as the cached prefix.
A series the plan calls predicted or literature keeps that `value_type`; the check excludes it.
"""
import base64
import hashlib
import json
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import fitz
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from md_compare import HERE, celsius  # noqa: E402
from md_extract import EFFORT, MAX_OUT, METHODS, PAPERS, api_key, effort_tag, fitz_locked, paper_part  # noqa: E402
from md_hreview import call  # noqa: E402
from md_numcheck import to_floats  # noqa: E402
from md_tables import (ENTRY, XENTRY, images_and_text, region_numbers, regions, table_norm)  # noqa: E402

TB = HERE / "mendeley" / "tables"
PL = TB / "plan"
MODEL = "anthropic/claude-haiku-5.5"
NUMN, STRN, INTN = {"type": ["number", "null"]}, {"type": ["string", "null"]}, {"type": ["integer", "null"]}
ROLES = ["compound", "inhibitor_concentration", "temperature", "duration", "other_species", "co_additive", "section",
         "ignore"]


def obj(props):
    return {"type": "object", "additionalProperties": False, "properties": props, "required": list(props)}


FIXED = obj({"compound": STRN, "inhibitor_concentration": NUMN, "conc_unit": STRN, "temperature_C": NUMN,
             "duration_h": NUMN, "other_condition": STRN})
KEY = obj({"index": {"type": "integer"}, "role": {"type": "string", "enum": ROLES}, "unit": STRN, "multiply_by": NUMN,
           "name": STRN})
SERIES = obj({"index": {"type": "integer"}, "label": {"type": "string"}, "method": {"type": "string", "enum": METHODS},
              "value_type": {"type": "string", "enum": ["measured", "predicted", "literature", "other"]},
              "fixed": FIXED, "basis_index": INTN, "basis_name": STRN})
PLAN_SCHEMA = obj({"table_found": {"type": "boolean"}, "grid_ok": {"type": "boolean"},
                   "grid_problems": {"type": "array", "items": {"type": "string"}},
                   "layout": {"type": "string", "enum": ["ie_in_columns", "ie_in_rows", "other"]},
                   "data_start": {"type": "integer"}, "keys": {"type": "array", "items": KEY},
                   "series": {"type": "array", "items": SERIES}, "skip": {"type": "array", "items": {"type": "integer"}},
                   "row_labels": {"type": "array", "items": {"type": "string"}}, "notes": {"type": "string"}})
CHUNK_SCHEMA = {"xml": obj({"notes": {"type": "string"}, "entries": {"type": "array", "items": XENTRY}}),
                "pdf": obj({"notes": {"type": "string"}, "entries": {"type": "array", "items": ENTRY}})}
CHUNK_PROMPT = """You transcribe part of one table of a corrosion-inhibition paper. The table is given (a grid of
numbered cells for XML papers; images and the text layer of the region for PDF papers), with a plan another reader
made of its structure: which columns or rows say what each value is, the efficiency series with their methods, and
the units. The plan was made from the whole paper: take what each column means and its unit from the plan (it may
correct a misprinted header from the text), the numbers from the table. Say in `notes` where they do not fit.

Transcribe only the efficiency values of the rows (or columns, for a table with the values in rows) listed in the
task: one entry per value, `row_label` as printed, `col_label` the series label of the plan, and the conditions the
row and column define: compound (with a second additive tested together with it: "A + B"), the inhibitor's
concentration (value + unit, a scale factor in the header applied), temperature in C (298 K -> 25), duration in h,
method, and `other_condition` for a varied species of the corrosive medium (chloride, acid) or anything else the row
or column defines. For a grid give `ie_row` / `ie_col`, the numbers of the cell. One entry with `is_blank` true and
`ie_percent` null for each blank (uninhibited) row listed. `basis_name` / `basis_value`: the measured quantity the
efficiency is computed from, printed in the same row, else null. Copy every number exactly from its cell; do not
compute anything."""
BLANK = re.compile(r"^\s*(blank|none|free|uninhibited|without|control|0+(\.0+)?|-|–|—)\s*$", re.I)
DASH = re.compile(r"^\s*(-|–|—|n\.?d\.?)?\s*$", re.I)


def cell_num(t):
    """The number in a cell: "55.79 ± 0.21" -> 55.79, "1 × 10^−4" -> 1e-4, "10^-3" -> 1e-3, "–" -> None."""
    t = str(t or "").replace("−", "-").replace("–", "-").replace("—", "-").replace("×", "x").replace("·", "x")
    t = re.sub(r"(?<=\d),(?=\d{3}\b)", "", t).replace(",", ".")
    # a power of ten written with stray carets or spaces: "10^- ^5", "10 ^-5" -> "10^-5"
    t = re.sub(r"10\s*\^\s*([-+]?)\s*\^?\s*(\d+)", r"10^\1\2", t)
    m = re.match(r"\s*10\s*\^\s*\(?\s*(-?\d+)", t)
    if m:
        return 10.0 ** int(m.group(1))
    m = re.search(r"(-?\d+(?:\.\d+)?)(?:\s*[xX]\s*10\s*\^?\s*\(?\s*(-?\s*\d+)\)?)?", t)
    if not m:
        return None
    v = float(m.group(1))
    v = v * 10.0 ** int(m.group(2).replace(" ", "")) if m.group(2) else v
    return float(f"{v:.12g}")  # 1.3 x 10^-5 without float noise


def xml_grid(slug, label):
    from md_xml import load
    t = next((t for t in (load(slug) or {}).get("tables", []) if t.get("has_grid")
              and table_norm(t["label"]) == str(label).upper()), None)
    return (t["grid"], t["n_header"], t.get("caption") or "") if t else None


@fitz_locked
def pdf_grid(slug, label):
    """(grid, number coverage) from the text layer of the table region (PyMuPDF's table finder), or None."""
    p = PAPERS / f"{slug}.pdf"
    if not p.exists():
        return None
    doc = fitz.open(p)
    rows = []
    for pno, clip in regions(doc, label):
        best = None
        for strategy in ("lines", "text"):
            try:
                tabs = doc[pno].find_tables(clip=clip, strategy=strategy).tables
            except Exception:  # noqa: BLE001 (the finder fails on some layouts; the chunked route takes over)
                tabs = []
            for t in tabs:
                if t.row_count >= 2 and t.col_count >= 2 and (
                        best is None or t.row_count * t.col_count > best.row_count * best.col_count):
                    best = t
            if best is not None:
                break
        if best is None:
            continue
        ext = best.extract()
        if rows and ext and len(ext[0]) != len(rows[0]):
            continue  # a continuation with another column layout
        rows += ext
    if not rows:
        return None
    # cells covered by a merged cell come back as None: repeat the merged cell's text, to the right in the first
    # row (header spans), downwards elsewhere (row spans), as in the XML grids
    grid = []
    for i, r in enumerate(rows):
        g = []
        for j, c in enumerate(r):
            if c is None:
                c = g[j - 1] if i == 0 and j > 0 else (grid[i - 1][j] if i > 0 and j < len(grid[i - 1]) else "")
            g.append(re.sub(r"\s+", " ", str(c)).strip())
        grid.append(g)
    want = region_numbers(slug, label)
    have = set().union(*[to_floats(c) for r in grid for c in r] or [set()])
    cover = len(want & have) / len(want) if want else 0.0
    return grid, round(cover, 3)


def render(grid, n_header):
    return "\n".join(f"{'h' if i < n_header else 'r'}{i}: " + " | ".join(f"c{j}={c}" for j, c in enumerate(row))
                     for i, row in enumerate(grid))


@fitz_locked
def table_input(slug, label):
    """What the plan and the chunked transcription see of a table: {source, grid, n_header, text, images}."""
    x = xml_grid(slug, label)
    if x is not None:
        grid, nh, cap = x
        return {"source": "xml", "grid": grid, "n_header": nh,
                "text": f"Table {label}: {cap}\nGrid (from the publisher's XML):\n{render(grid, nh)}", "images": []}
    if not (PAPERS / f"{slug}.pdf").exists():
        return None
    _, imgs, layer = images_and_text(slug, label)
    if not imgs:
        return None
    g = pdf_grid(slug, label)
    if g is not None and g[1] >= 0.8:
        grid, cover = g
        text = (f"Table {label}. Grid read from the PDF's text layer by a script ({cover:.0%} of the region's numbers "
                f"are in it; check it against the images):\n{render(grid, 1)}")
        return {"source": "pdf-grid", "grid": grid, "n_header": 1, "text": text, "images": imgs, "layer": layer}
    return {"source": "pdf", "grid": None, "n_header": 0, "images": imgs, "layer": layer,
            "text": f"Table {label}. No grid could be read from the text layer; use the images.\n\nText layer of the "
                    f"region (exact characters, layout may be scrambled):\n{layer}"}


def image_parts(imgs):
    return [{"type": "image_url", "image_url": {"url": "data:image/png;base64," + base64.b64encode(i).decode()}}
            for i in imgs]


def body(system, content, schema_name, schema, max_tokens=MAX_OUT, model=MODEL):
    b = {"model": model, "usage": {"include": True}, "max_tokens": max_tokens, "reasoning": {"effort": EFFORT},
         "provider": {"only": ["anthropic"], "allow_fallbacks": False, "data_collection": "deny"},
         "messages": [{"role": "system", "content": system}, {"role": "user", "content": content}],
         "response_format": {"type": "json_schema", "json_schema": {"name": schema_name, "strict": True,
                                                                     "schema": schema}}}
    if any(c.get("type") == "file" for c in content):
        b["plugins"] = [{"id": "file-parser", "pdf": {"engine": "native"}}]
    return b


def plan_paper(slug, labels, hdr, prompt, reps=2):
    part, why = paper_part(slug, prefer_xml=True)
    if part is None:
        print(slug, "skipped:", why, flush=True)
        return
    part = dict(part, cache_control={"type": "ephemeral"})
    for label in labels:
        ti = table_input(slug, label)
        for k in range(1, reps + 1):
            out_p = PL / f"{slug}__T{label}__{k}.json"
            if ti is None:
                out_p.write_text(json.dumps({"slug": slug, "label": label, "rep": k, "error": "table not found"}),
                                 encoding="utf-8")
                print(slug, label, k, "table not found", flush=True)
                continue
            h = hashlib.sha1(json.dumps([ti["text"], prompt] + effort_tag()).encode()).hexdigest()[:12]
            if out_p.exists():
                old = json.loads(out_p.read_text(encoding="utf-8"))
                if old.get("parsed") and old.get("hash") == h:
                    continue
            content = [part, {"type": "text", "text": f"Plan Table {label}.\n\n{ti['text']}"}] + image_parts(ti["images"])
            out = call(body(prompt, content, "plan", PLAN_SCHEMA), hdr)
            out = {"slug": slug, "label": label, "rep": k, "model": MODEL, "source": ti["source"], "hash": h, **out}
            out_p.write_text(json.dumps(out, indent=1, ensure_ascii=False, default=str), encoding="utf-8")
            p, u = out["parsed"] or {}, out["usage"] or {}
            print(slug, label, k, out["status"], ti["source"], p.get("layout"), "series", len(p.get("series") or []),
                  "cost", u.get("cost"), "cached", (u.get("prompt_tokens_details") or {}).get("cached_tokens"),
                  flush=True)


def plan(todo, workers=4):
    PL.mkdir(parents=True, exist_ok=True)
    t = pd.read_csv(todo, dtype=str, keep_default_na=False)
    labels = t.groupby("slug").label.apply(list).to_dict()
    prompt = (HERE / "mendeley" / "TABLE_PLAN_PROMPT.md").read_text(encoding="utf-8")
    hdr = {"Authorization": f"Bearer {api_key()}", "Content-Type": "application/json"}
    with ThreadPoolExecutor(workers) as ex:
        list(ex.map(lambda s: plan_paper(s, labels[s], hdr, prompt), labels))


SCRIPT = 2  # version of script_entries: readings of an older version are made again (no model call)


def script_entries(grid, p, n_header=None):
    """The entries of a table read from its grid cells as the plan describes them (no model). Section rows are
    looked for from the end of the grid's own header (`n_header`), also where the plan's `data_start` is later."""
    g = [list(r) for r in grid]
    rows_ = p["layout"] == "ie_in_rows"
    if rows_:
        w = max(len(r) for r in g)
        g = [[(r[j] if j < len(r) else "") for r in g] for j in range(w)]  # the value rows become columns
    keys, series, skip, ds = p["keys"], p["series"], set(p["skip"]), p["data_start"]
    sec = next((k for k in keys if k["role"] == "section"), None)
    nh = min(ds, n_header) if n_header and not rows_ else ds
    head = lambda c: " ".join(dict.fromkeys(str(g[i][c]).strip() for i in range(min(nh, len(g)))  # noqa: E731
                                            if c < len(g[i]) and str(g[i][c]).strip()))
    out, section = [], None
    for r in range(nh, len(g)):
        txt = [str(c or "").strip() for c in g[r]]
        vals = [cell_num(txt[s["index"]]) if s["index"] < len(txt) else None for s in series]
        # a heading row inside the table: no number outside the heading text (a blank row has its rates); read
        # before `skip`, which may list it too
        if sec is not None and sec["index"] < len(txt) and txt[sec["index"]] and all(
                cell_num(c) is None for c in txt if c and c != txt[sec["index"]]):
            section = txt[sec["index"]]
            continue
        if r < ds or r in skip:
            continue
        cond = {"compound": None, "conc": None, "unit": None, "T": None, "t": None, "other": [], "co": []}
        for k in keys:
            if k["index"] >= len(txt):
                continue
            t, role, v = txt[k["index"]], k["role"], cell_num(txt[k["index"]])
            # a blank compound cell stays blank (the value goes to review): a name printed once per block may stand
            # at its top or in its middle (jece.2018.01.031), so filling it down would attribute values wrongly
            if role == "compound" and t:
                cond["compound"] = t
            elif role == "inhibitor_concentration":
                cond["conc"] = None if v is None else v * (k["multiply_by"] or 1)
                cond["unit"] = k["unit"]
                cond["conc_blank"] = bool(BLANK.match(t))
            elif role == "temperature" and v is not None:
                # the unit in the cell or the key decides ("232 °C" stays, "393" in a K column converts)
                cond["T"] = celsius(v, f"{t} {k.get('unit') or ''}")
            elif role == "duration" and v is not None:
                cond["t"] = v / 60 if str(k["unit"] or "").lower().startswith("min") else v
            elif role == "other_species" and not DASH.match(t):  # 0.00 mol/L chloride is a condition
                cond["other"].append(" ".join(x for x in (k["name"], t, k["unit"]) if x))
            elif role == "co_additive" and t and not BLANK.match(t):
                # a cell that names the additive ("5 SDS") stands for itself; a bare amount gets the key's name
                cond["co"].append(" ".join(x for x in (t, k["unit"]) if x) if re.search(r"[A-Za-z]", t)
                                  else " ".join(x for x in (t, k["unit"], k["name"]) if x))
        row_label = " | ".join(txt[k["index"]] for k in keys if k["role"] not in ("ignore", "section")
                               and k["index"] < len(txt) and txt[k["index"]])
        for s, ie in zip(series, vals):
            fx = s["fixed"] or {}
            cpd = cond["compound"] or section or fx["compound"] or ""
            blank = ie is None and (bool(BLANK.match(cond["compound"] or "")) or cond.get("conc_blank")
                                    or cond["conc"] == 0)
            if ie is None and not blank:
                continue
            if blank:
                cpd = "blank"
            elif cond["co"]:
                cpd = " + ".join([cpd] + cond["co"])
            conc_v = cond["conc"] if cond["conc"] is not None else fx["inhibitor_concentration"]
            unit = cond["unit"] if cond["conc"] is not None else fx["conc_unit"]
            other = "; ".join(cond["other"] + ([fx["other_condition"]] if fx["other_condition"] else [])) or None
            bi = s["basis_index"]
            c = s["index"]
            out.append({"row_label": row_label or (txt[0] if txt else ""), "col_label": head(c) or s["label"],
                        "compound": cpd, "is_blank": bool(blank), "conc_value": None if blank else conc_v,
                        "conc_unit": None if blank else unit,
                        "temperature_C": cond["T"] if cond["T"] is not None else fx["temperature_C"],
                        "duration_h": cond["t"] if cond["t"] is not None else fx["duration_h"],
                        "method": s["method"], "other_condition": other, "ie_percent": ie,
                        "basis_name": s["basis_name"],
                        "basis_value": cell_num(txt[bi]) if bi is not None and bi < len(txt) else None,
                        "ie_row": c if rows_ else r, "ie_col": r if rows_ else c, "value_type": s["value_type"]})
    return out


def chunked(slug, label, ti, p, hdr):
    """Haiku transcribes the table in parts of at most 40 values; the table and the plan are the cached prefix."""
    labels = p.get("row_labels") or []
    per = max(1, 40 // max(1, len(p.get("series") or [])))
    groups = [labels[i:i + per] for i in range(0, len(labels), per)] or [[]]
    kind = "xml" if ti["source"] == "xml" else "pdf"
    prefix = image_parts(ti["images"]) + [{"type": "text", "cache_control": {"type": "ephemeral"},
                                            "text": f"{ti['text']}\n\nPlan of the table:\n"
                                                    + json.dumps(p, ensure_ascii=False)}]
    entries, usage, notes = [], {"cost": 0.0, "cached": 0}, []
    for i, grp in enumerate(groups, 1):
        task = (f"Transcribe the values of these rows (part {i} of {len(groups)}): " + json.dumps(grp, ensure_ascii=False)
                if grp else "Transcribe all efficiency values of the table.")
        out = call(body(CHUNK_PROMPT, prefix + [{"type": "text", "text": task}], "part", CHUNK_SCHEMA[kind]), hdr)
        u = out["usage"] or {}
        usage["cost"] += float(u.get("cost") or 0)
        usage["cached"] += int((u.get("prompt_tokens_details") or {}).get("cached_tokens") or 0)
        q = out["parsed"] or {}
        entries += q.get("entries") or []
        if q.get("notes"):
            notes.append(q["notes"])
        if out["parsed"] is None:
            notes.append(f"part {i} failed: {out.get('error') or out.get('parse_error')}")
    vt = {re.sub(r"\W", "", s["label"].lower()): s["value_type"] for s in p.get("series") or []}
    for e in entries:
        e["value_type"] = vt.get(re.sub(r"\W", "", str(e.get("col_label") or "").lower()), "measured")
    return entries, usage, " | ".join(notes)


def extract_table(slug, label, hdr, reps=2):
    ti = table_input(slug, label)
    for k in range(1, reps + 1):
        pp = PL / f"{slug}__T{label}__{k}.json"
        out_p = TB / "results" / f"{slug}__T{label}__{k}.json"
        pj = json.loads(pp.read_text(encoding="utf-8")) if pp.exists() else {}
        p = pj.get("parsed")
        if ti is None or p is None:
            out_p.write_text(json.dumps({"slug": slug, "label": label, "rep": k, "error": "no table or no plan"}),
                             encoding="utf-8")
            continue
        if out_p.exists():
            old = json.loads(out_p.read_text(encoding="utf-8"))
            if (old.get("parsed") and old.get("plan_hash") == pj.get("hash") and old.get("route")
                    and (old["route"].endswith("chunks") or old.get("script") == SCRIPT)):
                continue
        usage, notes = {"cost": 0.0}, p.get("notes") or ""
        if ti["grid"] is not None and p["layout"] != "other" and (ti["source"] == "xml" or p["grid_ok"]):
            route = "xml-script" if ti["source"] == "xml" else "pdf-script"
            entries = script_entries(ti["grid"], p, ti["n_header"])
        else:
            route = "xml-chunks" if ti["source"] == "xml" else "pdf-chunks"
            entries, usage, cn = chunked(slug, label, ti, p, hdr)
            notes = " | ".join(x for x in (notes, cn) if x)
        out = {"slug": slug, "label": label, "rep": k, "model": MODEL, "route": route, "plan_hash": pj.get("hash"),
               "script": SCRIPT if route.endswith("script") else None,
               "n_images": 0 if ti["source"] == "xml" else len(ti["images"]), "usage": usage,
               # the plan's grid verdict counts only for a grid read from a PDF's text layer (an XML grid passed the
               # parser's own check, and the plan has nothing to compare it with)
               "parsed": {"table_found": p["table_found"], "grid_ok": p["grid_ok"] if route == "pdf-script" else None,
                          "grid_problems": p["grid_problems"], "n_values": sum(1 for e in entries if not e["is_blank"]),
                          "notes": notes, "entries": entries}}
        out_p.write_text(json.dumps(out, indent=1, ensure_ascii=False, default=str), encoding="utf-8")
        print(slug, label, k, route, "entries", out["parsed"]["n_values"], "cost", round(usage["cost"], 4), flush=True)


def extract(todo, workers=4):
    (TB / "results").mkdir(parents=True, exist_ok=True)
    t = pd.read_csv(todo, dtype=str, keep_default_na=False)
    hdr = {"Authorization": f"Bearer {api_key()}", "Content-Type": "application/json"}
    jobs = [(r.slug, r.label) for r in t.itertuples()]
    with ThreadPoolExecutor(workers) as ex:
        list(ex.map(lambda j: extract_table(j[0], j[1], hdr), jobs))


if __name__ == "__main__":
    a = sys.argv[1:]
    opt = {a[i]: a[i + 1] for i in range(len(a) - 1) if a[i].startswith("--")}
    pos = [x for i, x in enumerate(a) if not x.startswith("--") and (i == 0 or not a[i - 1].startswith("--"))]
    if len(pos) == 2 and pos[0] in ("plan", "extract"):
        {"plan": plan, "extract": extract}[pos[0]](pos[1], int(opt.get("--workers", 4)))
    else:
        print(__doc__)

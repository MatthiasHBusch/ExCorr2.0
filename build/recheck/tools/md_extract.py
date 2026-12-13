"""Extract corrosion-inhibition measurements from cached papers with a model on OpenRouter (Mendeley pilot).

    python -I -X utf8 tools/md_extract.py submit <run> <model> <slugs.txt> [--informed <pointers.json>] [--batch]
                                         [--text] [--effort low|medium|high|xhigh|max] [--workers 4] [--prompt v1|v2|v3]
    python -I -X utf8 tools/md_extract.py poll <run>

Every paper goes in whole (PDF as a file part, or the cached .txt/.html as text) with mendeley/EXTRACT_PROMPT.md;
the answer is JSON in a fixed schema (one entry per printed efficiency). `--informed` adds, per paper, the rows
another database lists for it (a JSON {slug: [rows]}), as pointers to check, never as values; without it the
model sees nothing but the paper ("blind"). Requests go directly (`--workers` in parallel); `--batch` would use
OpenRouter's Batch API (half price), but inline PDFs are not enabled in batch for this account, so batch runs need
`--text`: the PDF's text layer (PyMuPDF, page by page) instead of the PDF; papers
without a text layer are skipped there. Results: mendeley/runs/<run>/results/<slug>.json with the parsed answer and
the usage/cost OpenRouter reports.

The API key is read from the OPENROUTER_API_KEY line of the file .env at the root of the build tree and never printed. Requests go to
Anthropic only (`provider.only`, no fallbacks); batch data are kept 30 days by OpenRouter and not trained on.
"""
import base64
import functools
import json
import os
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import fitz
import requests

# PyMuPDF is not thread-safe: in worker threads its table finder failed or changed from run to run (37 of 40 tables
# got a grid sequentially, 6 in 6 threads; 30 Oct). Every PyMuPDF call that can run in a worker thread holds this.
FITZ = threading.RLock()


def fitz_locked(f):
    """A function that uses PyMuPDF, run under FITZ."""
    @functools.wraps(f)
    def g(*a, **k):
        with FITZ:
            return f(*a, **k)
    return g

HERE = Path(__file__).resolve().parent.parent
PAPERS = HERE.parent / "cache" / "papers"
ENV = HERE.parent / ".env"          # a file with the line OPENROUTER_API_KEY=...; not part of the repository
API = "https://openrouter.ai/api/v1"
# reasoning effort of every Haiku call of the miner (passes, context, plans, transcription, review, single-compound
# check); Haiku 5.5 takes low / medium / high / xhigh / max (medium until 30 Oct). MD_EFFORT sets another level.
# Thinking counts toward max_tokens, so the calls leave at least MAX_OUT for it.
EFFORT = os.environ.get("MD_EFFORT", "xhigh")
MAX_OUT = 64000


def effort_tag():
    """Added to the hashes of stored answers, so answers of another level are made again (none for medium, the
    level of the answers made before this setting)."""
    return [] if EFFORT == "medium" else [EFFORT]


# rate limits (429; the xhigh benchmark hit them with 6 workers), overload and server errors are waited out
RETRY = (429, 500, 502, 503, 504, 529)


def post(hdr, b, tries=6):
    """One chat completion; retries after 30 s, doubling up to 5 min, on the statuses above and on network errors.
    Returns the last response (or raises the last network error), as requests.post would."""
    wait = 30
    for k in range(tries):
        try:
            resp = requests.post(f"{API}/chat/completions", headers=hdr, json=b, timeout=1800)
        except requests.RequestException:
            if k == tries - 1:
                raise
        else:
            if resp.status_code not in RETRY or k == tries - 1:
                return resp
        time.sleep(wait)
        wait = min(2 * wait, 300)

# v1: one self-contained entry per measurement (run 1); v2: compounds listed once, large tables (> 40 values in
# one table, > 100 in the paper) only listed in `large_tables` for a separate transcription
# v3: a paper with more than 20 efficiency values returns only an `overview`
PROMPTS = {"v1": "EXTRACT_PROMPT.md", "v2": "EXTRACT_PROMPT_v2.md", "v3": "EXTRACT_PROMPT_v3.md"}
MAX_PDF = 19 * 2**20  # inline PDFs: 20 MiB per file in batch

METHODS = ["weight loss", "potentiodynamic polarization", "impedance", "linear polarization resistance",
           "H2 evolution", "electrochemical frequency modulation", "galvanostatic polarization",
           "cyclic polarization", "electrochemical noise", "thermometric", "other"]
NUM = {"type": ["number", "null"]}
STR = {"type": ["string", "null"]}
MEAS = {
    "type": "object", "additionalProperties": False,
    "properties": {
        "compound_label": {"type": "string"}, "compound_name": {"type": "string"},
        "compound_kind": {"type": "string", "enum": ["single_compound", "salt", "ionic_liquid", "mixture",
                                                     "plant_extract", "polymer", "nanomaterial", "commercial",
                                                     "other"]},
        "smiles": STR, "formula_printed": STR, "molar_mass_printed": NUM,
        "substrate_base": {"type": "string", "enum": ["Fe", "Al", "Mg", "Cu", "Zn", "Ni", "Ti", "Sn", "Pb",
                                                      "other"]},
        "substrate_label": {"type": "string"}, "electrolyte": STR,
        "method": {"type": "string", "enum": METHODS},
        "conc_value": NUM, "conc_unit": STR, "synergist": STR,
        "temperature_C": NUM, "duration_h": NUM, "pH": NUM,
        "ie_percent": {"type": "number"},
        "value_source": {"type": "string", "enum": ["table", "text", "figure"]},
        "locator": {"type": "string"},
        "inferred": {"type": "array", "items": {
            "type": "object", "additionalProperties": False,
            "properties": {"field": {"type": "string", "enum": ["temperature_C", "duration_h", "pH", "electrolyte",
                                                                "conc_value", "method", "smiles",
                                                                "substrate_label"]},
                           "reason": {"type": "string"}},
            "required": ["field", "reason"]}},
        "note": {"type": "string"},
    },
}
MEAS["required"] = list(MEAS["properties"])
CPD_KEYS = ["compound_label", "compound_name", "compound_kind", "smiles", "formula_printed", "molar_mass_printed"]
COMPOUND = {"type": "object", "additionalProperties": False,
            "properties": {"id": {"type": "string"}, **{k: MEAS["properties"][k] for k in CPD_KEYS}}}
COMPOUND["required"] = list(COMPOUND["properties"])
MEAS2 = {"type": "object", "additionalProperties": False,
         "properties": {"compound_id": {"type": "string"},
                        **{k: v for k, v in MEAS["properties"].items() if k not in CPD_KEYS}}}
MEAS2["required"] = list(MEAS2["properties"])
OVERVIEW = {"type": "object", "additionalProperties": False,
            "properties": {"n_values": {"type": "integer"}, "over_limit": {"type": "boolean"},
                           "sources": {"type": "array", "items": {
                               "type": "object", "additionalProperties": False,
                               "properties": {"locator": {"type": "string"}, "n_values": {"type": "integer"}},
                               "required": ["locator", "n_values"]}},
                           "methods": {"type": "array", "items": {"type": "string"}},
                           "substrates": {"type": "array", "items": {"type": "string"}},
                           "electrolytes": {"type": "array", "items": {"type": "string"}},
                           "conc_range": {"type": "string"}, "temperature_range": {"type": "string"},
                           "duration_range": {"type": "string"}}}
OVERVIEW["required"] = list(OVERVIEW["properties"])
LARGE = {"type": "object", "additionalProperties": False,
         "properties": {"locator": {"type": "string"}, "layout": {"type": "string"}, "n_values": {"type": "integer"}},
         "required": ["locator", "layout", "n_values"]}
POINTER = {"type": "object", "additionalProperties": False,
           "properties": {"id": {"type": "string"}, "in_paper": {"type": "boolean"},
                          "differs": {"type": "string"}},
           "required": ["id", "in_paper", "differs"]}


def schema(informed, version="v3"):
    props = {"doi_printed": STR, "title": {"type": "string"}, "is_inhibition_paper": {"type": "boolean"},
             "paper_notes": {"type": "string"}, "measurements": {"type": "array", "items": MEAS}}
    if version == "v2":
        props = {"doi_printed": STR, "title": {"type": "string"}, "is_inhibition_paper": {"type": "boolean"},
                 "paper_notes": {"type": "string"}, "large_tables": {"type": "array", "items": LARGE},
                 "compounds": {"type": "array", "items": COMPOUND},
                 "measurements": {"type": "array", "items": MEAS2}}
    if version == "v3":
        props = {"doi_printed": STR, "title": {"type": "string"}, "is_inhibition_paper": {"type": "boolean"},
                 "paper_notes": {"type": "string"}, "overview": OVERVIEW,
                 "compounds": {"type": "array", "items": COMPOUND},
                 "measurements": {"type": "array", "items": MEAS2}}
    if informed:
        props["pointer_check"] = {"type": "array", "items": POINTER}
    return {"type": "object", "additionalProperties": False, "properties": props, "required": list(props)}


def api_key():
    for line in ENV.read_text(encoding="utf-8").splitlines():
        if line.strip().startswith("OPENROUTER_API_KEY="):
            return line.split("=", 1)[1].strip().strip('"').strip("'")
    sys.exit(f"no OPENROUTER_API_KEY in {ENV}")


def paper_part(slug, text=False, prefer_xml=False):
    x = HERE / "mendeley" / "xml" / f"{slug}.txt"
    for ext in (".pdf", ".txt", ".html"):
        p = PAPERS / f"{slug}{ext}"
        if p.exists() and not (prefer_xml and x.exists()):
            break
    else:
        # Elsevier subscription papers: full text from the TDM API's XML (tools/md_xml.py), tables as grids
        if x.exists():
            return {"type": "text", "text": "<paper source=\"Elsevier full-text XML; tables as parsed grids, "
                                            "figures not included\">\n" + x.read_text(encoding="utf-8")
                                            + "\n</paper>"}, ""
        return None, "not cached"
    if p.suffix == ".pdf" and not text:
        # long papers (> 25 pages, about 100K tokens as a PDF, where Haiku's price rises 5x) and files over the
        # 19 MiB limit go as their text layer, if they have one
        with FITZ:
            doc = fitz.open(p)
            if doc.page_count > 25 or p.stat().st_size > MAX_PDF:
                if sum(len(pg.get_text()) for pg in doc) >= 3000:
                    text = True
    if p.suffix == ".pdf" and text:
        with FITZ:
            doc = fitz.open(p)
            pages = [f"[page {i}]\n" + pg.get_text("text", sort=True) for i, pg in enumerate(doc, 1)]
        if sum(len(x) for x in pages) < 3000:
            return None, "no text layer (scan)"
        return {"type": "text", "text": "<paper source=\"text layer of the PDF, tables may be flattened\">\n"
                                        + "\n".join(pages) + "\n</paper>"}, ""
    if p.suffix == ".pdf":
        b = p.read_bytes()
        if len(b) > MAX_PDF:
            return None, f"PDF {len(b) / 2**20:.1f} MiB > 19 MiB"
        return {"type": "file", "file": {"filename": "paper.pdf",
                                         "file_data": "data:application/pdf;base64," + base64.b64encode(b).decode()}}, ""
    text = p.read_text(encoding="utf-8", errors="replace")
    return {"type": "text", "text": f"<paper source=\"{p.name}\">\n{text}\n</paper>"}, ""


def body(slug, part, pointers, effort, version="v3"):
    task = "Extract the measurements of the attached paper as specified."
    if pointers is not None:
        task += ("\n\nAnother database lists the measurements below for this paper. They may be wrong or missing "
                 "from the paper. Extract the paper's own values as specified, independently of this list; in "
                 "addition, report for each listed id in `pointer_check` whether the paper contains that "
                 "measurement and, if so, what differs from the paper (empty string if nothing).\n"
                 + json.dumps(pointers, ensure_ascii=False))
    prompt = (HERE / "mendeley" / PROMPTS[version]).read_text(encoding="utf-8")
    b = {"messages": [{"role": "system", "content": prompt},
                      {"role": "user", "content": [part, {"type": "text", "text": task}]}],
         "max_tokens": 120000,  # run 1 used 48000 and cut one answer off
         "response_format": {"type": "json_schema", "json_schema": {"name": "extraction", "strict": True,
                                                                     "schema": schema(pointers is not None, version)}},
         "reasoning": {"effort": effort}}
    if part["type"] == "file":
        b["plugins"] = [{"id": "file-parser", "pdf": {"engine": "native"}}]
    return b


def submit(run, model, slugs_file, informed=None, sync=False, effort=EFFORT, text=False, workers=4,
           version="v3"):
    rd = HERE / "mendeley" / "runs" / run
    (rd / "results").mkdir(parents=True, exist_ok=True)
    slugs = [s.strip() for s in Path(slugs_file).read_text(encoding="utf-8").splitlines() if s.strip()]
    ptr = json.loads(Path(informed).read_text(encoding="utf-8")) if informed else None
    reqs, skipped = [], {}
    for s in slugs:
        # resumable: a paper whose answer this run already holds is not sent again
        done = rd / "results" / f"{s}.json"
        if sync and done.exists() and json.loads(done.read_text(encoding="utf-8")).get("parsed") is not None:
            skipped[s] = "done"
            continue
        part, why = paper_part(s, text)
        if part is None:
            skipped[s] = why
            continue
        # custom_id may only hold [A-Za-z0-9_-]; run.json maps it back to the slug
        reqs.append({"custom_id": f"p{len(reqs):04d}",
                     "body": body(s, part, (ptr or {}).get(s, []) if ptr is not None else None, effort, version)})
    ids = {r["custom_id"]: s for r, s in zip(reqs, [s for s in slugs if s not in skipped])}
    meta = {"run": run, "model": model, "mode": "informed" if ptr is not None else "blind", "effort": effort,
            "prompt": version,
            "sync": sync, "text": text, "ids": ids, "skipped": skipped, "submitted": time.strftime("%Y-%m-%d %H:%M:%S")}
    hdr = {"Authorization": f"Bearer {api_key()}", "Content-Type": "application/json"}
    if sync:
        def one(r):
            b = dict(r["body"], model=model, usage={"include": True},
                     provider={"only": ["anthropic"], "allow_fallbacks": False, "data_collection": "deny"})
            t0 = time.time()
            try:
                resp = post(hdr, b)
                save_result(rd, ids[r["custom_id"]], resp.status_code, resp.json() if resp.content else {},
                            time.time() - t0)
                print(ids[r["custom_id"]], resp.status_code, flush=True)
            except (requests.RequestException, ValueError) as e:
                save_result(rd, ids[r["custom_id"]], None, {"error": repr(e)}, time.time() - t0)
                print(ids[r["custom_id"]], "error", repr(e)[:200], flush=True)
        with ThreadPoolExecutor(workers) as ex:
            list(ex.map(one, reqs))
    else:
        # field order matters: everything before `requests` (OpenRouter reads the body as a stream)
        batch = {"endpoint": "/v1/chat/completions", "model": model,
                 "provider": {"only": ["anthropic"], "allow_fallbacks": False}, "requests": reqs}
        resp = requests.post(f"{API}/batches", headers=hdr, data=json.dumps(batch), timeout=900)
        meta["batch_status_code"] = resp.status_code
        out = resp.json() if resp.content else {}
        meta["batch"] = {k: out.get(k) for k in ("id", "status", "provider", "expires_at", "error")}
        print(resp.status_code, json.dumps(meta["batch"]))
    (rd / "run.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
    print(f"{len(reqs)} papers in the request, {len(skipped)} skipped {skipped}")


def save_result(rd, slug, status, resp, secs=None):
    out = {"slug": slug, "status": status, "seconds": secs, "usage": resp.get("usage"), "error": resp.get("error"),
           "parsed": None, "raw": None}
    try:
        msg = resp["choices"][0]["message"]
        out["finish_reason"] = resp["choices"][0].get("finish_reason")
        out["raw"] = msg.get("content")
        out["parsed"] = json.loads(msg["content"])
    except (KeyError, IndexError, TypeError, json.JSONDecodeError) as e:
        out["parse_error"] = repr(e)
    (rd / "results" / f"{slug}.json").write_text(json.dumps(out, indent=1, ensure_ascii=False), encoding="utf-8")


def poll(run):
    rd = HERE / "mendeley" / "runs" / run
    meta = json.loads((rd / "run.json").read_text(encoding="utf-8"))
    bid = meta["batch"]["id"]
    resp = requests.get(f"{API}/batches/{bid}", headers={"Authorization": f"Bearer {api_key()}"}, timeout=300)
    b = resp.json()
    print(b.get("status"), b.get("request_counts"), "provider", b.get("provider"), "error", b.get("error"))
    if b.get("status") in ("completed", "failed", "expired", "cancelled"):
        for r in b.get("results") or []:
            res = r.get("response") or {}
            save_result(rd, meta["ids"][r["custom_id"]], res.get("status_code"),
                        res.get("body") or {"error": r.get("error")})
        meta["batch_final"] = {k: b.get(k) for k in ("status", "request_counts", "usage", "provider", "error")}
        (rd / "run.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
        print("usage", json.dumps(b.get("usage")))


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "submit":
        opt = lambda k, d=None: a[a.index(k) + 1] if k in a else d
        submit(a[1], a[2], a[3], informed=opt("--informed"), sync="--batch" not in a, effort=opt("--effort", EFFORT),
               text="--text" in a, workers=int(opt("--workers", 4)), version=opt("--prompt", "v3"))
    elif a and a[0] == "poll":
        poll(a[1])
    else:
        sys.exit(__doc__)

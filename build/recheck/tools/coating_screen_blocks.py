"""Screen of the papers behind the blocks excorr_v1, excorr_added, cordata and mined_search for coatings, films
formed beforehand, concrete, vapour-phase tests, galvanic couples and coated substrates: counts words in the
paper's text (before its reference list) and writes mendeley/coating/blocks_screen.csv, one line per paper.
Read-only for the dataset.

    python -I -X utf8 tools/coating_screen_blocks.py
"""
import re
from pathlib import Path

import fitz
import pandas as pd

HERE = Path(__file__).resolve().parent.parent
AUDIT = HERE.parent
PAPERS = AUDIT / "cache" / "papers"
OUT = HERE / "mendeley" / "coating"
BLOCKS = ("excorr_v1", "excorr_added", "cordata", "mined_search")
WORDS = {"coat": r"\bcoatings?\b|\bcoated\b|\bprimer\b|sol-gel|\bpaint|\bpigment|conversion (coating|layer|film)|"
                 r"anodi[sz]ed|anodi[sz]ing",
         "sam": r"self-assembl|\bsams?\b|monolayer",
         "pretreat": r"pre-?treat|pre-?immers|pre-?film|pre-?formed|modified (electrode|surface|copper|steel)|"
                     r"film-covered|inhibitor-free",
         "concrete": r"\bconcrete\b|\bmortar\b|\brebars?\b|cement paste",
         "vapour": r"vapou?r[- ]phase|volatile corrosion|\bvci\b|\bvpi\b",
         "couple": r"galvanic(ally)? coupl|galvanic corrosion|galvanic current",
         "galvanised": r"galvani[sz]ed|tinplate|hot-dip|electrogalvan|zinc-coated"}
# a paper is a candidate where a word group is frequent enough to be a subject of the paper, not a passing mention
LIMIT = {"coat": 8, "sam": 4, "pretreat": 4, "concrete": 5, "vapour": 2, "couple": 3, "galvanised": 3}


def slug_of(doi):
    return re.sub(r"[/:]", "_", doi)


def text_of(slug):
    for s in (slug, slug.lower()):
        p = PAPERS / f"{s}.pdf"
        if p.exists():
            try:
                return "\n".join(pg.get_text() for pg in fitz.open(p)), "pdf"
            except Exception as e:   # a broken file is reported, not read
                return "", f"pdf error {type(e).__name__}"
        for ext in (".txt", ".html"):
            p = PAPERS / f"{s}{ext}"
            if p.exists():
                return p.read_text(encoding="utf-8", errors="replace"), ext[1:]
    return "", "no file"


def body(t):
    """The text before the reference list (journal names in the list would count as 'coating')."""
    m = list(re.finditer(r"\n\s*(references|literature cited|bibliography)\s*\n", t, re.I))
    return t[:m[-1].start()] if m and m[-1].start() > len(t) * 0.4 else t


def main():
    d = pd.read_parquet(AUDIT / "corrected" / "v2_0" / "excorr_v2_0.parquet",
                        columns=["source_block", "DOI", "References", "default_filter"])
    d = d[d.source_block.isin(BLOCKS) & (d.DOI.fillna("") != "")]
    rows = []
    for doi, g in d.groupby("DOI"):
        t, src = text_of(slug_of(doi))
        t = body(t).lower()
        n = {w: len(re.findall(p, t)) for w, p in WORDS.items()}
        hit = [w for w in WORDS if n[w] >= LIMIT[w]]
        rows.append(dict(DOI=doi, slug=slug_of(doi), blocks=";".join(sorted(set(g.source_block))), rows=len(g),
                         rows_default=int(g.default_filter.astype(bool).sum()), file=src, chars=len(t), **n,
                         candidate=";".join(hit), title=str(g.References.iloc[0] or "")[:160].replace("\n", " ")))
    s = pd.DataFrame(rows)
    OUT.mkdir(exist_ok=True)
    s.to_csv(OUT / "blocks_screen.csv", index=False, encoding="utf-8")
    c = s[s.candidate != ""]
    print(f"{len(s)} papers with a DOI, {int((s.chars < 2000).sum())} without usable text; candidates: {len(c)} papers, "
          f"{int(c['rows'].sum())} rows")
    print(c.candidate.str.split(";").explode().value_counts().to_dict())
    for b in BLOCKS:
        cb = c[c.blocks.str.contains(b)]
        print(f"  {b}: {len(cb)} papers, {int(cb['rows'].sum())} rows")


if __name__ == "__main__":
    main()

"""Batches of the Mendeley papers for the miner at the current settings (xhigh, from 30 Oct): a fresh dataset over
every cached paper, drawn at random from the papers not in an earlier batch of the same series.

    python -I -X utf8 tools/md_batches.py next <series> [--size 200] [--seed 20261030]   -> mendeley/batch_<series>NN_slugs.txt
    python -I -X utf8 tools/md_batches.py status <series>

A paper counts as cached when the paper cache holds its PDF / text / HTML or mendeley/xml holds its Elsevier XML. The
fetch sessions keep adding papers, so each `next` draws from what is cached at that moment.
"""
import random
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from md_extract import HERE, PAPERS  # noqa: E402
from md_mendeley import SCREEN  # noqa: E402

MD = HERE / "mendeley"


def cached():
    plan = pd.read_csv(SCREEN / "fetch_plan.csv")
    files = {p.stem for p in PAPERS.iterdir() if p.suffix in (".pdf", ".txt", ".html")}
    xml = {p.stem for p in (MD / "xml").glob("*.txt")}
    return plan[plan.slug.isin(files | xml)].assign(xml=lambda d: d.slug.isin(xml))


def batches(series):
    out = {}
    for f in sorted(MD.glob(f"batch_{series}[0-9][0-9]_slugs.txt")):
        out[re.search(r"batch_(.+)_slugs", f.name).group(1)] = f.read_text(encoding="utf-8").split()
    return out


def next_batch(series, size=200, seed=20261030):
    have = batches(series)
    used = {s for v in have.values() for s in v}
    c = cached()
    pool = sorted(set(c.slug) - used)
    name = f"{series}{len(have) + 1:02d}"
    pick = sorted(random.Random(f"{seed}-{name}").sample(pool, min(size, len(pool))))
    (MD / f"batch_{name}_slugs.txt").write_text("\n".join(pick) + "\n", encoding="utf-8", newline="\n")
    x = c.set_index("slug").loc[pick]
    print(f"{name}: {len(pick)} papers ({int(x.xml.sum())} XML, {len(pick) - int(x.xml.sum())} PDF/text); "
          f"{len(pool) - len(pick)} cached papers left for later batches")
    print(name)


def status(series):
    c = cached()
    have = batches(series)
    n = sum(len(v) for v in have.values())
    print(f"{len(have)} batches, {n} papers; cached {len(c)}, not yet in a batch {len(set(c.slug) - {s for v in have.values() for s in v})}")
    for b, v in have.items():
        done = (MD / "reports" / f"stats_{b}.txt").exists()
        print(f"  {b}: {len(v)} papers, {'reports built' if done else 'not finished'}")


if __name__ == "__main__":
    a = sys.argv[1:]
    opt = lambda k, d: type(d)(a[a.index(k) + 1]) if k in a else d  # noqa: E731
    if a and a[0] == "next":
        next_batch(a[1], opt("--size", 200), opt("--seed", 20261030))
    elif a and a[0] == "status":
        status(a[1])
    else:
        print(__doc__)

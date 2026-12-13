"""D3: ExCorr 1, CORDATA and Gong et al. against ExCorr 2.0 on the steel test set.

    python c_compare.py --set excorr1|cordata|mendeley --split steeltest [--newcomp] --reps 0-19 --models sar  (the fits)
    python g_compare.py                                                                              (this report)

The fits (c_compare.py, split steeltest): the same model (LightGBM, compact description, models.LGBM, seed = rep)
trained on each arm's rows as c_compare.py defines them, with every row of the 10 test papers' groups and every source
row that stands for a test paper (twins, DOI / title / value links: the blocking rules of the paper split) left out;
truth is always the value of ExCorr 2.0. Arms per set: see c_compare.py (e.g. "released" = ExCorr 1 as released,
"cordata, all", "mendeley, all papers" = as published; "v2" = all development rows of ExCorr 2.0).
This report scores every arm on the 684 test rows (score.CellScorer), the differences
"v2 - arm" with the paired paper bootstrap, and counts how many test papers (and rows) each collection also holds
(c_compare subsets in_source_papers: rows of 2.0 in papers the collection links to; in_both: rows of which the
collection holds the measurement).
Writes results/g_compare.csv, g_compare_diff.csv, g_compare_overlap.csv, section D3 of results/g_numbers.txt.
"""
import numpy as np
import pandas as pd

import g_common as gc
import score
from data import CACHE

SETS = {"excorr1": "ExCorr 1", "cordata": "CORDATA", "mendeley": "Gong et al."}
PUBLISHED = {"excorr1": "released", "cordata": "cordata, all", "mendeley": "mendeley, all papers"}

VARIANTS = {"steeltest-newcomp": "new paper and new compounds", "steeltest": "new paper"}   # headline first

if __name__ == "__main__":
    d, m, S = gc.ctx()
    test = m["test"]
    rows, diffs, overlap, txt = [], [], [], []
    txt.append("HEADLINE: [new paper and new compounds] (every row of a test compound, by compound key or InChIKey skeleton, "
               "left out of every arm's training); comparison: [new paper]. Differences on matched seeds, papers and seeds resampled.")
    for st, name in SETS.items():
        for vkey, vlab in VARIANTS.items():
            files = sorted((CACHE / "c_pred").glob(f"{st}__{vkey}__sar__rep*.parquet"))
            if not files:        # a missing set stops the report
                raise SystemExit(f"g_compare: {name} [{vlab}]: no c_compare.py files")
            import reps         # exactly repetitions 0..N-1 (the glob takes every file in the folder)
            reps.expect([int(f.stem.split("rep")[-1]) for f in files], reps.N_REPS, f"g_compare: {st} [{vlab}]")
            P = {}
            for f in files:
                rep = int(f.stem.split("rep")[-1])
                t = pd.read_parquet(f)
                assert (t.sample_id.to_numpy() == d.sample_id.to_numpy()).all()
                for c in [c for c in t.columns if c.startswith("sar|") and "[source" not in c]:
                    P.setdefault(c[4:], {})[rep] = t[c].to_numpy(float)
                sub = {k: t[k].to_numpy(bool) for k in ("in_both", "in_source_papers") if k in t}
            for a, p in P.items():
                s_ = S.summary(p, f"{name}: {a} [{vlab}]")
                s_.update(set=name, train_arm=a, variant=vlab)
                rows.append(s_)
            for a in P:
                if a != "v2":
                    diffs.append({**S.compare(P["v2"], P[a], f"{name}: v2 [{vlab}]", f"{name}: {a} [{vlab}]"), "set": name, "variant": vlab})
            if vkey == "steeltest":
                ov = {"set": name}
                for k, v in sub.items():
                    ov[f"test_rows_{k}"] = int((v & test).sum())
                    ov[f"test_papers_{k}"] = int(len(np.unique(m["paper"][v & test])))
                overlap.append(ov)
                txt.append(f"{name}: the collection holds {ov.get('test_papers_in_source_papers', 'n/a')} of the 10 test papers "
                           f"({ov.get('test_rows_in_source_papers')} of 684 rows in these papers; the measurement itself for "
                           f"{ov.get('test_rows_in_both')} rows); none of these rows is trained on in any arm")
            pub = PUBLISHED[st]
            a_ = next(r for r in rows if r["arm"] == f"{name}: {pub} [{vlab}]")
            b_ = next(r for r in rows if r["arm"] == f"{name}: v2 [{vlab}]")
            dd = next(x for x in diffs if x["ref"] == f"{name}: {pub} [{vlab}]")
            txt.append(f"  [{vlab}] ({len(files)} seeds)")
            for lab, r in ((f"as published ({pub})", a_), ("ExCorr 2.0 (v2)", b_)):
                txt.append(f"    {lab}: R2c {score.fmt(r, 'r2c', 'all')} | pairs {score.fmt(r, 'pairs', 'all')}")
            txt.append(f"    v2 - as published (matched seeds {dd['seeds_matched']}): " + "; ".join(
                f"{mm} {dd[f'd_{mm}_all']:+.3f} [{dd[f'd_{mm}_all_lo']:+.3f}, {dd[f'd_{mm}_all_hi']:+.3f}]" for mm in ("r2c", "pairs")))
            txt.append("    other arms (R2c / pairs): " + "; ".join(f"{r['train_arm']} {r['r2c_all']:.3f} / {r['pairs_all']:.3f}"
                                                              for r in rows if r.get("set") == name and r.get("variant") == vlab))
    gc.write(rows, "g_compare.csv")
    gc.write(diffs, "g_compare_diff.csv")
    gc.write(overlap, "g_compare_overlap.csv")
    gc.append_numbers("D3 earlier collections on the steel test set (g_compare.py)", "\n".join(txt))
    print("\n".join(txt))

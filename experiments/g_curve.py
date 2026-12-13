"""Both training variants: the paper split "new paper and new compounds" = the same
nested paper groups, with the rows of the test compounds (split.masks dev_newcomp) removed from each subsample
(files cache/g_pred/curve_newcomp__*); "new paper" = the same groups with those rows kept (files curve__*). g_curve_diff.csv: paper
split minus new paper per share on matched draws.

D4: learning curve of the main model over the number of training papers, scored on the steel test set.

    python g_curve.py [--draws 20]

Training sets: nested subsamples of the development paper groups (d.paper_group of the development rows, split.masks):
draw r orders the groups by default_rng(3000 + r).permutation; the training set of share s is the first round(s * n)
groups (all metals; every row of a chosen group). Shares 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0. Model: the main model
(LightGBM, compact, models.LGBM), seed = r. What is reported is the course over the size (the score per share with its
paper-bootstrap interval, mean over draws); differences between neighbouring shares are not tested.
Writes results/g_curve.csv, cache/g_pred/curve__*.parquet, section D4 of results/g_numbers.txt.
"""
import numpy as np

import g_common as gc
import score
from g_common import agg

import reps  # noqa: E402
DRAWS = int(gc.arg("--draws", reps.N_REPS))      # default from reps.N_REPS (20)
SHARES = [0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0]

VARIANTS = [("new paper and new compounds", "curve_newcomp__"), ("new paper", "curve__")]    # headline first

if __name__ == "__main__":
    d, m, S = gc.ctx()
    y = d.y.to_numpy(float)
    test, dev, devn = m["test"], m["dev"], m["dev_newcomp"]
    pg = d.paper_group.astype(str).to_numpy()
    groups = np.array(sorted(np.unique(pg[dev])))
    X = gc.X_compact(d)
    O = {v: {s: [] for s in SHARES} for v, _ in VARIANTS}
    info = {v: {s: [] for s in SHARES} for v, _ in VARIANTS}
    for r in range(DRAWS):
        order = np.random.default_rng(3000 + r).permutation(groups)
        for s in SHARES:
            chosen = order[:int(round(s * len(groups)))]
            for v, pre in VARIANTS:
                # the same paper groups in both variants; the headline also drops the rows of the test compounds
                train = (devn if v.endswith("compounds") else dev) & np.isin(pg, chosen)
                q = gc.cached(d, f"{pre}share{int(round(100 * s))}__draw{r}", lambda: (test, gc.fit_predict(X, y, train, test, r)))
                O[v][s].append(S.per_unit(q))
                info[v][s].append((len(chosen), int(train.sum()), int((train & (m["family"] == "steel")).sum())))
        gc.log(f"curve draw {r} done")
    rows = []
    for v, _ in VARIANTS:
        for s in SHARES:
            a = agg(S, O[v][s], f"share {s:g} [{v}]")
            a.update({"variant": v, "share": s, "paper_groups": float(np.mean([i[0] for i in info[v][s]])),
                      "train_rows": float(np.mean([i[1] for i in info[v][s]])),
                      "train_rows_steel": float(np.mean([i[2] for i in info[v][s]]))})
            rows.append(a)
    diffs = [{"share": s, **gc.compare_units(S, O[VARIANTS[0][0]][s], O[VARIANTS[1][0]][s], f"share {s:g} headline", f"share {s:g} new paper")}
             for s in SHARES]
    gc.write(rows, "g_curve.csv")
    gc.write(diffs, "g_curve_diff.csv")
    txt = [f"LEARNING CURVE, {DRAWS} draws (nested subsamples of the {len(groups)} development paper groups), main model, both "
           "training variants (headline first; the same paper groups, the headline also without the rows of the test compounds); "
           "95 % bootstrap of papers and draws (mean over draws). The course over the size is the result; steps are not tested."]
    for v, _ in VARIANTS:
        txt.append(f"[{v}]")
        for a in [r for r in rows if r["variant"] == v]:
            txt.append(f"  share {a['share']:<4g} ({a['paper_groups']:.0f} groups, {a['train_rows']:.0f} rows, steel {a['train_rows_steel']:.0f}): "
                       f"R2c {score.fmt(a, 'r2c', 'all')} | pairs {score.fmt(a, 'pairs', 'all')}")
    txt.append("headline minus new paper per share (matched draws): " + "; ".join(
        f"{x['share']:g}: R2c {x['d_r2c_all']:+.3f} [{x['d_r2c_all_lo']:+.3f}, {x['d_r2c_all_hi']:+.3f}]" for x in diffs))
    gc.append_numbers("D4 learning curve (g_curve.py)", "\n".join(txt))
    print("\n".join(txt))

"""D1: the main model on the steel test set, with the baselines.

    python g_main.py [--seeds 20]          (default reps.N_REPS = 20)

Test set: the 10 test papers, 684 rows; cap of the target IE 99.99 (data.IE_CAP).
Two training variants:
    new paper and new compounds   paper split. All development rows except the rows of every test compound (same compound
                                  key or InChIKey skeleton; split.masks dev_newcomp: 442 rows of 67 papers removed)
    new paper                     comparison. All development rows (split by paper only: 12 of the 78 test compounds,
                                  171 of the 684 test rows, also occur in development papers)
Arms per variant (LightGBM, models.LGBM; one fit per seed):
    compact               main model: compact description (sar.py) + active_metal + conditions + material base+comp,
                          trained on the rows of all metals
    conditions only       the same without the molecule
    compact, steel only   trained on the steel-family rows only (do the other metals help?)
    conditions only, steel only
Baselines (no training; slope fitted on development rows): heavy atoms, molar mass of the parent as the prediction.
Also: the "new paper" model scored separately on the test rows of compounds seen / not seen in its training
(split.masks seen; cells restricted to these rows, a cell needs >= 2 compounds among them).
Scores: score.CellScorer on the test rows (10 papers), 2,000 bootstrap draws of papers and seeds; differences on
matched seeds. Writes results/g_main.csv, g_main_diff.csv, g_main_papers.csv, g_main_variance_shares.csv,
g_main_seen.csv, cache/g_pred/main__*.parquet, section D1 of results/g_numbers.txt.
"""
import numpy as np

import data
import g_common as gc
import score

import reps  # noqa: E402
SEEDS = int(gc.arg("--seeds", reps.N_REPS))      # default from reps.N_REPS (20)
NEW, OLD = "new paper and new compounds", "new paper"

if __name__ == "__main__":
    d, m, S = gc.ctx()
    y = d.y.to_numpy(float)
    test, dev, devn = m["test"], m["dev"], m["dev_newcomp"]
    steel = m["family"] == "steel"
    gc.log(f"test rows {test.sum()}, development rows {dev.sum()}, without test compounds {devn.sum()}; counts {S.counts()}")
    X = {"compact": gc.X_compact(d), "cond": gc.X_cond(d)}
    P = {}
    for var, tr0, tag in ((NEW, devn, "newcomp__"), (OLD, dev, "")):
        for arm, xk, tr in (("compact", "compact", tr0), ("conditions only", "cond", tr0),
                            ("compact, steel only", "compact", tr0 & steel), ("conditions only, steel only", "cond", tr0 & steel)):
            key = arm.replace(", ", "_").replace(" ", "_")
            P[f"{arm} [{var}]"] = {s: gc.cached(d, f"main__{tag}{key}__seed{s}", lambda: (test, gc.fit_predict(X[xk], y, tr, test, s)))
                                   for s in range(SEEDS)}
            gc.log(f"{arm} [{var}]: {SEEDS} seeds")
    slopes = {}
    for w in ("heavy atoms", "molar mass"):
        # the slope of a paper-split comparison is fitted on the paper-split training rows (dev_newcomp), that of a
        # "new paper" comparison on dev
        for var, tr0 in ((NEW, devn), (OLD, dev)):
            raw, scaled, b = score.size_prediction(d, w, tr0)
            slopes[f"{w} [{var}]"] = b
            P[f"{w} (scaled) [{var}]"] = {0: scaled}
        P[f"{w} (raw)"] = {0: raw}
    rows = [S.summary(P[a], a) for a in P]
    for r in rows:
        if r["arm"].endswith("(raw)"):       # the raw count / mass: only the pair share is meaningful
            for k in [k for k in r if k.startswith(("r2", "mae"))]:
                r[k] = np.nan
    gc.write(rows, "g_main.csv")
    diffs = []
    for var in (NEW, OLD):
        c = f"compact [{var}]"
        for r in (f"conditions only [{var}]", f"compact, steel only [{var}]", f"heavy atoms (scaled) [{var}]", f"molar mass (scaled) [{var}]"):
            diffs.append(S.compare(P[c], P[r], c, r))
        diffs.append(S.compare(P[f"compact, steel only [{var}]"], P[f"conditions only, steel only [{var}]"],
                               f"compact, steel only [{var}]", f"conditions only, steel only [{var}]"))
    diffs.append(S.compare(P[f"compact [{NEW}]"], P[f"compact [{OLD}]"], f"compact [{NEW}]", f"compact [{OLD}]"))
    gc.write(diffs, "g_main_diff.csv")
    # the "new paper" model on test rows of compounds seen / not seen in its training
    seen_rows, seen_txt = [], []
    for lab, rows_ in (("seen", test & m["seen"]), ("not seen", test & ~m["seen"])):
        Ss = score.CellScorer(d, rows_)
        c = Ss.counts()["all"]
        for a in (f"compact [{OLD}]", f"conditions only [{OLD}]", f"compact [{NEW}]", "heavy atoms (raw)"):
            r = Ss.summary(P[a], a)
            r.update(subset=f"test rows of compounds {lab} in the development rows", **{f"n_{k}": v for k, v in c.items()})
            seen_rows.append(r)
        g = {r["arm"]: r for r in seen_rows if r["subset"].endswith(f"{lab} in the development rows")}
        seen_txt.append(f"  compounds {lab}: {c['rows']} rows, {c['rows_in_cells']} in {c['cells']} cells of {c['papers']} papers, "
                        f"{c['pairs']} pairs; compact [new paper] R2c {score.fmt(g[f'compact [{OLD}]'], 'r2c', 'all')}, pairs "
                        f"{score.fmt(g[f'compact [{OLD}]'], 'pairs', 'all')}; conditions only R2c {g[f'conditions only [{OLD}]']['r2c_all']:.3f}; "
                        f"compact [new paper and new compounds] R2c {g[f'compact [{NEW}]']['r2c_all']:.3f}, pairs {g[f'compact [{NEW}]']['pairs_all']:.3f}; "
                        f"heavy atoms pairs {g['heavy atoms (raw)']['pairs_all']:.3f}")
    gc.write(seen_rows, "g_main_seen.csv")
    # per paper (point values, mean over seeds)
    per = []
    for a in (f"compact [{NEW}]", f"compact [{OLD}]", f"conditions only [{NEW}]", "heavy atoms (raw)", f"heavy atoms (scaled) [{NEW}]"):
        O = [S.per_unit(P[a][s]) for s in sorted(P[a])]
        for i, u in enumerate(S.units):
            o = {k: np.mean([x[k][i] for x in O]) for k in O[0]}
            per.append({"arm": a, "paper": S.upaper[i], "rows": o["n"], "rows_in_cells": o["rows_in_cells"],
                        "pairs_n": o["npairs"], "r2c": 1 - o["sse"] / o["sst"] if o["sst"] > 0 else np.nan,
                        "pairs": o["right"] / o["npairs"] if o["npairs"] > 0 else np.nan, "mae": o["ae"] / o["n"]})
    gc.write(per, "g_main_papers.csv")
    # share of the test set's within-cell variance (SST inside cells, IP) and of its pairs per paper
    o = S.per_unit(P[f"compact [{NEW}]"][0])
    ie = d.IE.to_numpy(float)
    share = sorted([{"paper": S.upaper[i], "sst_share": o["sst"][i] / o["sst"].sum(), "pairs_share": o["npairs"][i] / o["npairs"].sum(),
                     "rows_in_cells": int(o["rows_in_cells"][i]),
                     "accelerator_rows": int(((m["paper"] == S.upaper[i]) & test & (ie < 0)).sum()),
                     "capped_rows": int(((m["paper"] == S.upaper[i]) & test & (ie > data.IE_CAP)).sum()),
                     "min_IE": float(ie[(m["paper"] == S.upaper[i]) & test].min())} for i in range(S.nu)], key=lambda r: -r["sst_share"])
    gc.write(share, "g_main_variance_shares.csv")
    vs = [f"Share of the test set's within-cell variance (SST inside cells, IP scale, cap {data.IE_CAP:g}) and of its pairs per test paper "
          "(all 10, largest first; g_main_variance_shares.csv); pooled R2 inside cells and pair shares lean on the first ones:"]
    vs += [f"  {r['paper']}: SST {r['sst_share']:.1%}, pairs {r['pairs_share']:.1%}, {r['rows_in_cells']} rows in cells, "
           f"accelerator rows {r['accelerator_rows']} (min IE {r['min_IE']:.0f} %)" for r in share]
    txt = [f"test set: {S.counts()['all']}; training: new paper {dev.sum()} rows, new paper and new compounds {devn.sum()} rows "
           f"({(dev & ~devn).sum()} rows of the test compounds removed); test rows of compounds seen in development {int((test & m['seen']).sum())}",
           f"HEADLINE: [{NEW}]; comparison: [{OLD}].",
           f"slopes of the size baselines (IP per unit, fitted inside the cells of the training rows of each variant): "
           + ", ".join(f"{k} {v:.4g}" for k, v in slopes.items()), "",
           *vs, "", gc.table_text(rows), "",
           "Paired differences (matched seeds; 95 % bootstrap of papers and seeds; baselines are deterministic):"]
    for t in diffs:
        txt.append(f"{t['arm']} - {t['ref']} (seeds {t['seeds_arm']} / {t['seeds_ref']}): " + "; ".join(
            f"{mm} {t[f'd_{mm}_all']:+.3f} [{t[f'd_{mm}_all_lo']:+.3f}, {t[f'd_{mm}_all_hi']:+.3f}]" for mm in ("r2c", "pairs")))
    txt += ["", "The [new paper] model on the test rows of compounds seen / not seen in its training (cells restricted):", *seen_txt]
    gc.append_numbers("D1 main model and baselines (g_main.py)", "\n".join(txt))
    print("\n".join(txt))

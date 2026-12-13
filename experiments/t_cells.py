"""Second CV variant: "new paper and new compounds" = the same folds, every
training row whose compound key or InChIKey skeleton occurs in the held-out fold removed (newcomp_cv; fits in
cache/t_pred/); per family both variants, the paired difference and the rows a fold loses.

Transfer chapter: the molecule effect inside cells per analysis family, from the paper cross-validation over the
development rows.

    python fm_run.py --split study --arm lgbm_sar --rep R      (R = 0..19, reps.N_REPS; also lgbm_cond; the fits)
    python t_cells.py                                          (this report)

One model on all metals (the main model: LightGBM, compact, material base+comp), 5 folds over the development paper
groups (fm_run.py: split.masks dev; the paper groups of the 10 steel test papers are in no fold and no training set),
every development row predicted once per repetition (reps.N_REPS = 20 repetitions of both CV variants; the reader
stops unless it finds exactly repetitions 0..19 of the study files). Scored with score.CellScorer, groups = analysis families
(fam.family_of; "other metals" scored separately and not in "all"): R2 inside cells, pairs in the right order
(pooled and mean over papers), and as extras R2 with the level and MAE (IP) per family. Baselines: conditions only
(lgbm_cond), heavy atoms / molar mass as the prediction (score.size_prediction, slope fitted inside the training folds).
Intervals: bootstrap of papers (inside each family, 2,000 draws) and repetitions; differences paired (same paper weights and repetition indices for both arms).
Writes results/t_cells.csv, t_cells_diff.csv, t_numbers.txt (section "cells per family").
"""
import numpy as np
import sys

import pandas as pd

import fam
import score
import reps
import split as tsplit
from data import CACHE, RESULTS, load

ARMS = {"compact (lgbm_sar)": "lgbm_sar", "conditions only (lgbm_cond)": "lgbm_cond"}


def preds(d, arm):
    out = {}
    for f in sorted((CACHE / "fm_pred").glob(f"study__{arm}__rep*.parquet")):
        if "quick" in f.stem:
            continue
        t = pd.read_parquet(f).set_index("sample_id").pred
        out[int(f.stem.split("rep")[-1])] = t.reindex(d.sample_id).to_numpy(float)
    reps.expect(out, reps.N_REPS, f"t_cells: study__{arm}")       # glob, so exactly 0..N-1 required
    return out

NEW = "new paper and new compounds"
TPRED = CACHE / "t_pred"
REPS_NEW = int(sys.argv[sys.argv.index("--reps-new") + 1]) if "--reps-new" in sys.argv else reps.N_REPS


def newcomp_cv(d, m, arm, X, rep):
    """Paper CV of fm_run.py --split study (the same folds, read from its file), with every training row whose compound
    key or InChIKey skeleton occurs in the held-out fold removed ("new paper and new compounds"
    inside the CV). LightGBM models.LGBM, seed = rep, as fm_run. Returns (prediction, rows lost per fold)."""
    import g_common as gc
    TPRED.mkdir(parents=True, exist_ok=True)
    f = TPRED / f"study_newcomp__{arm}__rep{rep}.parquet"
    ref = pd.read_parquet(CACHE / "fm_pred" / f"study__{arm}__rep{rep}.parquet").set_index("sample_id").fold
    fold = ref.reindex(d.sample_id).fillna(-2).astype(int).to_numpy()
    c, k = d.compound.astype(str).to_numpy(), d.inchikey_skeleton.astype(str).to_numpy()
    lost = []
    for j in range(5):
        te = fold == j
        drop = (fold >= 0) & (fold != j) & (np.isin(c, np.unique(c[te])) | np.isin(k, np.unique(k[te])))
        lost.append(int(drop.sum()))
    if f.exists():
        t = pd.read_parquet(f).set_index("sample_id").pred
        return t.reindex(d.sample_id).to_numpy(float), lost
    y = d.y.to_numpy(float)
    pred = np.full(len(d), np.nan)
    for j in range(5):
        te = fold == j
        tr = (fold >= 0) & (fold != j) & ~(np.isin(c, np.unique(c[te])) | np.isin(k, np.unique(k[te])))
        assert not (tr & m["blocked"]).any()
        pred[te] = gc.fit_predict(X, y, tr, te, rep)
    import data
    data.write_atomic(f, lambda t: pd.DataFrame({"sample_id": d.sample_id.to_numpy()[fold >= 0], "fold": fold[fold >= 0],
                                                 "pred": pred[fold >= 0]}).to_parquet(t, index=False))
    print(f"  {arm} rep {rep}: new-compound CV written; rows lost per fold {lost}", flush=True)
    return pred, lost


def section(name, text):
    f = RESULTS / "t_numbers.txt"
    old = f.read_text(encoding="utf-8") if f.exists() else ""
    parts = [p for p in old.split("\n## ") if p.strip() and not p.startswith(name) and not p.startswith("Transfer")]
    f.write_text("Transfer chapter numbers (development rows, target IP, material base+comp). Intervals: 95 %, 2,000 bootstrap draws; papers and seeds (draws, repetitions) resampled. Differences are PAIRED: matched seeds, the same paper weights and the same seed indices for both arms in every draw; a deterministic baseline is used as is.\n\n## "
                 + "\n## ".join(parts + [name + "\n" + text]) + "\n", encoding="utf-8")


if __name__ == "__main__":
    d = load()
    m = tsplit.masks(d)
    G = m["family"]
    P = {a: preds(d, k) for a, k in ARMS.items()}
    have = np.ones(len(d), bool)
    for p in P.values():
        assert p, "no fm_pred study predictions: run fm_run.py --split study first"
        for v in p.values():
            have &= np.isfinite(v)
    assert not (have & m["blocked"]).any(), "predictions on rows of the steel test papers' groups"
    rows9 = have & m["dev"] & np.isin(G, fam.AGG)
    S = score.CellScorer(d, rows9, group=G)
    So = score.CellScorer(d, have & m["dev"] & (G == "other"), group=G)
    # the slope of the size baselines is fitted inside the training folds of each repetition (not on all rows)
    for a in ("heavy atoms", "molar mass"):
        P[f"{a} (scaled)"] = {}
        for r in P["compact (lgbm_sar)"]:
            fold = pd.read_parquet(CACHE / "fm_pred" / f"study__lgbm_sar__rep{r}.parquet").set_index("sample_id").fold
            fold = fold.reindex(d.sample_id).fillna(-2).astype(int).to_numpy()
            p = np.full(len(d), np.nan)
            for j in range(5):
                raw, _, bj = score.size_prediction(d, a, (fold >= 0) & (fold != j))
                p[fold == j] = bj * raw[fold == j]
            P[f"{a} (scaled)"][r] = p
    import g_common as gc
    XA = {"lgbm_sar": gc.X_compact(d), "lgbm_cond": gc.X_cond(d)}
    LOST = []
    for lab, arm in (("compact", "lgbm_sar"), ("conditions only", "lgbm_cond")):
        P[f"{lab} [{NEW}]"] = {}
        for r in range(REPS_NEW):
            p, lost = newcomp_cv(d, m, arm, XA[arm], r)
            assert np.isfinite(p[rows9]).all()
            P[f"{lab} [{NEW}]"][r] = p
            if arm == "lgbm_sar":
                LOST += lost
    out, diffs = [], []
    for sc, lab in ((S, "nine families"), (So, "other metals")):
        for a, p in P.items():
            out.append({**sc.summary(p, a), "scope": lab})
        diffs.append({**sc.compare(P["compact (lgbm_sar)"], P["conditions only (lgbm_cond)"], "compact", "conditions only"), "scope": lab})
        diffs.append({**sc.compare(P["compact (lgbm_sar)"], P["heavy atoms (scaled)"], "compact", "heavy atoms (scaled)"), "scope": lab})
        diffs.append({**sc.compare(P[f"compact [{NEW}]"], P[f"conditions only [{NEW}]"], "compact [new]", "conditions only [new]"), "scope": lab})
        diffs.append({**sc.compare(P[f"compact [{NEW}]"], P["compact (lgbm_sar)"], "compact [new]", "compact [new paper]"), "scope": lab})
    pd.DataFrame(out).to_csv(RESULTS / "t_cells.csv", index=False, float_format="%.5g")
    pd.DataFrame(diffs).to_csv(RESULTS / "t_cells_diff.csv", index=False, float_format="%.5g")
    cnt = {**S.counts(), **{k: v for k, v in So.counts().items() if k != "all"}}
    L = [f"Paper CV over the development rows, {len(P['compact (lgbm_sar)'])} repetitions; 95 % bootstrap of papers (inside "
         "each family) and repetitions; differences on matched repetitions. Pairs: row pairs of different compounds inside a cell (score.py).",
         "family: rows in cells / cells / pairs / papers with scored cells; compact R2c [CI], pairs [CI]; conditions only R2c, pairs; "
         "heavy atoms pairs; compact - conditions only R2c [CI]; extras: compact R2 with level, MAE (IP)"]
    get = {(r["scope"], r["arm"]): r for r in out}
    dd = {(r["scope"], r["ref"]): r for r in diffs}
    for g in fam.AGG + ["all", "other"]:
        scope = "other metals" if g == "other" else "nine families"
        c, s, k, h = cnt[g], get[(scope, "compact (lgbm_sar)")], get[(scope, "conditions only (lgbm_cond)")], get[(scope, "heavy atoms (scaled)")]
        x = dd[(scope, "conditions only")]
        L.append(f"{fam.SHORT.get(g, g):16s} {c['rows_in_cells']:6d} / {c['cells']:5d} / {c['pairs']:6d} / {c['papers']:4d}; "
                 f"R2c {score.fmt(s, 'r2c', g)}, pairs {score.fmt(s, 'pairs', g)}; cond {k[f'r2c_{g}']:.3f}, {k[f'pairs_{g}']:.3f}; "
                 f"HA pairs {h[f'pairs_{g}']:.3f}; d {x[f'd_r2c_{g}']:+.3f} [{x[f'd_r2c_{g}_lo']:+.3f}, {x[f'd_r2c_{g}_hi']:+.3f}]; "
                 f"R2 {s[f'r2_{g}']:.3f}, MAE {s[f'mae_{g}']:.3f}")
    sn = get[("nine families", f"compact [{NEW}]")]
    xs = dd[("nine families", "compact [new paper]")]
    xc = dd[("nine families", "conditions only [new]")]
    head = [f"STEEL, NEW PAPER AND NEW COMPOUNDS (paper CV over the development rows, every training row of a compound of the "
            f"held-out fold removed; {cnt['steel']['papers']} papers with scored cells, {cnt['steel']['rows_in_cells']} rows in cells): "
            f"R2c {score.fmt(sn, 'r2c', 'steel')}, pairs {score.fmt(sn, 'pairs', 'steel')}; minus new paper R2c "
            f"{xs['d_r2c_steel']:+.3f} [{xs['d_r2c_steel_lo']:+.3f}, {xs['d_r2c_steel_hi']:+.3f}]; minus conditions only "
            f"{xc['d_r2c_steel']:+.3f} [{xc['d_r2c_steel_lo']:+.3f}, {xc['d_r2c_steel_hi']:+.3f}]",
            f"Training rows lost per fold by the compound removal (compact, {REPS_NEW} reps x 5 folds): median {int(np.median(LOST))}, "
            f"range {min(LOST)}-{max(LOST)}", ""]
    L2 = ["", f"Both variants per family ({REPS_NEW} repetitions of the new variant): R2c [new paper and new compounds] [CI] | "
          "R2c [new paper] | difference new - new paper [CI] | pairs new / new paper | conditions only [new] R2c | "
          "compact [new] - conditions only [new] [CI]"]
    for g in fam.AGG + ["all", "other"]:
        scope = "other metals" if g == "other" else "nine families"
        a_, b_ = get[(scope, f"compact [{NEW}]")], get[(scope, "compact (lgbm_sar)")]
        c_ = get[(scope, f"conditions only [{NEW}]")]
        x1, x2 = dd[(scope, "compact [new paper]")], dd[(scope, "conditions only [new]")]
        L2.append(f"{fam.SHORT.get(g, g):16s} {score.fmt(a_, 'r2c', g)} | {b_[f'r2c_{g}']:.3f} | {x1[f'd_r2c_{g}']:+.3f} "
                  f"[{x1[f'd_r2c_{g}_lo']:+.3f}, {x1[f'd_r2c_{g}_hi']:+.3f}] | {a_[f'pairs_{g}']:.3f} / {b_[f'pairs_{g}']:.3f} | "
                  f"{c_[f'r2c_{g}']:.3f} | {x2[f'd_r2c_{g}']:+.3f} [{x2[f'd_r2c_{g}_lo']:+.3f}, {x2[f'd_r2c_{g}_hi']:+.3f}]")
    L = head + L + L2
    section("cells per family (t_cells.py)", "\n".join(L))
    print("\n".join(L))

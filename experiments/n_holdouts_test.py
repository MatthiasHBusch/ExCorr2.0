"""Hold-out comparison scored on the 10 steel test papers (appendix): the comparison of hold-outs made directly comparable with the main result (R2 inside
cells on the steel test set, compact model, 0.158 with the test compounds removed from training, 0.179 with them kept).
The development-row comparison of n_holdouts.py stays as it is; this is an ADDITIONAL variant with its own cells, cache
folder and result files.

    python n_holdouts_test.py --cells   -> cluster/cells_final_holdouts_test_cpu.txt (every cell; header line '#')
    python n_holdouts_test.py [--boot 2000]
                                        -> results/n_holdouts_test.csv, n_holdouts_test_diff.csv,
                                           n_holdouts_test_numbers.txt, figs/n_holdouts_test.png/.pdf
    python n_holdouts_test.py --plot    -> the figure only, from results/n_holdouts_test.csv

Frame: ALL rows of data.load() (development rows plus the rows of the 10 test papers and of the papers linked to
them): fm_run.py --frame all draws the folds of the hold-outs of h_splits.py / fm_run.py over every row and blocks
nothing (files in cache/fm_pred_tp/, column frame = "all"; the folds of the development frame and its files are not
touched). Hold-outs: rows at random, compound, compound with its parent, scaffold, Butina cluster, paper, author group
(>= 3 shared), alloy family, base metal, and "paper, test compounds removed" (fm_run.py --split study_newtest, the
folds of the paper hold-out): every training row whose compound key or InChIKey skeleton occurs in the held-out TEST
rows of the fold is removed (the rule of split.masks dev_newcomp, i.e. of the paper split "new paper and new compounds"
of g_main, applied per fold: the mirror of 0.158). Fixed before any number of this
variant existed: this is the only "paper and its compounds" hold-out of the variant (study_newcomp, the t_cells
mechanism, is not part of it). Whole cells pooled across folds with out-of-fold predictions: also fixed then. The two time hold-outs are left out: of the 10 test papers 2 (150 of 684 rows) fall after the cut of
2020, and under the rolling origin the 4 papers before 2016 (168 rows) are training rows only, so most of the test set
would not be scored. Arms: compact model (lgbm_sar), conditions only (lgbm_cond); reps.N_REPS repetitions (model seeds
on the fixed folds of alloy and metal).

Scoring: only the 684 rows of the 10 steel test papers (split.masks test), each with the out-of-fold prediction of the
model for which it was held out. Cells are COMPLETE and pooled over folds: a cell of a test paper is scored with all
its rows even where a hold-out (random, compound, scaffold, cluster) puts its compounds into different folds, i.e.
predicted by different models; this differs from n_holdouts.py (cell x fold) and is stated in the output. Scorer:
score.CellScorer of the main result (g_common.ctx: the same 684 rows, 603 rows in 84 cells, 2,048 pairs, asserted),
R2 inside cells, pairs right, R2 over all 684 test rows with the level (IP scale); 95 % bootstrap of the test papers
and repetitions; paired differences (matched repetitions) of every hold-out to the paper hold-out, and compact -
conditions only.

The test papers are part of training folds here. This reader is an analysis only: no model choice, tuning,
description or setting reads cache/fm_pred_tp/ or these result files (g_main.py, net_tune.py, val_desc.py, the
cells generators do not); the appendix states that this analysis trains on the test papers.
"""
import sys
import time

import numpy as np
import pandas as pd

import data
import g_common as gc
import n_holdouts as nh
import reps
import score
from data import CACHE, RESULTS

HERE = data.HERE
FM = CACHE / "fm_pred_tp"
SPLITS_VARY = ["random", "compound", "compound_parent", "scaffold", "cluster", "study", "study_newtest", "author3"]
FIXED = ["alloy", "metal"]
NAMES = dict(nh.NAMES, study_newtest="paper, test compounds removed")
ARMS = {"lgbm_sar": "compact model", "lgbm_cond": "conditions only"}
REF = "study"
EXPECT = {"rows": 684, "rows_in_cells": 603, "cells": 84, "pairs": 2048}      # the main result's scored set
PANELS = (("r2_test", "a) R2 over all\ntest rows"), ("r2c_test", "b) R2 inside\ncells, test set"),
          ("pairs_test", "c) Pairs right,\ntest set"))


def cells():
    lines = [f"fm_run.py --split {s} --arm {a} --rep {r} --frame all"
             for s in SPLITS_VARY + FIXED for a in ARMS for r in range(reps.N_REPS)]
    head = (f"# Hold-outs scored on the 10 steel test papers, final run (n_holdouts_test.py --cells, 2026-12-09): {len(lines)} "
            f"cells, {reps.N_REPS} repetitions (model seeds on fixed folds), frame = all rows. Comment lines are skipped by "
            "cluster/array_cpu_chunk.sbatch. Writes cache/fm_pred_tp/<split>__<arm>__rep<R>.parquet; read by n_holdouts_test.py "
            "only (analysis: the test papers are in training folds).")
    f = HERE / "cluster" / "cells_final_holdouts_test_cpu.txt"
    f.write_text("\n".join([head] + lines) + "\n", encoding="utf-8", newline="\n")
    print(f"{f}: {len(lines)} cells (+ header line)")


FOLDS = {}          # (split, rep) -> fold per row


def load_preds(d, split, arm, test):
    want = range(reps.N_REPS)
    miss = [r for r in want if not (FM / f"{split}__{arm}__rep{r}.parquet").exists()]
    if miss:
        raise SystemExit(f"n_holdouts_test: {split} / {arm}: {reps.N_REPS - len(miss)} of {reps.N_REPS} repetitions in {FM}; "
                         f"missing reps {miss[:20]}")
    out = {}
    for r in want:
        f = FM / f"{split}__{arm}__rep{r}.parquet"
        t = pd.read_parquet(f)
        if "frame" not in t or set(t.frame.astype(str)) != {"all"}:
            raise SystemExit(f"{f.name}: not a file of fm_run.py --frame all")
        if set(t.material.astype(str)) != {data.MATERIAL_DEFAULT} or set(t.train_variant.astype(str)) != {"dev"}:
            raise SystemExit(f"{f.name}: material {set(t.material)} / variant {set(t.train_variant)}")
        t = t[t.fold >= 0]
        fo = t.set_index("sample_id").fold.reindex(d.sample_id).fillna(-1).astype(int).to_numpy()
        if (split, r) in FOLDS and not (FOLDS[(split, r)] == fo).all():      # same folds in both arms
            raise SystemExit(f"{split} rep {r}: the arms have different folds")
        FOLDS[(split, r)] = fo
        p = t.set_index("sample_id").pred.reindex(d.sample_id).to_numpy(float)
        if not np.isfinite(p[test]).all():
            raise SystemExit(f"{f.name}: {int((~np.isfinite(p[test])).sum())} test rows without an out-of-fold prediction")
        out[r] = p
    print(f"n_holdouts_test: {split} / {arm}: {len(out)} repetitions used", flush=True)
    return out


def main(B):
    d, m, S = gc.ctx(B=B)
    test = m["test"]
    c = S.counts()["all"]
    for k, v in EXPECT.items():
        assert c[k] == v, f"n_holdouts_test: scored set {k} = {c[k]}, the main result has {v}"
    P = {s: {a: load_preds(d, s, a, test) for a in ARMS} for s in SPLITS_VARY + FIXED}
    rows, diffs = [], []
    for s in SPLITS_VARY + FIXED:
        for a in ARMS:
            sm = S.summary(P[s][a], f"{ARMS[a]} [{s}]")
            rows.append({"split": s, "split_name": NAMES[s], "arm_code": a, "folds_vary": s in SPLITS_VARY, "ci": True,
                         **{k.replace("_all", "_test"): v for k, v in sm.items() if "_all" in k}, "seeds": sm["seeds"]})
            if s != REF:
                x = S.compare(P[s][a], P[REF][a], f"{ARMS[a]} [{s}]", f"{ARMS[a]} [{REF}]", metrics=("r2c", "pairs", "r2"))
                diffs.append({**{k.replace("_all", "_test"): v for k, v in x.items()}, "split": s, "arm_code": a, "vs": REF})
        x = S.compare(P[s]["lgbm_sar"], P[s]["lgbm_cond"], f"compact [{s}]", f"conditions only [{s}]", metrics=("r2c", "pairs", "r2"))
        diffs.append({**{k.replace("_all", "_test"): v for k, v in x.items()}, "split": s, "arm_code": "lgbm_sar", "vs": "lgbm_cond"})
    H, D = pd.DataFrame(rows), pd.DataFrame(diffs)
    H.to_csv(RESULTS / "n_holdouts_test.csv", index=False, float_format="%.5g")
    D.to_csv(RESULTS / "n_holdouts_test_diff.csv", index=False, float_format="%.5g")
    fd = score.fmt_diff
    L = [f"HOLD-OUTS SCORED ON THE 10 STEEL TEST PAPERS (n_holdouts_test.py; build {data.build_id()}, target {data.TARGET}, "
         f"material {data.MATERIAL_DEFAULT}; run {time.strftime('%Y-%m-%d %H:%M')}; {reps.N_REPS} repetitions per arm, model "
         "seeds on the fixed folds of alloy and metal). Frame: all rows (development rows and the rows of the test papers' "
         "paper groups); folds of each hold-out drawn over all rows; THE TEST PAPERS ARE IN TRAINING FOLDS (analysis only, "
         "nothing is chosen on it). Scored: the 684 test rows, each with the prediction of the model for which it was held "
         f"out; cells complete and POOLED OVER FOLDS ({c['rows_in_cells']} rows in {c['cells']} cells, {c['pairs']} pairs, "
         f"{c['papers']} papers; the same set as the main result): under the random, compound, scaffold and cluster hold-outs "
         "the compounds of one cell can be predicted by different models. Intervals: 95 % bootstrap of the test papers and "
         "repetitions (also on fixed folds: papers and model seeds); differences paired on matched repetitions. Time "
         "hold-outs left out (2 of the 10 papers after 2020; 4 before 2016).",
         "Under the random, compound, compound-with-parent, scaffold and Butina-cluster hold-outs the rows of one cell are "
         "predicted by different fold models (their level differences enter R2 inside cells; n_holdouts.py scores cell x "
         "fold instead, so the ordering of the hold-outs differs from that table).", ""]
    try:
        G = pd.read_csv(RESULTS / "g_main.csv").set_index("arm")
        L.append("Main result for comparison (g_main.csv, final fits on the development rows, test papers in no training set): "
                 + "; ".join(f"compact [{v}] R2c {score.fmt(G.loc[f'compact [{v}]'], 'r2c', 'all')}, R2 {G.loc[f'compact [{v}]', 'r2_all']:.3f}"
                             for v in ("new paper and new compounds", "new paper")))
    except (FileNotFoundError, KeyError) as e:
        L.append(f"Main result for comparison: g_main.csv not readable ({e!s})")
    L.append("")
    for s in SPLITS_VARY + FIXED:
        L.append(f"{NAMES[s]} ({s}; {'folds vary' if s in SPLITS_VARY else 'fixed folds'})")
        for a in ARMS:
            r = H[(H.split == s) & (H.arm_code == a)].iloc[0]
            L.append(f"  {ARMS[a]:16s} ({int(r.seeds)} reps) R2c {score.fmt(r, 'r2c', 'test')}, pairs {score.fmt(r, 'pairs', 'test')}, "
                     f"R2 all test rows {score.fmt(r, 'r2', 'test')}")
        x = D[(D.split == s) & (D.vs == "lgbm_cond")].iloc[0]
        L.append(f"  compact - conditions only: R2c {fd(x.d_r2c_test, x.d_r2c_test_lo, x.d_r2c_test_hi)}, pairs "
                 f"{fd(x.d_pairs_test, x.d_pairs_test_lo, x.d_pairs_test_hi)}")
        if s != REF:
            for a in ARMS:
                x = D[(D.split == s) & (D.arm_code == a) & (D.vs == REF)].iloc[0]
                L.append(f"  {ARMS[a]} minus paper hold-out: R2c {fd(x.d_r2c_test, x.d_r2c_test_lo, x.d_r2c_test_hi)}, pairs "
                         f"{fd(x.d_pairs_test, x.d_pairs_test_lo, x.d_pairs_test_hi)}, R2 {fd(x.d_r2_test, x.d_r2_test_lo, x.d_r2_test_hi)}")
        L.append("")
    (RESULTS / "n_holdouts_test_numbers.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    return H


def plot(H):
    nh.plot(H, name="n_holdouts_test", splits=SPLITS_VARY + FIXED, names=NAMES, panels=PANELS, ci_col="ci")


if __name__ == "__main__":
    data.no_archive()
    if "--cells" in sys.argv:
        cells()
        sys.exit(0)
    if "--plot" in sys.argv:
        plot(pd.read_csv(RESULTS / "n_holdouts_test.csv"))
        sys.exit(0)
    plot(main(int(sys.argv[sys.argv.index("--boot") + 1]) if "--boot" in sys.argv else 2000))

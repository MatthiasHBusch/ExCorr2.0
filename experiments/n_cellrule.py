"""Cell-rule check (R2 inside cells makes little sense for cells with very few values or almost no spread). Rescores CACHED per-row predictions, no model is fitted.

    python n_cellrule.py [--boot 2000] [--old-round]
        -> results/n_cellrule.csv, results/n_cellrule_numbers.txt

Three rules for the cells that are scored, applied the same way to every arm:
    a  as is: the rule of score.py (a cell, or cell x held-out fold, with >= 2 different compounds among the scored rows)
    b  only cells whose labels spread by more than SD_MIN = 0.08 IP (population SD of d.y over the scored rows of the
       cell, or of the cell x fold; 0.08 IP is the assumed scatter of a printed value, Appendix "Test set")
    c  only cells with at least 3 different compounds among the scored rows of the cell (x fold)
A rule is applied by setting the cell key of a failing cell to -1 (= no cell) and handing the masked key to
score.CellScorer (its `cell=` argument); score.py is not changed. Pairs are those of the cells kept (no threshold on
the label difference of a pair).

Scopes:
- the hold-outs of n_holdouts.py (development rows; compact model and conditions only; steel), scored per cell x
  held-out fold exactly as n_holdouts.py (its load_preds, folds and scorers; intervals only where the folds vary,
  95 % bootstrap of papers inside each family and repetitions);
- the steel test set (the 684 rows of the 10 test papers, whole cells; compact model and conditions only of
  g_main.py, both training variants; 95 % bootstrap of the test papers and seeds).
For each: R2 inside cells [interval], pairs right [interval], cells, rows in cells and pairs, and the share of the rows
in cells and of the within-cell sum of squares (SST) that remains against rule a (means over repetitions).
Rule a must reproduce n_holdouts.csv and g_main.csv (checked when their repetition counts match).

Repetitions: reps.N_REPS; --old-round reads a cache with fewer repetitions (hold-outs 5 where the folds vary,
3 model seeds on fixed folds, mean 1; test set 20 seeds) and says so in the outputs. The rule selects on measured labels
of the scored rows: report it as a sensitivity, not as the score (cells whose spread is inflated by noise are kept
preferentially).
"""
import sys
import time

import numpy as np
import pandas as pd

import data
import fam
import g_common as gc
import n_holdouts as nh
import rankm
import reps
import score
import split as tsplit
from data import RESULTS, load

SD_MIN = 0.08
RULES = {"a": "as is (>= 2 compounds)", "b": f"label SD > {SD_MIN} IP", "c": ">= 3 compounds"}
ARMS = {"lgbm_sar": "compact model", "lgbm_cond": "conditions only"}
TEST_ARMS = {"compact": "compact", "conditions only": "conditions_only"}
TEST_VARS = {"new paper and new compounds": "newcomp__", "new paper": ""}


def masked(key, ok, y, comp):
    """{rule: cell key with the failing cells set to -1} for the cells of `key` among the rows `ok`."""
    m = ok & (key != -1)
    t = pd.DataFrame({"k": key[m], "y": y[m], "c": comp[m]}).groupby("k")
    sd, nc = t.y.std(ddof=0), t.c.nunique()
    out = {"a": key}
    for r, keep in (("b", sd.index[sd.to_numpy() > SD_MIN]), ("c", nc.index[nc.to_numpy() >= 3])):
        out[r] = np.where((key != -1) & np.isin(key, keep.to_numpy()), key, -1)
    return out


def sums(O, units):
    """mean over repetitions of the rows in cells, pairs and SST of the given units."""
    return {k: float(np.mean([o[k][units].sum() for o in O])) for k in ("rows_in_cells", "npairs", "sst")}


def n_cells(Sx, units_mask):
    return int(len(np.unique(Sx.cell[Sx.inc & np.isin(Sx.uid_row, np.flatnonzero(units_mask))])))


def holdouts(B, out, txt):
    d = load()
    d = d[tsplit.masks(d)["dev"]].reset_index(drop=True)
    G = fam.family_of(d)
    y, comp = d.y.to_numpy(float), d.compound.astype(str).to_numpy()
    base_cell = np.asarray(rankm.cell_key(d))
    ref = pd.read_csv(RESULTS / "n_holdouts.csv") if (RESULTS / "n_holdouts.csv").exists() else None
    for s in nh.SPLITS_VARY + nh.FIXED:
        P = {a: nh.load_preds(d, s, a) for a in ARMS}
        ok = np.ones(len(d), bool)
        for a in nh.ARMS:              # the rows of n_holdouts.py: every arm (mean included) in every repetition
            for v in (P[a] if a in P else nh.load_preds(d, s, a)).values():
                ok &= np.isfinite(v)
        S = score.CellScorer(d, ok, group=G, B=B)
        steel = S.ugroup == "steel"
        vary = s in nh.SPLITS_VARY
        R = sorted(P["lgbm_sar"])
        assert R == sorted(P["lgbm_cond"])
        SR = {k: {} for k in RULES}
        for r in R:
            cf = np.where(base_cell >= 0, base_cell * 100 + nh.FOLDS[(s, r)], -1)
            for k, key in masked(cf, ok, y, comp).items():
                SR[k][r] = score.CellScorer(d, ok, group=G, B=1, cell=key)
                assert list(SR[k][r].units) == list(S.units)
        for a in ARMS:
            base = None
            for k in RULES:
                O = [SR[k][r].per_unit(P[a][r]) for r in R]
                sm = S.summary_units(O, nh.ARMS[a], ci=vary)      # the label of n_holdouts.py: same bootstrap streams
                sv = sums(O, steel)
                base = base or sv
                row = {"scope": "hold-out (development rows, cell x fold)", "split": s, "split_name": nh.NAMES[s],
                       "variant": "", "arm": ARMS[a], "rule": k, "rule_text": RULES[k], "folds_vary": vary, "seeds": len(R),
                       "r2c": sm["r2c_steel"], "r2c_lo": sm.get("r2c_steel_lo", np.nan), "r2c_hi": sm.get("r2c_steel_hi", np.nan),
                       "pairs": sm["pairs_steel"], "pairs_lo": sm.get("pairs_steel_lo", np.nan),
                       "pairs_hi": sm.get("pairs_steel_hi", np.nan),
                       "cells": float(np.mean([n_cells(SR[k][r], steel) for r in R])),
                       "rows_in_cells": sv["rows_in_cells"], "pairs_n": sv["npairs"],
                       "share_rows": sv["rows_in_cells"] / base["rows_in_cells"], "share_sst": sv["sst"] / base["sst"]}
                out.append(row)
                if k == "a" and ref is not None:      # rule a = n_holdouts.py (same rows, cells, scorer)
                    x = ref[(ref.split == s) & (ref.arm_code == a)]
                    if len(x) and int(x.seeds.iloc[0]) == len(R):
                        assert abs(float(x.r2c_steel.iloc[0]) - row["r2c"]) < 1e-4, f"rule a differs from n_holdouts.csv ({s}, {a})"
                        assert abs(float(x.pairs_steel.iloc[0]) - row["pairs"]) < 1e-4, f"rule a pairs differ ({s}, {a})"
                        if vary and s != "study":      # study: n_holdouts.py prints the interval of t_cells.py
                            assert abs(float(x.r2c_steel_lo.iloc[0]) - row["r2c_lo"]) < 1e-4, f"rule a interval differs ({s}, {a})"
                        row["check_n_holdouts"] = "equal"
        print(f"{s}: {len(R)} repetitions, {int(ok.sum())} rows", flush=True)


def test_set(B, out):
    d, m, S0 = gc.ctx(B=B)
    test = m["test"]
    y, comp = d.y.to_numpy(float), d.compound.astype(str).to_numpy()
    key = np.asarray(rankm.cell_key(d))
    K = masked(key, test, y, comp)
    SC = {k: (S0 if k == "a" else score.CellScorer(d, test, group=None, B=B, cell=K[k])) for k in RULES}
    for k in RULES:
        assert list(SC[k].units) == list(S0.units) and (SC[k].W == S0.W).all()   # same papers, same bootstrap draws
    gm = pd.read_csv(RESULTS / "g_main.csv").set_index("arm") if (RESULTS / "g_main.csv").exists() else None
    allu = np.ones(S0.nu, bool)
    for var, tag in TEST_VARS.items():
        for lab, key_ in TEST_ARMS.items():
            files = [gc.PRED / f"main__{tag}{key_}__seed{s}.parquet" for s in range(N_TEST)]
            reps.expect([s for s, f in enumerate(files) if f.exists()], N_TEST, f"n_cellrule: g_main {lab} [{var}]")
            P = {s: gc.cached(d, f"main__{tag}{key_}__seed{s}", None) for s in range(N_TEST)}
            base = None
            for k in RULES:
                O = [SC[k].per_unit(P[s]) for s in sorted(P)]
                sm = SC[k].summary_units(O, f"{lab} [{var}]")     # the label of g_main.py: same bootstrap streams
                sv = sums(O, allu)
                base = base or sv
                row = {"scope": "steel test set (10 papers, whole cells)", "split": "test", "split_name": "steel test set",
                       "variant": var, "arm": lab, "rule": k, "rule_text": RULES[k], "folds_vary": True, "seeds": len(P),
                       "r2c": sm["r2c_all"], "r2c_lo": sm["r2c_all_lo"], "r2c_hi": sm["r2c_all_hi"],
                       "pairs": sm["pairs_all"], "pairs_lo": sm["pairs_all_lo"], "pairs_hi": sm["pairs_all_hi"],
                       "cells": n_cells(SC[k], allu), "rows_in_cells": sv["rows_in_cells"], "pairs_n": sv["npairs"],
                       "share_rows": sv["rows_in_cells"] / base["rows_in_cells"], "share_sst": sv["sst"] / base["sst"]}
                if k == "a" and gm is not None and f"{lab} [{var}]" in gm.index and int(gm.loc[f"{lab} [{var}]", "seeds"]) == len(P):
                    g = gm.loc[f"{lab} [{var}]"]
                    assert abs(g.r2c_all - row["r2c"]) < 1e-4 and abs(g.r2c_all_lo - row["r2c_lo"]) < 1e-4, f"rule a differs from g_main.csv ({lab}, {var})"
                    row["check_g_main"] = "equal (value and interval)"
                out.append(row)
    print("test set done", flush=True)


if __name__ == "__main__":
    data.no_archive()
    B = int(sys.argv[sys.argv.index("--boot") + 1]) if "--boot" in sys.argv else 2000
    OLD = "--old-round" in sys.argv
    if OLD:          # a cache with fewer repetitions (read-only use)
        nh.N_VARY, nh.N_FIXED, nh.N_FIXED_MEAN = 5, 3, 1
        N_TEST = 20
        rep_txt = "ROUND OF 2026-12-02 (--old-round): hold-outs 5 repetitions where the folds vary, 3 model seeds on fixed folds; test set 20 seeds"
    else:
        N_TEST = reps.N_REPS
        rep_txt = f"final run: hold-outs {nh.N_VARY} repetitions where the folds vary, {nh.N_FIXED} model seeds on fixed folds; test set {N_TEST} seeds"
    out, txt = [], []
    t0 = time.time()
    holdouts(B, out, txt)
    test_set(B, out)
    T = pd.DataFrame(out)
    T.to_csv(RESULTS / "n_cellrule.csv", index=False, float_format="%.5g")

    def iv(v, lo, hi):
        return f"{v:.3f}" if not np.isfinite(lo) else f"{v:.3f} [{lo:.3f}, {hi:.3f}]"

    L = [f"CELL-RULE CHECK (n_cellrule.py; build {data.build_id()}, target {data.TARGET}, material {data.MATERIAL_DEFAULT}; "
         f"run {time.strftime('%Y-%m-%d %H:%M')}; {rep_txt}). Cached predictions rescored, no fit. Rules: a = as is "
         f"(>= 2 compounds), b = only cells whose label SD exceeds {SD_MIN} IP, c = only cells with >= 3 compounds; failing "
         "cells are set to 'no cell' for every arm alike (score.CellScorer, unchanged). Hold-outs: development rows, steel, cell "
         "x held-out fold as n_holdouts.py, intervals only where the folds vary; test set: the 10 steel test papers, whole cells. "
         "Kept = share of rows in cells / of within-cell SST against rule a (mean over repetitions). A sensitivity: the rule "
         "selects on the measured labels.", "",
         "scope | arm | rule: R2 inside cells [95 %], pairs right [95 %]; cells, rows in cells, pairs; kept rows, kept SST"]
    for (sc, s, var), g in T.groupby(["scope", "split", "variant"], sort=False):
        L.append(f"{g.split_name.iloc[0]}{f' [{var}]' if var else ''} ({int(g.seeds.iloc[0])} reps)")
        for r in g.itertuples():
            L.append(f"  {r.arm:16s} {r.rule}: R2c {iv(r.r2c, r.r2c_lo, r.r2c_hi)}, pairs {iv(r.pairs, r.pairs_lo, r.pairs_hi)}; "
                     f"{r.cells:,.0f} cells, {r.rows_in_cells:,.0f} rows, {r.pairs_n:,.0f} pairs; kept rows {r.share_rows:.1%}, "
                     f"SST {r.share_sst:.1%}")
    chk = [c for c in ("check_n_holdouts", "check_g_main") if c in T]
    L.append("")
    L.append("Rule a reproduces " + (", ".join(f"{c[6:]} ({int(T[c].notna().sum())} rows checked)" for c in chk) if chk else "nothing checked")
             + f"; {time.time() - t0:.0f} s")
    (RESULTS / "n_cellrule_numbers.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))

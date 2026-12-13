"""Comparison of hold-outs (appendix).

    python n_holdouts.py --cells     -> cluster/cells_final_holdouts_cpu.txt (every cell)
    python n_holdouts.py [--boot 2000]   -> results/n_holdouts.csv, n_holdouts_diff.csv, n_holdouts_numbers.txt,
                                            figs/n_holdouts.png/.pdf
    python n_holdouts.py --plot          -> figs/n_holdouts.png/.pdf only, drawn from results/n_holdouts.csv (no scoring)

Predictions: cache/fm_pred/<split>__<arm>__rep<R>.parquet of fm_run.py (development rows only: the paper groups of the
10 steel test papers are in no training set and no test fold; target IP with the cap data.IE_CAP, accelerators kept,
no clipping; material base+comp). Arms: mean (training mean), lgbm_cond (conditions only), lgbm_sar (compact model,
the main model).

Scores per hold-out, on the rows every arm predicts in every repetition used:
- R2 over all held-out rows, all metals (the number the literature reports; with the level);
- R2 inside cells (r2c) and pairs right (pairs) of score.CellScorer, for the steel family and for all rows ("all":
  every analysis family including "other metals"); a cell is taken inside one held-out fold (cell x fold), since the
  compound, scaffold, cluster and random hold-outs put the compounds of one cell into different folds;
- R2 with the level on steel.
Repetitions (reps.N_REPS = 20; the reader stops if a repetition is missing): SPLITS_VARY (folds drawn again per
repetition) 20; their intervals are the 95 % bootstrap of papers and
repetitions (score.CellScorer; inside each family). FIXED (metal, time, time2020: same folds, only the model seed
changes): point values, no interval (the repetitions are not samples of the split); alloy: 95 % of the test rows sit
in fixed folds, treated as fixed. Differences compact - conditions only: paired (score.CellScorer.compare), intervals
for SPLITS_VARY only.
"""
import sys

import numpy as np
import pandas as pd

import data
import fam
import rankm
import score
import split as tsplit
from data import CACHE, RESULTS, load

HERE = data.HERE
SPLITS_VARY = ["random", "compound", "compound_parent", "scaffold", "cluster", "study", "author3"]
FIXED = ["alloy", "metal", "time", "time2020"]
NAMES = {"random": "rows at random", "compound": "compound", "compound_parent": "compound with its parent",
         "scaffold": "scaffold", "cluster": "Butina cluster", "study": "paper", "author3": "author group (>= 3 shared)",
         "alloy": "alloy family", "metal": "base metal", "time": "time, rolling origin", "time2020": "time, cut 2020"}
ARMS = {"mean": "training mean", "lgbm_cond": "conditions only", "lgbm_sar": "compact model"}
FM = CACHE / "fm_pred"


import reps  # noqa: E402

# repetitions (reps.N_REPS): where the folds vary, the repetitions; on fixed folds the model seeds; the training mean
# on fixed folds is deterministic (1). Module variables, so that a reader of a cache with other counts
# (n_cellrule.py --old-round) can set them explicitly.
N_VARY, N_FIXED, N_FIXED_MEAN = reps.N_REPS, reps.N_REPS, 1


def reps_of(split, arm):
    if split in SPLITS_VARY:
        return range(N_VARY)
    if arm == "mean":
        return range(N_FIXED_MEAN)   # deterministic on fixed folds
    return range(N_FIXED)            # fixed folds: only the model seed changes


def cells():
    """Every cell of the comparison, the study cells included (every cell on the cluster; no
    existence check, the cache is empty when the run starts). Header line starts with '#': the bundling
    wrappers cluster/array_*_chunk.sbatch skip it."""
    lines = [f"fm_run.py --split {s} --arm {a} --rep {r}" for s in SPLITS_VARY + FIXED for a in ARMS for r in reps_of(s, a)]
    have = sum((FM / f"{c.split()[2]}__{c.split()[4]}__rep{c.split()[6]}.parquet").exists() for c in lines)
    head = (f"# Hold-out comparison, final run (n_holdouts.py --cells, 2026-12-09): {len(lines)} cells, {N_VARY} repetitions "
            f"where the folds vary, {N_FIXED} model seeds on fixed folds (mean {N_FIXED_MEAN}), the study cells included. "
            "Comment lines are skipped by cluster/array_cpu_chunk.sbatch. Writes cache/fm_pred/<split>__<arm>__rep<R>.parquet; "
            "read by n_holdouts.py and n_cellrule.py.")
    f = HERE / "cluster" / "cells_final_holdouts_cpu.txt"
    f.write_text("\n".join([head] + lines) + "\n", encoding="utf-8", newline="\n")
    print(f"{f}: {len(lines)} cells (+ header line); {have} of them have a file in the cache now (earlier round; the "
          "cache is archived before the run)")


FOLDS = {}          # (split, rep) -> held-out fold per row (-1: not predicted)


def load_preds(d, split, arm):
    out = {}
    want = list(reps_of(split, arm))
    miss = [r for r in want if not (FM / f"{split}__{arm}__rep{r}.parquet").exists()]
    if miss:            # no silent undercount
        raise SystemExit(f"n_holdouts: {split} / {arm}: {len(want) - len(miss)} of {len(want)} repetitions in {FM}; "
                         f"missing reps {miss[:20]}")
    for r in want:
        f = FM / f"{split}__{arm}__rep{r}.parquet"
        if f.exists():
            t = pd.read_parquet(f)
            if "material" in t and set(t.material.astype(str)) != {data.MATERIAL_DEFAULT}:
                raise SystemExit(f"{f.name}: material {set(t.material)} is not {data.MATERIAL_DEFAULT}")
            t = t[t.fold >= 0]
            out[r] = t.set_index("sample_id").pred.reindex(d.sample_id).to_numpy(float)
            fo = t.set_index("sample_id").fold.reindex(d.sample_id).fillna(-1).astype(int).to_numpy()
            if (split, r) in FOLDS and not (FOLDS[(split, r)] == fo).all():
                raise SystemExit(f"{split} rep {r}: the arms have different folds")
            FOLDS[(split, r)] = fo
    return out


PANELS = (("r2_rows_all", "a) R2 over all\nheld-out rows"), ("r2c_steel", "b) R2 inside\ncells, steel"),
          ("pairs_steel", "c) Pairs right,\nsteel"))


def plot(H, name="n_holdouts", splits=None, names=None, panels=PANELS, ci_col="folds_vary"):
    """Figure: R2 over all rows (literature) beside R2 inside cells and pairs on steel, per hold-out (from n_holdouts.csv).
    The keywords let n_holdouts_test.py draw the same figure for its variant; the defaults draw this one."""
    import matplotlib.pyplot as plt
    import n_style as st
    from matplotlib.ticker import FuncFormatter, MultipleLocator
    order = [s for s in (splits or SPLITS_VARY + FIXED) if s in set(H.split)]
    # drawn at the printed width, type of n_style; one label shortened for the 9-pt type
    lab_of = dict(names or NAMES, author3="author group (≥ 3 shared)")
    fig, axs = plt.subplots(1, 3, figsize=(st.WIDTH, 3.9), sharey=True,
                            gridspec_kw={"width_ratios": [1.25, 1, 1]})
    yy = np.arange(len(order))[::-1]
    step = {"r2_rows_all": 0.25, "r2c_steel": 0.2, "pairs_steel": 0.1}
    for ax, (k, lab) in zip(axs, panels):
        for a, col, off in (("lgbm_sar", st.BLUE, 0.17), ("lgbm_cond", st.GREY, -0.17)):
            for i, s in enumerate(order):
                r = H[(H.split == s) & (H.arm_code == a)]
                if not len(r):
                    continue
                r = r.iloc[0]
                v = r[k]
                lo, hi = r.get(f"{k}_lo", np.nan), r.get(f"{k}_hi", np.nan)
                ax.plot([v], [yy[i] + off], "o", color=col, ms=3.5)
                if r[ci_col] and np.isfinite(lo):
                    ax.plot([lo, hi], [yy[i] + off] * 2, color=col, lw=1)
        ax.axvline(0.5 if k.startswith("pairs") else 0, color=st.MUTED, lw=0.6, ls=":")
        ax.set_title(lab)
        ax.set_ylim(-0.6, len(order) - 0.4)
        if k in step:
            ax.xaxis.set_major_locator(MultipleLocator(step[k]))
        else:                         # panels of n_holdouts_test.py: at most 4 ticks
            from matplotlib.ticker import MaxNLocator
            ax.xaxis.set_major_locator(MaxNLocator(nbins=4, steps=[1, 2, 2.5, 5, 10]))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))      # 0, 0.25, 0.5: short labels
    axs[0].set_yticks(yy, [lab_of[s] for s in order])
    axs[0].plot([], [], "o", color=st.BLUE, label="compact model")
    axs[0].plot([], [], "o", color=st.GREY, label="conditions only")
    fig.legend(frameon=False, loc="lower center", ncol=2)
    fig.tight_layout(rect=(0, 0.06, 1, 1), w_pad=0.8)
    st.save(fig, name)


def r2(y, p):
    return 1 - np.sum((y - p) ** 2) / np.sum((y - y.mean()) ** 2)


if __name__ == "__main__":
    data.no_archive()
    if "--cells" in sys.argv:
        cells()
        sys.exit(0)
    if "--plot" in sys.argv:          # redraw only, from the written table
        plot(pd.read_csv(RESULTS / "n_holdouts.csv"))
        sys.exit(0)
    B = int(sys.argv[sys.argv.index("--boot") + 1]) if "--boot" in sys.argv else 2000
    d = load()
    d = d[tsplit.masks(d)["dev"]].reset_index(drop=True)
    G = fam.family_of(d)
    y = d.y.to_numpy(float)
    rows, diffs, txt = [], [], []
    KEEP = {}                     # split -> (whole-cell scorer, cell x fold scorers, predictions) for the controls below
    for s in SPLITS_VARY + FIXED:
        P = {a: load_preds(d, s, a) for a in ARMS}
        P = {a: p for a, p in P.items() if p}
        if "lgbm_sar" not in P:
            continue
        ok = np.ones(len(d), bool)
        for p in P.values():
            for v in p.values():
                ok &= np.isfinite(v)
        S = score.CellScorer(d, ok, group=G, B=B)
        # a cell is scored inside one held-out fold: under the compound, scaffold, cluster and random hold-outs the
        # compounds of one cell sit in different folds and are predicted by different models, whose levels differ
        # per repetition one scorer on cell x fold, its per-unit sums aggregated with S's draws
        base_cell = np.asarray(rankm.cell_key(d))
        SR = {}
        for r in sorted({r for p in P.values() for r in p}):
            cf = np.where(base_cell >= 0, base_cell * 100 + FOLDS[(s, r)], -1)
            SR[r] = score.CellScorer(d, ok, group=G, B=1, cell=cf)
            assert list(SR[r].units) == list(S.units)
        O = {a: [SR[r].per_unit(p[r]) for r in sorted(p)] for a, p in P.items()}
        cnt = {"rows": int(ok.sum()), "steel_rows": int((ok & (G == "steel")).sum()),
               "papers": len(np.unique(S.upaper)),
               "steel_rows_in_cells": int(np.mean([(SR[r].inc & (G == "steel")).sum() for r in SR])),
               "steel_cells": int(np.mean([len(np.unique(SR[r].cell[SR[r].inc & (G == "steel")])) for r in SR])),
               "steel_rows_in_cells_whole": int((S.inc & (G == "steel")).sum()),
               "steel_cells_whole": int(len(np.unique(S.cell[S.inc & (G == "steel")])))}
        vary = s in SPLITS_VARY
        for a, p in P.items():
            sm = S.summary_units(O[a], ARMS[a], ci=vary)
            sm["r2_rows_all"] = float(np.mean([r2(y[ok], v[ok]) for v in p.values()]))
            sm["r2_rows_all_sd"] = float(np.std([r2(y[ok], v[ok]) for v in p.values()]))
            rows.append({"split": s, "split_name": NAMES[s], "arm_code": a, "folds_vary": vary, **cnt, **sm})
        if "lgbm_cond" in P:
            common = sorted(set(P["lgbm_sar"]) & set(P["lgbm_cond"]))
            import g_common as gc
            c = gc.compare_units(S, [SR[r].per_unit(P["lgbm_sar"][r]) for r in common], [SR[r].per_unit(P["lgbm_cond"][r]) for r in common],
                                 "compact model", "conditions only", metrics=("r2c", "pairs", "r2"))
            if not vary:
                c = {k: (np.nan if k.endswith(("_lo", "_hi")) else v) for k, v in c.items()}
            diffs.append({"split": s, "split_name": NAMES[s], "folds_vary": vary, **c})
        KEEP[s] = (S, SR, P, ok)
        print(f"{s}: {', '.join(f'{a} {len(p)}' for a, p in P.items())} repetitions, {ok.sum()} rows", flush=True)
    H, D = pd.DataFrame(rows), pd.DataFrame(diffs)
    # one interval per quantity: the paper split's steel values are the paper CV of t_cells.py (score.canonical)
    for a, q in (("lgbm_sar", "cv_steel_compact"), ("lgbm_cond", "cv_steel_cond")):
        m_ = (H.split == "study") & (H.arm_code == a)
        if m_.any():
            v, lo, hi = score.canonical(q)
            assert abs(v - float(H.loc[m_, "r2c_steel"].iloc[0])) < 1e-5, f"n_holdouts: study {a} differs from t_cells"  # t_cells.csv holds 5 significant digits
            H.loc[m_, "r2c_steel_lo"], H.loc[m_, "r2c_steel_hi"] = lo, hi
    # control for "different rows": the paper-split predictions scored on the cells (x fold) that the compound split
    # can score, matched repetitions
    ctrl = {}
    if "compound" in KEEP and "study" in KEEP:
        Sc, SRc, _, okc = KEEP["compound"]
        Ps = KEEP["study"][2]["lgbm_sar"]
        reps_ = sorted(set(SRc) & set(Ps))
        ctrl = Sc.summary_units([SRc[r].per_unit(Ps[r]) for r in reps_], "paper split on compound rows")
    # compound split: held-out steel rows whose parent skeleton is in the training folds of their model
    leak = []
    if "compound" in KEEP:
        Sc, SRc, Pc, okc = KEEP["compound"]
        sk = d.inchikey_skeleton.astype(str).to_numpy()
        for r in sorted(SRc):
            fo = FOLDS[("compound", r)]
            n = 0
            for j in np.unique(fo[fo >= 0]):
                te = (fo == j) & (G == "steel") & okc
                n += int(np.isin(sk[te], np.unique(sk[(fo >= 0) & (fo != j)])).sum())
            leak.append(n)
    H.to_csv(RESULTS / "n_holdouts.csv", index=False, float_format="%.5g")
    D.to_csv(RESULTS / "n_holdouts_diff.csv", index=False, float_format="%.5g")

    def f(r, k, iv=True):
        v = r.get(k, np.nan)
        if iv and r["folds_vary"] and np.isfinite(r.get(f"{k}_lo", np.nan)):
            return f"{v:.3f} [{r[f'{k}_lo']:.3f}, {r[f'{k}_hi']:.3f}]"
        return f"{v:.3f}"

    L = [f"HOLD-OUTS on the new standard (n_holdouts.py; development rows, target {data.TARGET}, material "
         f"{data.MATERIAL_DEFAULT}, build {data.build_id()}). Intervals: 95 % bootstrap of papers (inside each family) and "
         "repetitions, only where the folds vary; fixed folds (alloy, metal, time, time2020): point values (mean over model "
         "seeds). Differences paired. 'all' = every analysis family including other metals. R2 inside cells and pairs right are "
         "taken inside cells of identical conditions WITHIN ONE HELD-OUT FOLD (cell x fold, a cell needs >= 2 compounds "
         "there), so that every centred comparison is between predictions of the same model; for hold-outs that keep a paper "
         "in one fold this is the plain cell. The hold-outs are scored on DIFFERENT ROWS: under compound-type, scaffold and "
         "cluster folds a cell keeps only the compounds of one fold; the two time splits score only the papers after their "
         "cut (not comparable row for row with the others). The compound split holds out compound keys; a salt, another "
         "protonation state or stereo label of the same parent can stay in training (see the count below); compound_parent "
         "is the strict version. The steel values of the paper split carry the interval of t_cells.py (the same predictions "
         "and rows). An interval end within 0.01 of 0 'touches 0'.", ""]
    for s in H.split.unique():
        h = H[H.split == s]
        r0 = h.iloc[0]
        L.append(f"{NAMES[s]} ({s}; {int(r0.rows)} rows, {int(r0.papers)} papers, "
                 f"steel rows {int(r0.steel_rows)}; scored inside cell x fold: {int(r0.steel_rows_in_cells)} steel rows in {int(r0.steel_cells)} cells "
                 f"(of {int(r0.steel_rows_in_cells_whole)} rows in {int(r0.steel_cells_whole)} cells without the fold split; mean over reps); reps "
                 + ", ".join(f"{a} {int(x)}" for a, x in zip(h.arm_code, h.seeds)) + ")")
        for _, r in h.iterrows():
            L.append(f"  {ARMS[r.arm_code]:16s} R2 all rows {r.r2_rows_all:.3f} | steel: R2 {f(r, 'r2_steel', False)}, "
                     f"R2c {f(r, 'r2c_steel')}, pairs {f(r, 'pairs_steel')} | all: R2c {f(r, 'r2c_all')}, pairs {f(r, 'pairs_all')}")
        dd = D[D.split == s]
        if len(dd):
            x = dd.iloc[0]

            def g(k):
                return score.fmt_diff(x[k], x.get(k + "_lo", np.nan), x.get(k + "_hi", np.nan))
            L.append(f"  compact - conditions only: steel R2c {g('d_r2c_steel')}, pairs {g('d_pairs_steel')}; all R2c "
                     f"{g('d_r2c_all')}, pairs {g('d_pairs_all')}")
        L.append("")
    if ctrl:
        L.append(f"CONTROL for the different rows: the paper-split predictions (compact) scored on the cells x fold of the compound "
                 f"split: steel R2c {score.fmt(ctrl, 'r2c', 'steel')}, pairs {ctrl['pairs_steel']:.3f} (on all cells: see 'paper' above)")
    if leak:
        L.append(f"Compound split: held-out steel rows whose InChIKey skeleton is in the training folds of their model: mean "
                 f"{np.mean(leak):,.0f} per repetition (range {min(leak):,}-{max(leak):,}); by compound key 0")
    for s_ in ("time", "time2020"):
        if s_ in set(H.split):
            L.append(f"{NAMES[s_]}: scores only the papers after the cut ({int(H[H.split == s_].rows.iloc[0]):,} rows); not comparable "
                     "row for row with the other hold-outs")
    missing = [s for s in SPLITS_VARY + FIXED if s not in set(H.split)]
    if missing:
        L.append(f"Not scored yet (no lgbm_sar cells in cache/fm_pred): {', '.join(missing)}")
    (RESULTS / "n_holdouts_numbers.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))

    plot(H)

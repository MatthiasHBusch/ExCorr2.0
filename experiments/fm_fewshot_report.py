"""Few-shot curves from the cells of fm_fewshot.py.

    python fm_fewshot_report.py [--model sar] [--min-papers 10] [--with-quick]

(sar: the cells of fm_fewshot.py --model sar, files get the suffix _sar; --with-quick also reads the __quick files of
a smoke test, which are skipped otherwise.)

--by BaseMaterial (default) or alloy_family: which runs of fm_fewshot.py (CACHE/fm_fewshot<_sar>_<base|family>);
the tag <tag> of every file name below is <_sar>_<base|family>. "Family" here and in fm_signif.py means the class of
the run (a base metal or an alloy family). Per family,
repetition, k (support compounds on the target alloy) and arm: R2, MAE and Spearman on the alloy's
rows of the held-out scaffold folds. A fold with fewer than k compounds left has no cell for that k; its "all"
prediction stands in (it is the model with at most k compounds), so every k is scored on the same test rows. Own-side
LightGBM arms have no prediction where the support had fewer than 5 rows; a (k, arm) that covers less than 95 % of
the test rows is dropped.

Families with few papers: over the five folds every row of a family is a test row once, so the test papers of a
family are its papers. A family with fewer than --min-papers papers (default 10) is marked `few_papers` and left out of every mean and median
over families; its own numbers are still written.

Writes, in data.RESULTS:
    fm_fewshot<tag>_runs.csv     one line per alloy, rep, k, arm: n_test, n_support, r2, mae, rho, auc70, auc80
    fm_fewshot<tag>.csv          R2, mean over repetitions, wide (alloy, k) x arm, plus n_test, papers, few_papers
    fm_fewshot<tag>_long.csv     mean and SD over repetitions of R2, MAE, Spearman, AUROC (IE >= 70, >= 80)
    fm_fewshot<tag>_choice.csv   which own-side model the inner CV chose (own_cv), share of (alloy, rep, fold) cells
    fm_fewshot<tag>_families.csv the families: rows, papers, compounds, base metal, few_papers
    fm_fewshot<tag>_steel_subclass.csv  the Fe class (--by BaseMaterial) scored by sub-class of its test rows (subclass():
                                 stainless by Cr, cast iron by C, pure iron, other; from the composition inputs); secondary
and figs/fm_fewshot<tag>.png/.pdf in data.WORK (the per-family curves, Fig. S1).
"""
# Development rows for the family counts; R2 inside cells (r2c) and pairs right are given per (alloy,
# rep, k, arm) where the test rows hold >= MIN_CELL_ROWS rows in cells (else NaN); the figure is written as
# figs/n_fewshot<tag>_report; a clear stop when no file is there.
# Target IP: y = d.y is IP; "IE >= 70 / 80" is y >= data.ip_of(70 / 80); R2, MAE and
# Spearman are on the IP scale. fm_fewshot.py runs on the development rows only.
import sys

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import rankm  # noqa: E402
from data import CACHE, RESULTS, WORK, load  # noqa: E402
from models import scores as _scores  # noqa: E402


def scores(y, p):
    """R2, MAE, Spearman (models.scores) and the AUROC of the prediction for "IE >= 70" and "IE >= 80"; an AUROC is NaN where the test rows hold only one class."""
    from sklearn.metrics import roc_auc_score
    out = _scores(y, p)
    y, p = np.asarray(y), np.asarray(p)
    ok = ~np.isnan(p)
    for thr in (70, 80):
        lab = y[ok] >= float(__import__('data').ip_of(thr))
        out[f"auc{thr}"] = float(roc_auc_score(lab, p[ok])) if 0 < lab.sum() < len(lab) else np.nan
    return out
from scen import LABELS as KS  # noqa: E402


def arg(name, default):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


BY_COL = arg("--by", "BaseMaterial")
assert BY_COL in ("BaseMaterial", "alloy_family"), BY_COL
TAG = ("_sar" if arg("--model", "full") == "sar" else "") + ("_base" if BY_COL == "BaseMaterial" else "_family")
MIN_PAPERS = int(arg("--min-papers", 10))
WITH_QUICK = "--with-quick" in sys.argv
OWN_SIDE = ["own", "own_mean", "own_mean_med", "own_reg", "own_cv"]
POOL_SIDE = ["pooled", "pooled_w", "same_metal", "same_metal_w", "other_metal", "other_metal_w", "zero_offset"]


# reference families of the transfer: run only for fm_finetune.py (zinc and the development
# alloys DEV of fm_finetune_report.py), N_REPS_FT repetitions, not evaluated here
REFERENCE_FAMILIES = ["zinc", "Ni", "reinforcing steel", "Al 5xxx", "bronze", "Mg ZE41", "Mg AZ91"]
STEEL_GROUP = "Fe"                 # the sub-class analysis runs on the iron class of --by BaseMaterial


def subclass(d):
    """Sub-class of an iron or steel row (BaseMaterial Fe) from its composition inputs (alloy.composition_inputs):
    "stainless" with Cr >= 10.5 %, "cast iron" with C >= 2 %, "pure iron" with Fe >= 99.5 % and no C above 0.02 %,
    "other iron-based" otherwise (carbon and low-alloy steels, also iron of unstated purity with a composition),
    "unknown" without a composition; "" for other base metals. A secondary analysis that relates the base-metal
    scenario to the per-family one."""
    from alloy import composition_inputs
    ci = composition_inputs(d)
    fe = d.BaseMaterial.astype(str).str.strip().to_numpy() == STEEL_GROUP
    pure = (ci.in_Fe >= np.log10(99.5)) & ~(ci.in_C > np.log10(0.02))
    out = np.where(ci.in_Cr >= np.log10(10.5), "stainless", np.where(ci.in_C >= np.log10(2.0), "cast iron",
                   np.where(pure, "pure iron", np.where(ci.notna().any(axis=1), "other iron-based", "unknown"))))
    return np.where(fe, out, "")


def families(d):
    """Per class (--by) of the experiments' rows: rows, papers, compounds, base metal, few_papers."""
    import split as _ts
    d = d[_ts.masks(d, check=False)["dev"]]                          # the development rows (fm_fewshot.py runs on them)
    p = rankm.paper_key(d)
    t = (d.assign(paper=p.to_numpy(), fam=d[BY_COL].astype(str), base=d.BaseMaterial.astype(str))
         .groupby("fam").agg(rows=("y", "size"), papers=("paper", "nunique"), compounds=("compound", "nunique"),
                             base=("base", lambda s: s.mode().iloc[0])))
    t["few_papers"] = t.papers < MIN_PAPERS
    return t.rename_axis("alloy")


MIN_CELL_ROWS = 30          # R2 inside cells / pairs right only where the test rows hold >= 30 rows in cells


def inside_cells(g, cache):
    """R2 inside cells and pairs right (score.py definitions: cells of rankm.cell_key, split by held-out fold, with
    >= 2 compounds among the scored rows) of one (alloy, rep, k, arm) frame g (sample_id, y, pred). NaN where the test rows hold fewer than
    MIN_CELL_ROWS rows in such cells. The cell structure is computed once per set of rows (cache)."""
    import score as _sc
    g = g.sort_values("sample_id", kind="stable")          # the same row set gives the same key whatever the arm's order
    sid = g.sample_id.to_numpy()
    key = (hash(sid.tobytes()) if sid.dtype != object else hash(tuple(sid)), hash(g.fold.to_numpy().astype(int).tobytes()))
    if key not in cache:
        cl = CELL.reindex(sid).to_numpy()
        # a cell is scored inside one held-out fold only: the rows of one cell can sit in different scaffold folds and
        # are then predicted by different models, whose levels differ; centring across them would score that difference
        fo = g.fold.to_numpy().astype(int)
        cl = np.where(cl >= 0, cl * 100 + fo, -1)
        cp = COMP.reindex(sid).to_numpy()
        t = pd.DataFrame({"cl": cl, "c": cp})
        nc = t[cl >= 0].groupby("cl").c.nunique()
        inc = (cl >= 0) & (pd.Series(cl).map(nc).fillna(0).to_numpy() >= 2)
        I, J = [], []
        y = g.y.to_numpy()
        idx = np.flatnonzero(inc)
        for _, ii in pd.Series(idx).groupby(cl[idx]):
            ii = ii.to_numpy()
            a, b = np.meshgrid(ii, ii, indexing="ij")
            ok = (cp[a] != cp[b]) & (y[a] - y[b] > 0)
            I.append(a[ok]); J.append(b[ok])
        cache[key] = (inc, cl, np.concatenate(I) if I else np.zeros(0, int), np.concatenate(J) if J else np.zeros(0, int))
    inc, cl, I, J = cache[key]
    if inc.sum() < MIN_CELL_ROWS:
        return {"r2c": np.nan, "pairs": np.nan, "rows_in_cells": int(inc.sum())}
    y, p = g.y.to_numpy(), g.pred.to_numpy()
    if np.isnan(p[inc]).any():
        return {"r2c": np.nan, "pairs": np.nan, "rows_in_cells": int(inc.sum())}
    r2c = _sc.centred_r2(y[inc], p[inc], cl[inc])
    dp = p[I] - p[J]
    pr = float(((dp > 0) + 0.5 * (dp == 0)).mean()) if len(I) else np.nan
    return {"r2c": r2c, "pairs": pr, "rows_in_cells": int(inc.sum())}


def cells(d, tag=TAG):
    """(alloy, rep, frame of all (k, arm) rows with the stand-in rule applied, with y), one per file."""
    fam_of = d[BY_COL].astype(str)
    files = [f for f in sorted((CACHE / f"fm_fewshot{tag}").glob("*__rep*.parquet"))
             if WITH_QUICK or not f.stem.endswith("__quick")]
    # classes with fewer repetitions than the evaluated ones are the reference runs that
    # fm_finetune.py needs (zinc and the development alloys of fm_finetune_report.py, reps.N_REPS_FT repetitions); they are not scored here
    nrep = pd.Series([f.stem.split("__rep")[0] for f in files]).value_counts()
    if not WITH_QUICK:
        # an EXPLICIT set of reference classes (the extras that only fm_finetune.py
        # needs; cluster/make_cells_final.py checks the same set): exactly repetitions 0..N_REPS_FT-1, left out here.
        # Every other class is evaluated and must have exactly 0..N_REPS-1; anything else stops.
        import re
        import reps
        ref = {re.sub(r"[^A-Za-z0-9]+", "_", a) for a in (REFERENCE_FAMILIES if BY_COL == "alloy_family" else [])}
        for c in nrep.index:
            got = [int(f.stem.split("__rep")[1].split("__")[0]) for f in files if f.stem.split("__rep")[0] == c]
            if c in ref:
                reps.expect(got, reps.N_REPS_FT, f"fm_fewshot_report: reference class {c}")
            else:
                reps.expect(got, reps.N_REPS, f"fm_fewshot_report: class {c}")
        missing = sorted(ref - set(nrep.index))
        if missing:
            raise SystemExit(f"fm_fewshot_report: reference classes without files: {missing}")
        short = sorted(c for c in nrep.index if c in ref)
        if short:
            print("left out (reference classes of fm_finetune.py only): "
                  + ", ".join(f"{c} ({nrep[c]})" for c in short), flush=True)
        files = [f for f in files if f.stem.split("__rep")[0] not in ref]
    for f in files:
        rep = int(f.stem.split("__rep")[1].split("__")[0])
        r = pd.read_parquet(f)
        alloy = fam_of.loc[r.sample_id.iloc[0]]
        r["y"] = d.y.loc[r.sample_id].to_numpy()
        full = r[r.k == "all"]
        out = []
        for k in KS:
            cur = r[r.k == k]
            if k not in ("0", "all"):                       # folds without this k: their "all" cell stands in
                have = set(zip(cur.fold, cur.arm))
                cur = pd.concat([cur, full[[(a, b) not in have for a, b in zip(full.fold, full.arm)]]]).assign(k=k)
            out.append(cur)
        yield alloy, rep, pd.concat(out)


if __name__ == "__main__":
    import split as _ts
    folder = CACHE / f"fm_fewshot{TAG}"
    if not any(folder.glob("*__rep*.parquet")):
        raise SystemExit(f"fm_fewshot_report.py: no prediction files in {folder}. They come from the cluster cells "
                         f"fm_fewshot.py ... --by {BY_COL} --model sar (cluster/cells_final_transfer_*_cpu.txt); fetch them first.")
    d = load()
    d = d[_ts.masks(d)["dev"]].reset_index(drop=True)          # fm_fewshot.py runs on the development rows
    fam = families(d)
    sub = pd.Series(subclass(d), index=d.sample_id)
    CELL = pd.Series(np.asarray(rankm.cell_key(d)), index=d.sample_id)
    COMP = pd.Series(d.compound.astype(str).to_numpy(), index=d.sample_id)
    d = d.set_index("sample_id")
    _pairs_cache = {}
    rows, choice, subrows = [], [], []
    for alloy, rep, r in cells(d):
        if BY_COL == "BaseMaterial" and alloy == STEEL_GROUP:                            # secondary: the iron and steel scenario by sub-class
            r_sub = r.assign(subclass=sub.loc[r.sample_id].to_numpy())
            for (k, arm, sc), g in r_sub.groupby(["k", "arm", "subclass"], sort=False):
                subrows.append({"rep": rep, "k": k, "arm": arm, "subclass": sc, "n_test": len(g), **scores(g.y.to_numpy(), g.pred.to_numpy())})
        n_test = r[r.k == "0"].sample_id.nunique()
        for (k, arm), g in r.groupby(["k", "arm"], sort=False):
            if len(g) < 0.95 * n_test:
                continue
            rows.append({"alloy": alloy, "rep": rep, "k": k, "arm": arm, "n_test": len(g),
                         "n_support": g.groupby("fold").n_support.first().mean(), **scores(g.y.to_numpy(), g.pred.to_numpy()),
                         **inside_cells(g, _pairs_cache)})
        c = r[(r.arm == "own_cv")].drop_duplicates(["k", "fold"])
        choice += [{"alloy": alloy, "rep": rep, "k": k, "choice": ch} for k, ch in zip(c.k, c.choice)]
    runs = pd.DataFrame(rows)
    if runs.empty:
        raise SystemExit(f"no cells in {CACHE / f'fm_fewshot{TAG}'}")
    RESULTS.mkdir(parents=True, exist_ok=True)
    fam.to_csv(RESULTS / f"fm_fewshot{TAG}_families.csv")
    runs.to_csv(RESULTS / f"fm_fewshot{TAG}_runs.csv", index=False)
    m = runs.groupby(["alloy", "k", "arm"]).agg(r2=("r2", "mean"), sd=("r2", "std"), r2c=("r2c", "mean"), r2c_sd=("r2c", "std"),
                                               pairs=("pairs", "mean"), rows_in_cells=("rows_in_cells", "first"),
                                               mae=("mae", "mean"), mae_sd=("mae", "std"),
                                               rho=("rho", "mean"), rho_sd=("rho", "std"), auc70=("auc70", "mean"),
                                               auc80=("auc80", "mean"), reps=("rep", "nunique"),
                                               n_test=("n_test", "first"), n_support=("n_support", "mean")).reset_index()
    m = m.join(fam[["papers", "few_papers"]], on="alloy")
    m["k"] = pd.Categorical(m.k, KS, ordered=True)
    m.sort_values(["alloy", "k", "arm"]).to_csv(RESULTS / f"fm_fewshot{TAG}_long.csv", index=False)
    if choice:
        ch = pd.DataFrame(choice)
        ch = ch.groupby(["k", "choice"]).size().rename("cells").reset_index()
        ch["share"] = ch.cells / ch.groupby("k").cells.transform("sum")
        ch.to_csv(RESULTS / f"fm_fewshot{TAG}_choice.csv", index=False)
    arms = [a for a in OWN_SIDE + POOL_SIDE if a in set(m.arm)]
    wide = m.pivot(index=["alloy", "k"], columns="arm", values="r2").reindex(columns=arms)
    wide = wide.join(m.groupby(["alloy", "k"], observed=True)[["n_test", "papers", "few_papers"]].first())
    order = fam.loc[fam.index.isin(m.alloy)].rows.sort_values(ascending=False).index
    wide = wide.loc[[(a, k) for a in order for k in KS if (a, k) in wide.index]]
    wide.to_csv(RESULTS / f"fm_fewshot{TAG}.csv")
    pd.set_option("display.width", 250, "display.max_columns", 30)
    print(wide.round(2).to_string())

    main = wide[~wide.few_papers.astype(bool)]
    print(f"\nover the {main.index.get_level_values(0).nunique()} families with >= {MIN_PAPERS} papers "
          f"(left out: {', '.join(sorted(set(wide.index.get_level_values(0)) - set(main.index.get_level_values(0)))) or 'none'}): "
          "R2 mean / median per arm")
    for k in KS:
        w = main.xs(k, level="k") if k in main.index.get_level_values(1) else None
        if w is None:
            continue
        print(f"  k {k:>3}: " + "; ".join(f"{a} {w[a].mean():.3f}/{w[a].median():.3f}" for a in arms if a in w and w[a].notna().any()))
    if choice:
        print("\nown_cv: chosen own-side model, share of cells per k\n" + ch.pivot(index="k", columns="choice", values="share")
              .reindex([k for k in KS if k in set(ch.k)]).round(2).fillna(0).to_string())

    # Fig. S1: per-family curves
    show = [("own", "#8C8C8C", "-", "this alloy only (model of the paper)"), ("own_mean", "#8C8C8C", ":", "mean of the support rows"),
            ("own_cv", "#b5651d", "-", "this alloy only, chosen by inner CV"), ("pooled_w", "#1f4e9c", "-", "all alloys + support, weighted"),
            ("same_metal_w", "#2ca02c", "--", "same base metal + support, weighted"), ("other_metal_w", "#d62728", "--", "other base metals + support, weighted")]
    nc = 4
    nr = int(np.ceil(len(order) / nc))
    fig, axes = plt.subplots(nr, nc, figsize=(13, 2.7 * nr + 0.5), sharex=True, squeeze=False)
    for ax, a in zip(axes.ravel(), order):
        for arm, col, ls, lab in show:
            s = m[(m.alloy == a) & (m.arm == arm)].sort_values("k")
            if s.empty:
                continue
            x = [KS.index(k) for k in s.k]
            ax.errorbar(x, s.r2, yerr=s.sd.fillna(0), color=col, ls=ls, marker="o", ms=2.5, lw=1.1, capsize=1.5, label=lab)
        ax.axhline(0, color="0.6", lw=0.6)
        f = fam.loc[a]
        ax.set_title(f"{a} ({int(f.rows):,} values, {int(f.papers)} papers)" + (" *" if f.few_papers else ""), fontsize=8.5)
        ax.set_xticks(range(len(KS)), KS, fontsize=7.5)
        lo = np.nanmin(m[m.alloy == a].r2)
        ax.set_ylim(max(-0.6, lo - 0.05), max(0.7, np.nanmax(m[m.alloy == a].r2) + 0.05))
        cut = m[(m.alloy == a) & m.arm.isin([s_[0] for s_ in show]) & (m.r2 < -0.6)]
        for _, q in cut.iterrows():                                  # points below the axis: marked, value printed
            ax.annotate(f"{q.r2:.2f}", (KS.index(q.k), -0.6), xytext=(0, 3), textcoords="offset points", fontsize=5.5,
                        ha="center", va="bottom", color="0.3", arrowprops=dict(arrowstyle="-|>", lw=0.5, color="0.3"))
    for ax in axes.ravel()[len(order):]:
        ax.set_visible(False)
    for ax in axes[-1]:
        ax.set_xlabel("compounds measured on the alloy (k)")
    for ax in axes[:, 0]:
        ax.set_ylabel("R² on held-out scaffolds")
    axes[0, 0].legend(fontsize=6.5, frameon=False)
    fig.text(0.01, 0.002, f"* fewer than {MIN_PAPERS} papers: not in the means over families. The axis is cut at -0.6; "
             "values below are printed at the lower edge.", fontsize=7)
    fig.tight_layout(rect=(0, 0.015, 1, 1))
    (WORK / "figs").mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(WORK / "figs" / f"n_fewshot{TAG}_report.{ext}", dpi=200)       # new name: the manuscript's figures stay

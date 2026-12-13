"""Paper hold-out: can the compact model be kept from learning the fingerprint of a paper (material + conditions)?

    python s6_paper_variants.py [--reps 3] [--variants base,with_ppm,...] [--report]

Same folds and seeds as fm_run.py --split study (data.load paper_group, group_folds(paper_group, 5, rep)). Compact model as
lgbm_sar (sar.py + conditions + material). Variants:

    base      as lgbm_sar in fm_run.py: material = data.MATERIAL_DEFAULT (design block "mat"), molecule = sar.py +
              active_metal
    with_ppm  with log_conc_ppm as well (the molar mass reaches the model through mM and ppm)
    family    material = alloy family + base metal, no composition (a printed composition is a lab fingerprint)
    leaf200   min_child_samples 200: every leaf holds at least 200 training rows, so it cannot isolate a small paper
    pweight   row weight 1/sqrt(rows of the paper), mean 1: large papers count less
    es_paper  number of trees by early stopping on 20 % of the training papers (patience 100, at most 3,000 trees),
              then the model is refitted on all training rows with that number
    all       family + leaf200 + pweight + es_paper
    all_cond  all, without the molecule
    base_cond base, without the molecule (lgbm_cond of fm_run.py)
    with_ppm_cond  with_ppm, without the molecule (how much the molar mass gives the arm without the molecule)

Scores per repetition on the held-out papers (every row once): R2 on rows, R2 of the paper means, R2 inside papers
(both sides centred per paper), Spearman inside a paper (papers with >= 5 rows, weighted by rows). On the training
rows of each fold (in-sample, mean over the folds): R2 and R2 of the paper means; the gap between the training and the
held-out paper means is a measure of what the model has learnt about the papers it has seen.

Writes cache/s6_pred/<variant>__rep<R>.parquet, results/s6_paper_variants_runs.csv and results/s6_paper_variants.csv.
"""
import sys
import time
from pathlib import Path

import lightgbm as lgb
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import rankm
import sar
from data import CACHE, MATERIAL_DEFAULT, RESULTS, design, load
from models import LGBM, group_folds

OUT = CACHE / "s6_pred"
ALL = ["base", "base_cond", "with_ppm", "with_ppm_cond", "family", "leaf200", "pweight", "es_paper", "all", "all_cond"]
REPS = int(sys.argv[sys.argv.index("--reps") + 1]) if "--reps" in sys.argv else 3
VARIANTS = sys.argv[sys.argv.index("--variants") + 1].split(",") if "--variants" in sys.argv else ALL
OPTS = {"base": set(), "base_cond": {"nomol"}, "with_ppm": {"ppm"}, "with_ppm_cond": {"ppm", "nomol"},
        "family": {"family"}, "leaf200": {"leaf200"}, "pweight": {"pweight"}, "es_paper": {"es"},
        "all": {"family", "leaf200", "pweight", "es"}, "all_cond": {"family", "leaf200", "pweight", "es", "nomol"}}


def features(d, opt):
    mat = ("mat:family",) if "family" in opt else ("mat",)
    X = design(d, ("cond",) + mat)
    if "ppm" in opt and "log_conc_ppm" not in X:
        X.insert(1, "log_conc_ppm", d.log_conc_ppm.to_numpy())
    if "nomol" not in opt:
        X = pd.concat([sar.features(d), design(d, ("ion",)), X], axis=1)
    return X.set_axis([f"f{i}" for i in range(X.shape[1])], axis=1)      # LightGBM refuses ":" and "/" in names


def paper_scores(y, p, paper):
    pid = pd.factorize(paper)[0]
    n = np.bincount(pid)
    yb, pb = np.bincount(pid, y) / n, np.bincount(pid, p) / n
    ss_b = (n * (yb - y.mean()) ** 2).sum()
    yc, pc = y - yb[pid], p - pb[pid]
    return {"r2": 1 - ((y - p) ** 2).sum() / ((y - y.mean()) ** 2).sum(),
            "r2_between": 1 - (n * (yb - pb) ** 2).sum() / ss_b,
            "r2_within": 1 - ((yc - pc) ** 2).sum() / (yc ** 2).sum()}


def rho_within(y, p, paper):
    t = pd.DataFrame({"y": y, "p": p, "g": paper})
    num = den = 0.0
    for _, s in t.groupby("g", sort=False):
        if len(s) >= 5 and s.y.nunique() > 1 and s.p.nunique() > 1:
            num += len(s) * spearmanr(s.y, s.p).statistic
            den += len(s)
    return num / den if den else float("nan")    # no paper with varying predictions (the mean arm on the paper hold-out)


def fit(X, y, w, paper, opt, seed):
    params = dict(LGBM, random_state=seed)
    if "leaf200" in opt:
        params["min_child_samples"] = 200
    if "es" in opt:
        inner = group_folds(paper, 5, seed + 1000)
        v = inner == 0
        m = lgb.LGBMRegressor(**dict(params, n_estimators=3000))
        m.fit(X[~v], y[~v], sample_weight=None if w is None else w[~v], eval_set=[(X[v], y[v])],
              eval_sample_weight=None if w is None else [w[v]], callbacks=[lgb.early_stopping(100, verbose=False)])
        params["n_estimators"] = max(int(m.best_iteration_), 20)
    m = lgb.LGBMRegressor(**params)
    m.fit(X, y, sample_weight=w)
    return m, params["n_estimators"]


def run(d, variant, rep):
    target = OUT / f"{variant}__{MATERIAL_DEFAULT}__rep{rep}.parquet"    # keyed by the default material
    if target.exists():
        return pd.read_parquet(target), None
    opt = OPTS[variant]
    y = d.y.to_numpy()
    paper = rankm.paper_key(d).astype(str).to_numpy()
    folds = group_folds(d.paper_group, 5, rep)
    X = features(d, opt)
    w_all = None
    if "pweight" in opt:
        n = pd.Series(paper).map(pd.Series(paper).value_counts()).to_numpy()
        w_all = 1 / np.sqrt(n)
    pred, train, trees = np.full(len(y), np.nan), [], []
    for j in range(5):
        te, tr = folds == j, folds != j
        w = None if w_all is None else w_all[tr] / w_all[tr].mean()
        m, nt = fit(X[tr], y[tr], w, paper[tr], opt, rep)
        pred[te] = m.predict(X[te])
        train.append(paper_scores(y[tr], m.predict(X[tr]), paper[tr]))
        trees.append(nt)
    t = pd.DataFrame({"sample_id": d.sample_id, "fold": folds, "pred": pred})
    OUT.mkdir(parents=True, exist_ok=True)
    t.to_parquet(target, index=False)
    extra = {f"train_{k}": float(np.mean([s[k] for s in train])) for k in ("r2", "r2_between")}
    extra["trees"] = float(np.mean(trees))
    return t, extra


if __name__ == "__main__":
    import data as _e7_guard
    _e7_guard.unconverted(__file__)   # the main part of this script is an older side experiment; features() is used by the g_ scripts
    t0 = time.time()
    d = load()
    y = d.y.to_numpy()
    paper = rankm.paper_key(d).astype(str).to_numpy()
    runs_f = RESULTS / "s6_paper_variants_runs.csv"
    old = pd.read_csv(runs_f) if runs_f.exists() else pd.DataFrame(columns=["variant", "rep"])
    rows = [r for r in old.to_dict("records")]
    have = {(r["variant"], int(r["rep"])) for r in rows if r.get("material") == MATERIAL_DEFAULT}
    rows = [r for r in rows if r.get("material") == MATERIAL_DEFAULT]
    if "--report" not in sys.argv:
        for variant in VARIANTS:
            for rep in range(REPS):
                if (variant, rep) in have:
                    continue
                t, extra = run(d, variant, rep)
                p = t.set_index("sample_id").pred.reindex(d.sample_id).to_numpy()
                r = {"variant": variant, "rep": rep, "material": MATERIAL_DEFAULT, **paper_scores(y, p, paper), "rho_within": rho_within(y, p, paper),
                     **(extra or {})}
                rows.append(r)
                pd.DataFrame(rows).to_csv(runs_f, index=False)
                print(f"{time.time() - t0:6.0f} s  {variant:9s} rep {rep}: R2 {r['r2']:.3f}, between {r['r2_between']:.3f}, "
                      f"within {r['r2_within']:.3f}, rho {r['rho_within']:.3f}, train R2 {r.get('train_r2', np.nan):.3f}, "
                      f"train between {r.get('train_r2_between', np.nan):.3f}, trees {r.get('trees', np.nan):.0f}", flush=True)
    r = pd.DataFrame(rows)
    s = r.groupby("variant").agg(reps=("rep", "nunique"), **{c: (c, "mean") for c in r.columns if c not in ("variant", "rep", "material")})
    s["r2_sd"] = r.groupby("variant").r2.std()
    s = s.reindex([v for v in ALL if v in s.index])
    s.round(4).to_csv(RESULTS / "s6_paper_variants.csv")
    pd.set_option("display.width", 200)
    print(s.round(3).to_string())

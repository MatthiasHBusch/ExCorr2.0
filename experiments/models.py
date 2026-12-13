"""Grouped cross-validation, the classical models and the scores of the ExCorr 2.0 paper experiments."""
import os
import warnings

import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import mean_absolute_error, r2_score

LGBM = dict(n_estimators=500, learning_rate=0.05, num_leaves=63, min_child_samples=10, subsample=0.8,
            subsample_freq=1, colsample_bytree=0.3, reg_lambda=1.0, verbose=-1, n_jobs=int(os.environ.get("SLURM_CPUS_PER_TASK", 8)))

# group_folds: a partition is accepted when (largest fold - smallest fold) / mean fold size <= MAX_SPREAD (in rows)
MAX_SPREAD = 0.25
FOLD_TRIES = 500


def _assign(n, order, k):
    """Groups in `order` (indices into the sizes n), each to the fold with the fewest rows so far."""
    load, fold = [0] * k, np.empty(len(n), dtype=int)
    for i in order:
        j = load.index(min(load))
        fold[i] = j
        load[j] += int(n[i])
    return fold, np.asarray(load, float)


def group_folds(groups, k=5, seed=0):
    """Fold number (0..k-1) per row; all rows of a group go to one fold.

    Random assignment: the groups are put in a random order and each goes to the fold
    with the fewest rows so far. A partition whose fold sizes differ too much ((largest - smallest) / mean fold size
    above MAX_SPREAD = 0.25) is rejected and a new order is drawn; after FOLD_TRIES draws the most even one is kept
    (with a warning). Finally the fold labels are permuted at random, so fold 0 is not the fold of the first group.
    The groups are not sorted by size before the assignment, so large groups do not land in the same fold in every
    repetition. The same (groups, k, seed) gives the same folds; the group names are
    sorted first, so the result does not depend on the row order."""
    g = pd.Series(np.asarray(groups, dtype=object)).astype(str)
    sizes = g.value_counts().sort_index()
    n = sizes.to_numpy()
    rng = np.random.default_rng(seed)
    best, best_spread = None, np.inf
    for _ in range(FOLD_TRIES):
        fold, load = _assign(n, rng.permutation(len(n)), k)
        spread = (load.max() - load.min()) / load.mean()
        if spread < best_spread:
            best, best_spread = fold, spread
        if spread <= MAX_SPREAD:
            break
    if best_spread > MAX_SPREAD:
        warnings.warn(f"group_folds: no partition within the size rule in {FOLD_TRIES} draws; spread {best_spread:.2f} "
                      f"(largest group {n.max()} of {n.sum()} rows, k {k})")
    relabel = rng.permutation(k)
    return g.map(dict(zip(sizes.index, relabel[best]))).to_numpy().astype(int)


def fit_predict(Xtr, ytr, Xte, model="lgbm", seed=0, params=None):
    if model == "lgbm":
        import lightgbm as lgb
        m = lgb.LGBMRegressor(**dict(LGBM, **(params or {})), random_state=seed)
        m.fit(Xtr, ytr)
        return m.predict(Xte)
    if model == "mean":
        return np.full(len(Xte), float(np.mean(ytr)))
    raise ValueError(model)


# ---------------------------------------------------------------- LightGBM tuned by an inner group cross-validation
LGBM_GRID = {"num_leaves": [15, 31, 63, 127, 255], "min_child_samples": [5, 10, 20, 50, 100, 200],
             "lr_trees": [(0.1, 250), (0.05, 500), (0.03, 800), (0.02, 1200)], "colsample_bytree": [0.1, 0.3, 0.5, 0.8],
             "subsample": [0.7, 0.8, 1.0], "reg_lambda": [0.0, 1.0, 10.0]}


def lgbm_settings(n=20, seed=0):
    """n settings: the default LGBM first, then distinct random draws from LGBM_GRID (fixed by seed)."""
    rng = np.random.default_rng(seed)
    out = [{}]
    while len(out) < n:
        s = {k: v[rng.integers(len(v))] for k, v in LGBM_GRID.items()}
        lr, trees = s.pop("lr_trees")
        s.update(learning_rate=lr, n_estimators=trees)
        if s not in out:
            out.append(s)
    return out


def lgbm_inner_tuned(Xtr, ytr, gtr, Xte, seed=0, n_settings=20, inner_k=3, log=None):
    """Random search over lgbm_settings by an inner group cross-validation on the training rows only (groups gtr:
    the groups of the outer split, so the inner validation holds out whole scaffolds / papers like the outer test),
    then the best setting (lowest pooled inner RMSE) refitted on all training rows. Returns (prediction, setting,
    table of the inner scores). The test rows are not used for the choice."""
    inner = group_folds(gtr, inner_k, seed + 7919)
    ytr = np.asarray(ytr)
    rows = []
    for i, s in enumerate(lgbm_settings(n_settings, seed=0)):
        p = np.full(len(ytr), np.nan)
        for j in range(inner_k):
            v = inner == j
            p[v] = fit_predict(Xtr[~v], ytr[~v], Xtr[v], "lgbm", seed, s)
        rmse = float(np.sqrt(np.mean((ytr - p) ** 2)))
        rows.append({"setting": i, **s, "inner_rmse": rmse})
        if log:
            log(f"    setting {i} {s}: inner RMSE {rmse:.2f}")
    t = pd.DataFrame(rows)
    best = lgbm_settings(n_settings, seed=0)[int(t.inner_rmse.idxmin())]
    return fit_predict(Xtr, ytr, Xte, "lgbm", seed, best), best, t


def cv_predict(X, y, folds, model="lgbm", seed=0, train_extra=None):
    """Out-of-fold predictions. train_extra = (X, y, folds): rows added to every training fold except those whose
    fold number equals the held-out fold (so a shared split keeps held-out groups out of the extra rows too)."""
    pred = np.full(len(y), np.nan)
    for j in np.unique(folds):
        te = folds == j
        Xtr, ytr = X[~te], y[~te]
        if train_extra is not None:
            Xe, ye, fe = train_extra
            keep = fe != j
            Xtr = pd.concat([Xtr, Xe[keep]], ignore_index=True)
            ytr = np.concatenate([ytr, ye[keep]])
        if len(ytr) == 0:
            continue
        pred[te] = fit_predict(Xtr, ytr, X[te], model, seed)
    return pred


def scores(y, p):
    ok = ~np.isnan(p)
    y, p = np.asarray(y)[ok], np.asarray(p)[ok]
    if len(y) < 3:
        return {"n": int(len(y)), "r2": np.nan, "mae": np.nan, "rho": np.nan}
    return {"n": int(len(y)), "r2": float(r2_score(y, p)), "mae": float(mean_absolute_error(y, p)),
            "rho": float(spearmanr(y, p).statistic)}


def compound_scores(y, p, compound):
    """Scores on per-compound means: how well the model ranks inhibitors, with the conditions averaged out."""
    t = pd.DataFrame({"y": y, "p": p, "c": np.asarray(compound)}).dropna().groupby("c").mean()
    return {f"cmp_{k}": v for k, v in scores(t.y.to_numpy(), t.p.to_numpy()).items()}


# ------------------------------------------------- metrics with row weights (for the bootstrap over papers)
METRICS = ("r2", "mae", "rho", "auc70", "auc80")


class Metrics:
    """R2, MAE, Spearman and AUROC for "IE >= 70" and "IE >= 80" (the prediction as the score) of one set of
    predictions, with optional row weights. A weight w counts a row w times, so the weights of a bootstrap over papers
    (number of times the row's paper was drawn) give exactly the metrics of the resampled rows, ties included,
    without building the resample. Sorting is done once here; each weighted call costs a few bincounts."""

    def __init__(self, y, p):
        self.y, self.p = np.asarray(y, float), np.asarray(p, float)
        self.uy, self.iy = np.unique(self.y, return_inverse=True)
        self.up, self.ip = np.unique(self.p, return_inverse=True)
        # y is IP (data.TARGET); "IE >= 70 / 80" is y >= IP of 70 / 80 (0.523 / 0.699)
        from data import ip_of
        self.pos = {70: self.y >= float(ip_of(70.0)), 80: self.y >= float(ip_of(80.0))}

    @staticmethod
    def _midrank(inv, w, m):
        W = np.bincount(inv, w, minlength=m)
        return (np.cumsum(W) - W + (W + 1) / 2)[inv]

    def __call__(self, w=None):
        y, p = self.y, self.p
        w = np.ones(len(y)) if w is None else np.asarray(w, float)
        sw = w.sum()
        ybar = (w * y).sum() / sw
        out = {"r2": 1 - (w * (y - p) ** 2).sum() / (w * (y - ybar) ** 2).sum(), "mae": (w * np.abs(y - p)).sum() / sw}
        ry, rp = self._midrank(self.iy, w, len(self.uy)), self._midrank(self.ip, w, len(self.up))
        my, mp = (w * ry).sum() / sw, (w * rp).sum() / sw
        cov = (w * (ry - my) * (rp - mp)).sum()
        out["rho"] = cov / np.sqrt((w * (ry - my) ** 2).sum() * (w * (rp - mp) ** 2).sum())
        for t, pos in self.pos.items():
            wp = np.bincount(self.ip, w * pos, minlength=len(self.up))
            wn = np.bincount(self.ip, w * ~pos, minlength=len(self.up))
            below = np.cumsum(wn) - wn
            den = wp.sum() * wn.sum()
            out[f"auc{t}"] = float((wp * (below + 0.5 * wn)).sum() / den) if den > 0 else np.nan
        return {k: float(v) for k, v in out.items()}


def paper_weights(paper, B=1000, seed=0):
    """B x rows matrix of bootstrap weights: papers drawn with replacement, a row weighs as often as its paper was
    drawn. The same matrix serves every arm and repetition, so differences are paired."""
    pid = pd.factorize(np.asarray(paper))[0]
    n = pid.max() + 1
    rng = np.random.default_rng(seed)
    counts = rng.multinomial(n, np.full(n, 1.0 / n), size=B)
    return counts[:, pid].astype(np.float32)


def _mean_over(Ms, w=None):
    v = [M(w) for M in Ms]
    return np.array([np.mean([x[m] for x in v]) for m in METRICS])


def summarise(preds, y, W=None, ref=None, k=5, fixed=False):
    """Scores of several repetitions of one arm (preds: rep -> predictions on the same rows as y), as a flat dict.

    Per metric of METRICS: the mean over the repetitions (each repetition scored on all its rows), the SD over the
    repetitions, and with W (paper_weights) the 2.5 / 97.5 percentiles of that mean over the bootstrap draws (`_lo`,
    `_hi`): test papers resampled, the trained models fixed, so the interval says how much the score depends on which
    papers are in the test set, not how much it depends on the training set.
    ref (rep -> predictions of a reference arm on the same rows): also the difference arm - reference on the
    repetitions both have: mean (`d_<m>`), SD over repetitions, a corrected resampled t interval (`d_<m>_nb_lo/hi`) and
    the paired paper-bootstrap interval (`d_<m>_lo/hi`).
    The corrected interval (Nadeau-Bengio; Bouckaert-Frank for R x K-fold CV) is defined for one difference per fold,
    variance factor 1/(RK) + n_test/n_train with n_test/n_train = 1/(K-1). Here one difference per repetition is used,
    computed on the pooled out-of-fold rows of its K folds; its variance is about 1/K of the fold-level one, so the
    factor becomes 1/R + K/(K-1).
    fixed=True (splits whose folds are the same in every repetition: metal, time, alloy): the repetitions differ only
    in the model seed, so the SD over repetitions and the corrected interval say nothing about the split; the SDs are
    kept (labelled by the caller), the corrected interval is NaN, and the paper bootstrap is the interval to read."""
    reps = sorted(preds)
    M = {r: Metrics(y, preds[r]) for r in reps}
    per = pd.DataFrame([M[r]() for r in reps], index=reps)
    out = {"reps": len(reps)}
    for m in METRICS:
        out[m], out[f"{m}_sd"] = per[m].mean(), per[m].std(ddof=1) if len(reps) > 1 else np.nan
    if W is not None:
        boot = np.array([_mean_over([M[r] for r in reps], w) for w in W])
        for i, m in enumerate(METRICS):
            out[f"{m}_lo"], out[f"{m}_hi"] = np.nanpercentile(boot[:, i], [2.5, 97.5])
    if ref is not None:
        common = [r for r in reps if r in ref]
        if common:
            from scipy.stats import t as tdist
            R = {r: Metrics(y, ref[r]) for r in common}
            dif = pd.DataFrame([{m: per.loc[r, m] - R[r]()[m] for m in METRICS} for r in common])
            out["d_reps"] = len(common)
            for m in METRICS:
                out[f"d_{m}"] = dif[m].mean()
                if len(common) > 1:
                    sd = dif[m].std(ddof=1)
                    half = tdist.ppf(0.975, len(common) - 1) * np.sqrt((1 / len(common) + k / (k - 1)) * sd ** 2)
                    out[f"d_{m}_sd"] = sd
                    out[f"d_{m}_nb_lo"], out[f"d_{m}_nb_hi"] = (np.nan, np.nan) if fixed else (out[f"d_{m}"] - half,
                                                                                               out[f"d_{m}"] + half)
            if W is not None:
                boot = np.array([_mean_over([M[r] for r in common], w) - _mean_over([R[r] for r in common], w) for w in W])
                for i, m in enumerate(METRICS):
                    out[f"d_{m}_lo"], out[f"d_{m}_hi"] = np.nanpercentile(boot[:, i], [2.5, 97.5])
    return out

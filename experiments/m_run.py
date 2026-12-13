"""Molecule descriptions and molecule-effect models on the paper hold-out (LightGBM, models.LGBM).

    python m_run.py --arm A [--reps 0,1,2] [--target ip|ie] [--val | --final] [--force]

--val: paper CV on the development rows (split.masks dev:
every row of the paper groups of the 10 steel test papers removed; every other paper included),
group_folds(paper_group, 5, rep) = the folds of fm_run.py --split study; files
cache/m_m2/pred/dev_<target>__<arm>__rep<R>.parquet; scored by val_desc.py.
--final: one fit per seed in --reps on all development rows, predictions for the 684 test rows; files
cache/m_m2/pred/test_<target>__<arm>__seed<R>.parquet.
Without either flag: refused (the CV over all rows would hold the test papers).
--newcomp (with --final): training without the development rows of the test compounds; files test_<target>_newcomp__...
Structure-fitted parts (PCA of CheMeleon, the Mordred filter) use the parent structures of the development rows only,
never labels. MOL "full": RDKit descriptors + Morgan counts (data.mol_features).

Target: ip (default) = inhibition power from d.IE (m_common.ip_target: IE capped at data.IE_CAP,
accelerators kept, negative IP). Predictions are not capped; d.y is IP, so the target ie is refused (m_common.Scorer).

Folds: models.group_folds(d.paper_group, 5, rep) = the study split of fm_run.py (checked against the cached fold
column). Writes cache/m_m2/pred/<target>__<arm>__rep<R>.parquet (sample_id, fold, pred).

Molecule descriptions (MOL):
    sar          sar.py, 13 numbers + 33 groups (the compact description)
    chem         CheMeleon frozen embedding of the parent structure (2048-d; m_chemeleon_embed.py)
    chemsalt     the same of the SMILES as stored (salt / complex with its counter-ions)
    chemNN       PCA of chem to NN components; the PCA is fitted on the embeddings of all unique parent structures of
                 the table (no labels; transductive over structures, not over values)
    mordred      Mordred 2D of the parent, filtered without labels over all unique parents: columns with > 20 % NaN,
                 constant columns, then greedy removal of columns with |Pearson r| > 0.99 to an earlier kept column
    a+b          concatenation
Arms:
    reg:<MOL>          target IP (d.y); inputs MOL + active_metal + conditions + material base+comp (as lgbm_sar@base+comp)
    cellc:<MOL>        target IE minus the mean IE of its cell (rows of the training folds in cells of identical
                       conditions with >= 2 compounds); inputs: MOL only
    cellcx:<MOL>       the same with active_metal + conditions + material base+comp as extra inputs (the molecule
                       effect may depend on metal and medium)
    paperc:<MOL>       target IE minus the mean IE of its paper (all training rows); inputs: MOL only
    rank:<MOL>         LightGBM lambdarank, one query per cell (training rows in cells with >= 2 compounds), relevance
                       round(IE / 5) (0..20; target ip: round(10 IP) clipped to 0..40; accelerators (IP < 0) collapse to relevance 0, a label clip of this side arm, not a prediction clip), inputs MOL only
An earlier analysis already ran: paper-centred target with all inputs, a mixed model, lambdarank per paper with all
inputs, all on the compact description. The arms here differ: the cell as unit, molecule-only inputs.
"""
import sys
import time

import lightgbm as lgb
import numpy as np
import pandas as pd

import m_common as mc
import sar
from data import design, load
from models import LGBM, group_folds

PRED = mc.OUT / "pred"


def arg(name, default):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


_cache = {}


def chem_table(kind="parent"):
    if "chem" not in _cache:
        _cache["chem"] = pd.read_parquet(mc.OUT / "chemeleon.parquet")
    return _cache["chem"]


def parents_of(d):
    t = pd.read_csv(mc.OUT / "smiles.csv").set_index("smiles").parent
    return t.loc[d.isomeric_SMILES].to_numpy()


def mordred_filtered(fit_parents):
    if "mordred" in _cache:
        return _cache["mordred"]
    m = pd.read_parquet(mc.OUT / "mordred_raw.parquet")
    mfit = m.loc[sorted(set(fit_parents))]
    n0 = m.shape[1]
    cols = mfit.columns[(mfit.isna().mean() <= 0.2).to_numpy() & (mfit.std() > 0).to_numpy()]
    mfit = mfit[cols]
    c = mfit.fillna(mfit.median()).corr().abs().to_numpy()
    keep = []
    for i in range(c.shape[0]):
        if not any(c[i, j] > 0.99 for j in keep):
            keep.append(i)
    m = m[cols[keep]]
    print(f"mordred: {n0} descriptors -> {m.shape[1]} (filter fitted on {len(mfit)} parents) after the NaN / constant / correlation filter", flush=True)
    _cache["mordred"] = m
    return m


def mol_block(d, name, fit_parents=None):
    fit_parents = parents_of(d) if fit_parents is None else fit_parents
    parts = []
    for b in name.split("+"):
        if b == "sar":
            x = sar.features(d)
        elif b == "chem":
            x = chem_table().loc[parents_of(d)]
        elif b == "chemsalt":
            x = chem_table().loc[d.isomeric_SMILES]
        elif b.startswith("chem") and b[4:].isdigit():
            from sklearn.decomposition import PCA
            k = int(b[4:])
            E = chem_table()
            P = sorted(set(fit_parents))
            pca = PCA(k, random_state=0).fit(E.loc[P].to_numpy())
            print(f"PCA {k}: {pca.explained_variance_ratio_.sum():.3f} of the variance of {len(P)} parents", flush=True)
            x = pd.DataFrame(pca.transform(E.loc[parents_of(d)].to_numpy()), columns=[f"pc{i}" for i in range(k)])
        elif b == "mordred":
            x = mordred_filtered(fit_parents).loc[parents_of(d)]
        elif b == "full":           # RDKit descriptors + Morgan counts of the parent (data.mol_features)
            from data import mol_features
            x = mol_features(sorted(d.isomeric_SMILES.unique())).loc[d.isomeric_SMILES]
        else:
            raise ValueError(b)
        parts.append(x.reset_index(drop=True).add_prefix(b + "_"))
    return pd.concat(parts, axis=1)


def context(d):
    return design(d, ("ion", "cond", "mat:base+comp"))


def features(d, arm, fit_parents=None):
    kind, mol = arm.split(":")
    X = mol_block(d, mol, fit_parents)
    if kind in ("reg", "cellcx"):
        X = pd.concat([X, context(d)], axis=1)
    return X.set_axis([f"f{i}" for i in range(X.shape[1])], axis=1)


def centre(v, g):
    g = pd.factorize(g)[0]
    return v - (np.bincount(g, v) / np.bincount(g))[g]


def fit_predict(kind, X, y, S, ti, te_rows, seed, target):
    """Fit arm `kind` on rows ti (indices into X / y / S) and predict the rows te_rows."""
    if kind == "reg":
        m = lgb.LGBMRegressor(**LGBM, random_state=seed).fit(X.iloc[ti], y[ti])
        q = m.predict(X.iloc[te_rows])
        return q              # not clipped, not capped (no clipping of predictions anywhere)
    if kind in ("cellc", "cellcx"):
        ti = ti[S.inc[ti]]
        return lgb.LGBMRegressor(**LGBM, random_state=seed).fit(X.iloc[ti], centre(y[ti], S.cell[ti])).predict(X.iloc[te_rows])
    if kind == "paperc":
        return lgb.LGBMRegressor(**LGBM, random_state=seed).fit(X.iloc[ti], centre(y[ti], S.paper[ti])).predict(X.iloc[te_rows])
    if kind == "rank":
        ti = ti[S.inc[ti]]
        ti = ti[np.argsort(S.cell[ti], kind="stable")]
        _, cnt = np.unique(S.cell[ti], return_counts=True)
        rk = lgb.LGBMRanker(objective="lambdarank", n_estimators=500, learning_rate=0.05, num_leaves=63,
                            min_child_samples=10, subsample=0.8, subsample_freq=1, colsample_bytree=0.3,
                            reg_lambda=1.0, label_gain=list(range(41)), verbose=-1, n_jobs=LGBM["n_jobs"],
                            random_state=seed)
        rel = np.round(y[ti] / 5) if target == "ie" else np.round(10 * y[ti])
        rk.fit(X.iloc[ti], np.clip(rel, 0, 40).astype(int), group=cnt)      # 0..40: IP up to 4.0 (cap 99.99)
        return rk.predict(X.iloc[te_rows])
    raise ValueError(kind)


if __name__ == "__main__":
    ARM = arg("--arm", "reg:sar")
    REPS = [int(r) for r in arg("--reps", "0,1,2").split(",")]
    kind = ARM.split(":")[0]
    TARGET = arg("--target", "ip")
    VAL, FINAL = "--val" in sys.argv, "--final" in sys.argv
    PRED.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    d = load()
    # --val is the paper CV on the DEVELOPMENT frame (split.masks dev: the
    # paper groups of the 10 test papers removed; every other paper included); every structure-fitted
    # part (PCA, Mordred filter) is fitted on the parents of that frame; files dev_ip__<arm>__rep<R>.parquet.
    # --final: one fit on the development rows, predictions of the test rows. Without either flag: refused (it would
    # put the test papers into a cross-validation, as c_compare.py refuses its CV splits).
    import split as tsplit
    if not (VAL or FINAL):
        raise SystemExit("m_run.py: give --val (paper CV on the development rows) or --final; the CV over all rows "
                         "would hold the steel test papers")
    mk = tsplit.masks(d)
    NEWCOMP = "--newcomp" in sys.argv          # --final only: the development rows of the test compounds left out too
    if NEWCOMP and not FINAL:
        raise SystemExit("--newcomp only with --final")
    keep, test_rows = mk["dev_newcomp" if NEWCOMP else "dev"], mk["test"]
    if VAL:
        d = d[keep].reset_index(drop=True)
        keep = np.ones(len(d), bool)
        print(f"development frame: {len(d)} rows", flush=True)
    S = mc.Scorer(d, TARGET)
    y = S.y
    fit_parents = parents_of(d[keep])
    X = features(d, ARM, fit_parents)
    print(f"{ARM}: {X.shape[1]} inputs ({time.time() - t0:.0f} s)", flush=True)
    tag = ("dev_" if VAL else "test_") + TARGET + ("_newcomp" if NEWCOMP else "")
    for rep in REPS:
        if FINAL:
            f = PRED / f"{tag}__{ARM.replace(':', '__')}__seed{rep}.parquet"
            if f.exists() and "--force" not in sys.argv:
                print(f"{f.name} exists"); continue
            te = np.flatnonzero(test_rows)
            p = fit_predict(kind, X, y, S, np.flatnonzero(keep), te, rep, TARGET)
            pd.DataFrame({"sample_id": d.sample_id.to_numpy()[te], "pred": p,
                          "train_variant": "newcomp" if NEWCOMP else "dev"}).to_parquet(f, index=False)
            print(f"{ARM} seed {rep}: test predictions written ({time.time() - t0:.0f} s)", flush=True)
            continue
        f = PRED / f"{tag}__{ARM.replace(':', '__')}__rep{rep}.parquet"
        if f.exists() and "--force" not in sys.argv:
            print(f"{f.name} exists")
            continue
        folds = group_folds(d.paper_group.astype(str).to_numpy(), 5, rep)
        ref = mc.FM / f"study__lgbm_sar__rep{rep}.parquet"       # fm_run.py --split study on the development rows
        if not ref.exists() and "--no-fold-check" not in sys.argv:     # no silent skip of the fold check
            raise SystemExit(f"m_run --val: {ref} missing, so the fold check cannot run; fetch the study files first "
                             "(or pass --no-fold-check explicitly for a test)")
        if ref.exists():
            r = pd.read_parquet(ref, columns=["sample_id", "fold"]).set_index("sample_id").fold.reindex(d.sample_id).to_numpy()
            assert (r == folds).all(), "folds differ from fm_run.py --split study"
        pred = np.full(len(y), np.nan)
        for j in range(5):
            te = np.flatnonzero(folds == j)
            pred[te] = fit_predict(kind, X, y, S, np.flatnonzero(folds != j), te, rep, TARGET)
            print(f"  rep {rep} fold {j} ({time.time() - t0:.0f} s)", flush=True)
        pd.DataFrame({"sample_id": d.sample_id, "fold": folds, "pred": pred}).to_parquet(f, index=False)
        print(f"{ARM} rep {rep}: written ({time.time() - t0:.0f} s)", flush=True)

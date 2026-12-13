"""Target IP (accelerators kept), material base+comp, development rows only (split.masks), predictions not clipped.

FM few-shot: how many compounds measured on a new alloy does the all-alloy model need, against models that use the
alloy's own data only?

    python fm_fewshot.py --alloy "<class>" [--by BaseMaterial|alloy_family] [--rep R] [--model sar|full] [--quick] [--force]

Target class T: a value of the column --by (scen.py): a base metal (`BaseMaterial`, e.g. "Fe", the default) or an
alloy family (`alloy_family`, e.g. "mild steel"). Which classes are run is decided in cluster/make_cells_final.py. "Family"
below means the class. Scaffold folds over the whole dataset (as everywhere); the test rows are T's rows of the
held-out fold. From T's remaining rows, k compounds are drawn as the support set (all their rows). Folds, test rows
and support sets are defined in scen.py and shared with the network arms (fm_finetune.py): every arm of a (fold, k)
is scored on the same test rows, support sets are nested, only the training rows change.

Arms per k (k = 0: only the arms without own data). "others" = rows of all other classes outside the held-out
fold. Weighted arms: pooled_w weights the support rows up to a quarter of the total weight (capped at 50 per row);
same_metal_w and other_metal_w give the support exactly the share of the total weight it has in pooled_w (with a
per-pool cap the shares would differ by up to 27 times between the two pools).

  own side (no row of another family is used):
    own           LightGBM of the paper (models.LGBM: 500 trees, 63 leaves) on the support rows        (>= 5 rows)
    own_mean      mean of the support rows
    own_mean_med  mean of the support rows of the test row's medium family, shrunk towards own_mean with a weight of
                  MED_LAMBDA rows (a medium family the support does not hold gets own_mean)
    own_reg       small LightGBM for small data: 7 leaves, min_child_samples 5, 200 trees               (>= 5 rows)
    own_cv        the own-side model chosen by an inner grouped cross-validation on the support rows only (scaffold
                  groups, 3 folds; compound groups if the support has fewer than 3 scaffolds), among own_mean,
                  own_mean_med, own_reg, own_mid (15 leaves, min_child_samples 10, 300 trees) and own. The choice uses
                  no test row; it is written to the column `choice`. An honest selection, but noisy on small supports:
                  it can score below `own`. The conservative reference is own_best_test of
                  fm_signif.py (selected on the test rows, favours the own side).
  pool side:
    pooled        LightGBM on others + support                       (k = 0: others only = zero-shot)
    pooled_w      as pooled, support weighted up
    same_metal    LightGBM on the other families of T's base metal + support (k = 0: those families only), and
    other_metal   LightGBM on the families of other base metals + support (k = 0: those only), each also weighted
                  (_w). Only where T's base metal has other classes, i.e. with --by alloy_family; with --by
                  BaseMaterial other_metal would equal pooled and neither arm is run.
    zero_offset   the k = 0 pooled model plus a shrunk mean residual on the support: per support compound the mean
                  residual (y - prediction), offset = sum over compounds / (compounds + OFFSET_LAMBDA). Uses other
                  alloys, so it is not an own-side baseline: it asks whether refitting with the support beats
                  recalibrating the zero-shot model.

Each output row also carries `paper_seen`, where the test row's paper has training rows in that (fold, k):
"own" (in the support, so every arm with the support can know the paper), "other_only" (only in the other classes'
rows outside the held-out fold) or "new" (nowhere: new to every model).

Molecule input: --model sar (the compact description of sar.py, the model of the paper) or full (RDKit descriptors +
Morgan counts; the default). Material input: the block "mat" of data.design, its default variant (base metal + the
composition inputs of alloy.py), so the other alloys are described on the same axes. Output:
CACHE/fm_fewshot_sar_<base|family>/<class>__rep<R>.parquet (sample_id, k, arm, fold, n_support, pred, paper_seen, choice),
CACHE/fm_fewshot_<base|family>/ for --model full; CACHE is data.CACHE. --quick: fold 0 (all five with --all-folds), k in {0, 5, 20, all}, 60 trees per
model (smoke test only; the file gets the suffix __quick and the reports skip it).
"""
import re
import sys
import time

import lightgbm as lgb
import numpy as np
import pandas as pd

import rankm
from data import CACHE, design, load
from models import LGBM, scores
from scen import BY, scenarios

QUICK = "--quick" in sys.argv
MED_LAMBDA = 10.0           # rows: weight of the support mean in the medium-family mean (fixed before any run)
OFFSET_LAMBDA = 5.0         # compounds: shrinkage of the zero-shot offset (fixed before any run)
INNER_FOLDS = 3
OWN_SETTINGS = {"own_reg": dict(num_leaves=7, min_child_samples=5, n_estimators=200),
                "own_mid": dict(num_leaves=15, min_child_samples=10, n_estimators=300)}


def arg(name, default):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


ALLOY, REP, MODEL, BY_COL = arg("--alloy", "Cu"), int(arg("--rep", 0)), arg("--model", "full"), arg("--by", "BaseMaterial")
assert MODEL in ("full", "sar") and BY_COL in BY
out = CACHE / (("fm_fewshot" if MODEL == "full" else "fm_fewshot_sar") + ("_base" if BY_COL == "BaseMaterial" else "_family"))
out.mkdir(parents=True, exist_ok=True)
target = out / f"{re.sub(r'[^A-Za-z0-9]+', '_', ALLOY)}__rep{REP}{'__quick' if QUICK else ''}.parquet"
if target.exists() and "--force" not in sys.argv:
    print(f"{target.name} exists, nothing to do")
    sys.exit(0)

t0 = time.time()
d = load()
import split as _tsplit  # noqa: E402
d = d[_tsplit.masks(d)["dev"]].reset_index(drop=True)      # development rows only (the paper groups of the 10 steel test papers removed)
y = d.y.to_numpy()
# material input: data.design block "mat" in its default variant, the material block of the models of the paper
# (BaseMaterial + alloy.composition_inputs)
if MODEL == "full":
    X = design(d, ("mol", "cond", "mat"))
else:
    import sar
    X = pd.concat([sar.features(d), design(d, ("ion", "cond", "mat"))], axis=1)   # ion: the metal of a salt
    X = X.set_axis([f"f{i}" for i in range(X.shape[1])], axis=1)      # LightGBM refuses ":" and "/" in feature names
sel = (d[BY_COL].astype(str) == ALLOY).to_numpy()
if not sel.any():
    raise SystemExit(f"no rows with {BY_COL} = {ALLOY!r} in this build")
base = d.BaseMaterial.astype(str).to_numpy()
T_BASE = pd.Series(base[sel]).mode().iloc[0]       # base metal of the class (one per family in the builds so far)
same_base = base == T_BASE
paper = pd.factorize(rankm.paper_key(d))[0]
comp = d.compound.astype(str).to_numpy()
scaf = d.scaffold.astype(str).to_numpy()
med = d.medium_family.astype(str).to_numpy()
ids = d.sample_id.to_numpy()
print(f"{ALLOY} ({T_BASE}): {sel.sum()} rows, {d.compound[sel].nunique()} compounds, "
      f"{pd.unique(paper[sel]).size} papers; other classes of {T_BASE}: {(same_base & ~sel).sum()} rows", flush=True)


def lgbm(idx, w=None, **over):
    p = {**LGBM, "min_child_samples": 10 if len(idx) >= 200 else 3, **over}
    if QUICK:
        p["n_estimators"] = min(p["n_estimators"], 60)
    m = lgb.LGBMRegressor(**p, random_state=REP)
    m.fit(X.iloc[idx], y[idx], sample_weight=w)
    return m


def mean_pred(sup, te):
    return np.full(len(te), y[sup].mean())


def mean_med_pred(sup, te):
    m = y[sup].mean()
    g = pd.DataFrame({"y": y[sup], "m": med[sup]}).groupby("m").y.agg(["sum", "count"])
    shrunk = (g["sum"] + MED_LAMBDA * m) / (g["count"] + MED_LAMBDA)
    return pd.Series(med[te]).map(shrunk).fillna(m).to_numpy()


def own_candidates(sup):
    """name -> function(train rows, test rows) -> prediction, for the own side; LightGBM needs >= 5 rows."""
    c = {"own_mean": mean_pred, "own_mean_med": mean_med_pred}
    if len(sup) >= 5:
        for name, s in OWN_SETTINGS.items():
            c[name] = lambda tr, te, s=s: lgbm(tr, **s).predict(X.iloc[te])
        c["own"] = lambda tr, te: lgbm(tr).predict(X.iloc[te])
    return c


def inner_choice(sup, rng):
    """Own-side candidate with the lowest squared error in an inner grouped CV on the support rows (no test row)."""
    cand = own_candidates(sup)
    groups = scaf[sup] if pd.unique(scaf[sup]).size >= INNER_FOLDS else comp[sup]
    ug = rng.permutation(pd.unique(groups))
    nf = min(INNER_FOLDS, len(ug))
    if nf < 2:
        return "own_mean", {}
    fold_of = {g: i % nf for i, g in enumerate(ug)}
    f = np.array([fold_of[g] for g in groups])
    sse = {}
    for name, fn in cand.items():
        e = 0.0
        for j in range(nf):
            tr, va = sup[f != j], sup[f == j]
            if name not in ("own_mean", "own_mean_med") and len(tr) < 5:
                e = np.inf
                break
            e += float(((y[va] - fn(tr, va)) ** 2).sum())
        sse[name] = e
    return min(sse, key=sse.get), sse


def weights(n_pool, n_sup, share=None):
    """Row weights for pool + support. Without `share`: the support weighted up to a quarter of the total weight,
    capped at 50 per row (pooled_w, as before). With `share`: the support gets exactly that share of the total weight
    (same_metal_w, other_metal_w get the share pooled_w has, so the decomposition compares pools, not weights)."""
    w = np.ones(n_pool + n_sup)
    w[n_pool:] = (min(50.0, max(1.0, n_pool / (3.0 * n_sup))) if share is None
                  else share / (1.0 - share) * n_pool / n_sup)
    return w


def support_share(n_pool, n_sup):
    """The support's share of the total weight under weights(n_pool, n_sup)."""
    w = min(50.0, max(1.0, n_pool / (3.0 * n_sup)))
    return w * n_sup / (w * n_sup + n_pool)


recs = []
rng = np.random.default_rng(1000 + REP)
for j, te, others, sups in scenarios(d, ALLOY, REP, [0] if QUICK and "--all-folds" not in sys.argv else None, by=BY_COL):
    pools = {"pooled": others}
    if same_base[others].any():                                      # T's base metal has other classes
        pools.update(same_metal=others[same_base[others]], other_metal=others[~same_base[others]])
    zero = lgbm(others)                                              # the k = 0 pooled model, reused by zero_offset
    for kk, sup in sups:
        if QUICK and str(kk) not in ("0", "5", "20", "all"):
            continue
        k = len(sup)                                  # 0 only for the zero-shot cell
        res, choice = {}, {}
        if k == 0:
            res["pooled"] = zero.predict(X.iloc[te])
            for name in ("same_metal", "other_metal"):
                if name in pools and len(pools[name]):
                    res[name] = lgbm(pools[name]).predict(X.iloc[te])
        else:
            cand = own_candidates(sup)
            for name, fn in cand.items():
                if name != "own_mid":                 # own_mid is only a candidate of own_cv
                    res[name] = fn(sup, te)
            best, _ = inner_choice(sup, rng)
            res["own_cv"] = res[best] if best in res else cand[best](sup, te)
            choice["own_cv"] = best
            share = support_share(len(others), len(sup))                  # the support's share in pooled_w
            for name, pool in pools.items():
                if len(pool) == 0:
                    continue
                both = np.concatenate([pool, sup])
                res[name] = lgbm(both).predict(X.iloc[te])
                w = weights(len(pool), len(sup)) if name == "pooled" else weights(len(pool), len(sup), share)
                res[f"{name}_w"] = lgbm(both, w).predict(X.iloc[te])
            r = pd.DataFrame({"r": y[sup] - zero.predict(X.iloc[sup]), "c": comp[sup]}).groupby("c").r.mean()
            res["zero_offset"] = zero.predict(X.iloc[te]) + r.sum() / (len(r) + OFFSET_LAMBDA)
        # where the test row's paper has training rows in this (fold, k)
        seen = np.where(np.isin(paper[te], paper[sup]), "own",
                        np.where(np.isin(paper[te], paper[others]), "other_only", "new"))
        for arm, p in res.items():
            recs.append(pd.DataFrame({"sample_id": ids[te], "k": str(kk), "arm": arm, "fold": j, "n_support": len(sup),
                                      "pred": p, "paper_seen": seen, "choice": choice.get(arm, "")}))
        print(f"  fold {j} k {kk}: " + ", ".join(f"{a} {scores(y[te], p)['r2']:.2f}" for a, p in res.items())
              + (f" [own_cv = {choice['own_cv']}]" if choice else "") + f" ({len(sup)} support rows, {time.time() - t0:.0f} s)", flush=True)
r = pd.concat(recs)
r.to_parquet(target, index=False)
yy = d.set_index("sample_id").y
for (k, arm), g in r.groupby(["k", "arm"], sort=False):
    s = scores(yy.loc[g.sample_id].to_numpy(), g.pred.to_numpy())
    print(f"{ALLOY} k {k} {arm}: R2 {s['r2']:.3f}, MAE {s['mae']:.1f} on {s['n']} rows")
print(f"done in {time.time() - t0:.0f} s")

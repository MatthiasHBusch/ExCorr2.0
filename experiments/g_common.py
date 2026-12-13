"""Shared pieces of the main-text experiments on the steel test set (prefix g_).

    ctx()                 data.load(), split.masks, the scorer of the 684 test rows of the 10 test papers (one group "all")
    X_compact(d), X_cond(d)   the inputs of the main model (s6_paper_variants.features: sar.py + active_metal +
                          conditions + material data.MATERIAL_DEFAULT = base+comp) and of "conditions only" (the same
                          without the molecule)
    fit_predict(X, y, train, rows, seed, params)   LightGBM (models.LGBM), no clipping of the prediction
    cached(name, fn)      prediction vector (len(d), NaN outside the rows it predicts) cached in cache/g_pred/<name>.parquet

Main model: LightGBM, compact description, fitted on all development rows of all metals (split.masks dev), one fit
per seed. The test rows are predicted by such final fits only.
"""
import sys
import time

import lightgbm as lgb
import numpy as np
import pandas as pd

import data
import score
import split
from data import CACHE, RESULTS, load
from models import LGBM

PRED = CACHE / "g_pred"
T0 = time.time()


def arg(name, default):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


def log(msg):
    print(f"{msg} ({time.time() - T0:.0f} s)", flush=True)


def ctx(B=2000):
    d = load()
    m = split.masks(d)
    S = score.CellScorer(d, m["test"], group=None, B=B)
    return d, m, S


def X_compact(d):
    import s6_paper_variants as s6
    return s6.features(d, set())


def X_cond(d):
    import s6_paper_variants as s6
    return s6.features(d, {"nomol"})


def fit_predict(X, y, train, rows, seed, params=None):
    train = np.flatnonzero(train) if np.asarray(train).dtype == bool else np.asarray(train)
    rows = np.flatnonzero(rows) if np.asarray(rows).dtype == bool else np.asarray(rows)
    assert np.isfinite(y[train]).all()
    m = lgb.LGBMRegressor(**dict(LGBM, **(params or {}), random_state=seed)).fit(X.iloc[train], y[train])
    return m.predict(X.iloc[rows])


def cached(d, name, fn):
    """fn() -> (rows, values); stored as sample_id, pred; returned as a full-length vector."""
    PRED.mkdir(parents=True, exist_ok=True)
    f = PRED / f"{name}.parquet"
    if f.exists():
        t = pd.read_parquet(f).set_index("sample_id").pred
        return t.reindex(d.sample_id).to_numpy(float)
    rows, val = fn()
    rows = np.flatnonzero(rows) if np.asarray(rows).dtype == bool else np.asarray(rows)
    data.write_atomic(f, lambda t: pd.DataFrame({"sample_id": d.sample_id.to_numpy()[rows], "pred": val}).to_parquet(t, index=False))
    out = np.full(len(d), np.nan)
    out[rows] = val
    return out


def mapped(S_all, S, o):
    """per-unit sums of scorer S into the unit order of S_all (zeros for units S does not have)."""
    pos = {u: i for i, u in enumerate(S_all.units)}
    idx = np.array([pos[u] for u in S.units], dtype=int)
    return {k: np.bincount(idx, v, S_all.nu) for k, v in o.items()}


def agg(S_all, O, label):
    """O: list over draws / seeds of per-unit sums in the unit order of S_all -> summary dict (mean over the list)
    with the bootstrap interval of that mean: papers (S_all.W) AND draws / seeds resampled (score.CellScorer.boot_seeds)."""
    return S_all.summary_units(O, label)


def compare_units(S_all, OA, OR, label, ref_label, metrics=("r2c", "pairs")):
    """Paired difference of two lists of per-unit sums (matched draws, same order): papers and draw indices resampled
    once per bootstrap draw and used for both lists."""
    one = np.ones((S_all.nu, 1))
    a0 = {k: np.mean([S_all._metrics(o, one)[k][0] for o in OA]) for k in S_all._metrics(OA[0], one)}
    r0 = {k: np.mean([S_all._metrics(o, one)[k][0] for o in OR]) for k in a0}
    assert len(OA) == len(OR), "compare_units: the draws of the two arms must match"
    idx = S_all.paired_idx(len(OA), label + "|" + ref_label)       # paired: same draws for both
    ab, rb = S_all.boot_seeds(OA, "A|" + label, idx), S_all.boot_seeds(OR, "R|" + ref_label, idx)
    out = {"arm": label, "ref": ref_label, "draws": len(OA)}
    for g in S_all.groups + ["all"]:
        for m in metrics:
            k = f"{m}_{g}"
            out[f"d_{k}"] = float(a0[k] - r0[k])
            out[f"d_{k}_lo"], out[f"d_{k}_hi"] = (float(x) for x in np.nanpercentile(ab[k] - rb[k], [2.5, 97.5]))
    return out


def write(t, name):
    t = pd.DataFrame(t)
    t.to_csv(RESULTS / name, index=False, float_format="%.5g")
    return t


def append_numbers(section, text):
    """Replace one section of results/g_numbers.txt (sections start with '## <section>')."""
    f = RESULTS / "g_numbers.txt"
    old = f.read_text(encoding="utf-8") if f.exists() else ""
    parts, cur = {}, None
    order = []
    for line in old.splitlines():
        if line.startswith("## "):
            cur = line[3:].strip()
            order.append(cur)
            parts[cur] = []
        elif cur:
            parts[cur].append(line)
    if section not in parts:
        order.append(section)
    parts[section] = text.rstrip().splitlines()
    head = (f"Main-text numbers on the steel test set (g_ scripts). Target {data.TARGET} (IP), material "
            f"{data.MATERIAL_DEFAULT}, build {data.build_id()}.\nIntervals: 95 %, 2,000 bootstrap draws; papers and seeds (draws, repetitions) resampled. Differences are PAIRED: matched seeds, the same paper weights and the same seed indices for both arms in every draw; a deterministic baseline is used as is.\n")
    f.write_text(head + "\n" + "\n\n".join(f"## {s}\n" + "\n".join(parts[s]) for s in sorted(order, key=lambda s: s.split()[0])) + "\n", encoding="utf-8")


GROUPS = ("all",)


def table_text(rows, groups=GROUPS, metrics=(("r2c", "R2 inside cells"), ("pairs", "pairs right"))):
    lines = []
    for s in rows:
        cells = []
        for m, lab in metrics:
            cells.append(f"{lab}: " + "; ".join(f"{g} {score.fmt(s, m, g)}" for g in groups))
        lines.append(f"{s['arm']} ({s['seeds']} seeds)\n    " + "\n    ".join(cells)
                     + "\n    mean over papers: " + "; ".join(f"{g} R2c {s.get(f'r2c_mp_{g}', np.nan):.3f} pairs {s.get(f'pairs_mp_{g}', np.nan):.3f}" for g in groups)
                     + f"\n    extras (all test rows): R2 with level {s.get('r2_all', np.nan):.3f}, MAE {s.get('mae_all', np.nan):.3f} IP, "
                       f"{s.get('mae_ie_all', np.nan):.1f} IE points")
    return "\n".join(lines)

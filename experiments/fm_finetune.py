"""Target IP (accelerators kept), material base+comp, development rows only (split.masks); scores on the IP scale
(MAE in IP units).

FM fine-tuning: a network pretrained on all other alloys, then adapted to a few compounds measured on a new alloy.

    python fm_finetune.py --alloy "<alloy family>" --enc dmpnn|mlp|mlp_sar [--rep R] [--quick]

The scenarios are those of fm_fewshot.py (scen.py): same scaffold folds, same test rows (the alloy's rows of the
held-out fold), same support compounds per k. Where the tree run of the alloy and repetition is in cache/fm_fewshot,
the script checks that its test rows and support sizes are identical before it trains anything.

Per fold the network is pretrained once on the other alloys (early stopping on 10 % of their scaffolds; settings
from results/net_config.json, see net_tune.py). Arms per k:

    zero            the pretrained network as it is                                              (k = 0)
    ft:<recipe>     fine-tuned from the pretrained weights on the support rows, fixed number of steps. Recipes:
                    learning rate 3e-5 / 1e-4 / 3e-4, with or without replay of source rows (half of the loss),
                    and "head": only the output head is trained. All recipes are computed; fm_finetune_report.py
                    chooses one on development alloys that are not among the 15 evaluated ones.
    joint           a network trained from scratch on the other alloys + the support rows
                    (the network analogue of the tree arm "pooled")

Steps of a fine-tuning: 5 passes over the support, at least 50 and at most 1,000 steps of 64 rows.
Output: cache/fm_finetune/<alloy>__<enc>__rep<R>.parquet (sample_id, k, arm, fold, n_support, pred).
"""
import json
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch

import gnn
from data import CACHE, RESULTS, load
from models import scores
from scen import scenarios

HERE = Path(__file__).resolve().parent
QUICK = "--quick" in sys.argv
RECIPES = {f"ft:lr{lr:g}{'+replay' if mix else ''}": {"lr": lr, "mix": mix, "head": False}
           for lr in (3e-5, 1e-4, 3e-4) for mix in (0.0, 0.5)}
RECIPES.update({f"ft:lr{lr:g}+head": {"lr": lr, "mix": 0.0, "head": True} for lr in (1e-4, 3e-4)})
PASSES, MIN_STEPS, MAX_STEPS, FT_BATCH = 5, 50, 1000, 64


def arg(name, default):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


ALLOY, ENC, REP = arg("--alloy", "copper"), arg("--enc", "dmpnn"), int(arg("--rep", 0))
slug = re.sub(r"[^A-Za-z0-9]+", "_", ALLOY)
out = CACHE / "fm_finetune"
out.mkdir(parents=True, exist_ok=True)
target = out / f"{slug}__{ENC}__rep{REP}{'__quick' if QUICK else ''}.parquet"
if target.exists() and "--force" not in sys.argv:
    print(f"{target.name} exists, nothing to do")
    sys.exit(0)
cfg_file = RESULTS / "net_config.json"
cfg = {"lr": 2e-4, "drop": 0.2, "wd": 1e-3, "width": 64, "batch": 256}
if not cfg_file.exists():          # no silent fall-back to built-in settings
    raise SystemExit(f"fm_finetune.py: {cfg_file} is missing; regenerate it on the current standard first "
                     f"(README.md, run order)")
_cfg = json.loads(cfg_file.read_text(encoding="utf-8"))
import data as _data  # noqa: E402
_want = {"build": _data.build_id(), "target": _data.TARGET, "material": _data.MATERIAL_DEFAULT}
_got = {k: _cfg.get(k) for k in _want}
if _got != _want:                  # settings tuned on another build / target / material are refused
    raise SystemExit(f"fm_finetune.py: {cfg_file.name} was tuned on {_got}, the run is {_want}; rerun net_tune.py --pick")
if ENC not in _cfg:
    raise SystemExit(f"fm_finetune.py: {cfg_file.name} holds no setting for {ENC}")
cfg.update(_cfg[ENC])

t0 = time.time()
d = load()
import split as _tsplit  # noqa: E402
d = d[_tsplit.masks(d)["dev"]].reset_index(drop=True)      # development rows only (the paper groups of the 10 steel test papers removed)
y = d.y.to_numpy()
sid = d.sample_id.to_numpy()
mols = gnn.Molecules(d, graphs=ENC == "dmpnn")
num, hot = gnn.cond_matrix(d)
ref_file = CACHE / "fm_fewshot_sar_family" / f"{slug}__rep{REP}.parquet"   # the folder the sar / family cells write
if not ref_file.exists() and not QUICK:   # the check against the tree arms must not be skipped
    raise SystemExit(f"fm_finetune.py: {ref_file} is missing; run the few-shot cell of {ALLOY} rep {REP} first")
ref = pd.read_parquet(ref_file) if ref_file.exists() else None
print(f"{ALLOY}, {ENC}, rep {REP}: settings {cfg}, device {gnn.DEV}, tree run for the check: {'yes' if ref is not None else 'no'}", flush=True)


def pretrain(rows, seed):
    """A network trained on `rows` with early stopping on 10 % of their scaffolds. Returns (trainer, fit rows)."""
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    mask = np.zeros(len(d), bool)
    mask[rows] = True
    fit_idx, val_idx = gnn.val_split(mask, d.scaffold, rng)
    t = gnn.Trainer(mols, num, hot, y, fit_idx, rng, encoder=ENC, drop=cfg["drop"], width=int(cfg["width"]))
    rmse, at = t.train(fit_idx, val_idx, batch=int(cfg["batch"]), lr=cfg["lr"], wd=cfg["wd"])
    return t, fit_idx, rmse, at


recs = []
for j, te, others, sups in scenarios(d, ALLOY, REP, [0] if QUICK else None):
    if ref is not None:                              # same test rows and support sizes as the tree arms
        rj = ref[ref.fold == j]
        assert set(rj.sample_id) == set(sid[te]), f"fold {j}: test rows differ from the tree run"
        want = rj.groupby("k").n_support.first().to_dict()
        assert all(want[str(kk)] == len(sup) for kk, sup in sups), f"fold {j}: support sizes differ from the tree run"
    base_t, src, rmse, at = pretrain(others, REP * 100 + j)
    base = base_t.state()
    print(f"  fold {j}: pretrained on {len(others)} rows, val RMSE {rmse:.1f} after {at:.1f} epochs ({time.time() - t0:.0f} s)", flush=True)
    for kk, sup in sups:
        res = {}
        if len(sup) == 0:
            res["zero"] = base_t.predict(te)
        else:
            nb = min(FT_BATCH, len(sup))
            steps = int(np.clip(PASSES * np.ceil(len(sup) / nb), MIN_STEPS, MAX_STEPS))
            for name, r in RECIPES.items():
                base_t.load(base)
                base_t.finetune(sup, steps, lr=r["lr"], wd=cfg["wd"], batch=FT_BATCH, src_idx=src, mix=r["mix"], head_only=r["head"])
                res[name] = base_t.predict(te)
            base_t.load(base)
            jt, _, _, _ = pretrain(np.concatenate([others, sup]), REP * 100 + j)
            res["joint"] = jt.predict(te)
            jt.close()
        for arm, p in res.items():
            recs.append(pd.DataFrame({"sample_id": sid[te], "k": str(kk), "arm": arm, "fold": j, "n_support": len(sup), "pred": p}))
        print(f"  fold {j} k {kk}: " + ", ".join(f"{a} {scores(y[te], p)['r2']:.2f}" for a, p in res.items())
              + f" ({len(sup)} support rows, {time.time() - t0:.0f} s)", flush=True)
    base_t.close()
r = pd.concat(recs)
r.to_parquet(target, index=False)
yy = d.set_index("sample_id").y
for (k, arm), g in r.groupby(["k", "arm"], sort=False):
    s = scores(yy.loc[g.sample_id].to_numpy(), g.pred.to_numpy())
    print(f"{ALLOY} {ENC} k {k} {arm}: R2 {s['r2']:.3f}, MAE {s['mae']:.1f} on {s['n']} rows")

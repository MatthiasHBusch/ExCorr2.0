"""Settings of the network arms for fm_finetune.py, chosen on the development rows.

    python net_tune.py --enc dmpnn|mlp|mlp_sar [--n 24] [--part i/n] [--epochs 30] [--quick]
        -> results/net_tune_<enc>[__part<i>].csv, one row per setting
    python net_tune.py --pick [--quick]
        -> results/net_config.json (best setting per encoder, with the build, target and material it was tuned on)

What the code does:
- Rows: data.load() (target y = IP with the cap data.IE_CAP, accelerators kept as negative IP, no clipping), then
  only the development rows of split.masks (the paper groups of the 10 steel test papers removed, so no test row and
  no blocked row is read, trained on or scored). Material inputs: gnn.cond_matrix(d, "base+comp"); the script stops
  if data.MATERIAL_DEFAULT is not base+comp (the folder guard data.check_build compares it with MATERIAL.txt).
- Folds: split.dev_folds(d, 5, seed 0), five folds over the development paper groups (the folds of the description
  choice, m_run.py --val / fm_run.py --split study rep 0). Each fold is held out once; the network is trained on the
  other four folds with early stopping on 10 % of their paper groups (gnn.val_split; the stopping rows are training
  rows, never rows of the held-out fold) and predicts the held-out fold. Predictions are not clipped.
- Settings: gnn.net_settings(n + 1): setting 0 is the fixed setting of the first FM suite (lr 2e-4, dropout 0.2,
  weight decay 1e-3, width 64, batch 256), the others are drawn without repeats from gnn.NET_GRID (seed 0). Every
  setting sees the same folds and the same early-stopping split (seed = fold index).
- Selection statistic: R2 inside cells (score.CellScorer, r2c) on the steel family (fam.family_of == "steel") of
  the held-out folds pooled over the folds, the statistic of the description choice (val_desc.py). Also written,
  not used for the choice: pair share on steel, R2 inside cells over the nine analysis families, the mean
  early-stopping RMSE and the epoch of the best state.
- --pick takes, per encoder, the setting with the highest steel R2 inside cells among complete rows (every fold
  scored; the run's build, target and material equal to the current ones) and writes results/net_config.json:
  {"build", "target", "material", "folds", "selected_on", "<enc>": {lr, drop, wd, width, batch}, "scores": ...}.
  fm_finetune.py reads the encoder entries.
- --quick (smoke test): settings 0 and 1, held-out fold 0 only, 2 epochs; files get the suffix __quick
  (results/net_tune_<enc>__quick.csv, results/net_config__quick.json) and never become results/net_config.json.
"""
import json
import sys
import time

import numpy as np
import pandas as pd

import data
import fam
from data import RESULTS

QUICK = "--quick" in sys.argv
MATERIAL = "base+comp"
SELECT = "r2c_steel"
SELECTED_ON = ("R2 inside cells on steel, held-out paper folds of the development rows (split.dev_folds, 5 folds, "
               "seed 0), pooled over the folds")


def arg(name, default):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


if data.MATERIAL_DEFAULT != MATERIAL:
    raise SystemExit(f"net_tune.py: material {data.MATERIAL_DEFAULT}, the standard is {MATERIAL} (EXCORR2_MATERIAL)")
SUF = "__quick" if QUICK else ""

if "--pick" in sys.argv:
    build = data.build_id()
    cfg = {"build": build, "target": data.TARGET, "material": MATERIAL, "folds": "split.dev_folds(k=5, seed=0)",
           "selected_on": SELECTED_ON, "scores": {}}
    files = sorted(f for f in RESULTS.glob("net_tune_*.csv") if f.stem.endswith("__quick") == QUICK)
    for enc in sorted({f.stem[9:].split("__")[0] for f in files}):
        t = pd.concat([pd.read_csv(f) for f in files if f.stem[9:].split("__")[0] == enc])
        bad = t[(t.build != build) | (t.target != data.TARGET) | (t.material != MATERIAL)]
        if len(bad):
            raise SystemExit(f"net_tune.py --pick: {enc}: {len(bad)} rows of another build / target / material")
        t = t[t.folds_scored == t.folds_wanted].drop_duplicates("setting")
        want = int(t.n_settings.max())
        missing = sorted(set(range(want)) - set(t.setting))
        if missing:
            raise SystemExit(f"net_tune.py --pick: {enc}: settings {missing} missing or incomplete (run their parts)")
        t = t.sort_values(SELECT, ascending=False)
        b = t.iloc[0]
        cfg[enc] = {"lr": float(b.lr), "drop": float(b["drop"]), "wd": float(b.wd), "width": int(b.width), "batch": int(b.batch)}
        first = t[t.setting == 0].iloc[0]
        cfg["scores"][enc] = {"setting": int(b.setting), SELECT: float(b[SELECT]), "pairs_steel": float(b.pairs_steel),
                              "setting0_" + SELECT: float(first[SELECT]), "n_settings": want}
        print(f"{enc} ({len(t)} settings):\n",
              t.head(6)[["setting", "lr", "drop", "wd", "width", "batch", SELECT, "pairs_steel", "r2c_all", "val_rmse"]]
              .to_string(index=False, float_format=lambda v: f"{v:.3g}"),
              f"\n  setting 0 (first suite): {SELECT} {first[SELECT]:.3f}\n")
    out = RESULTS / f"net_config{SUF}.json"
    data.write_atomic(out, lambda f: f.write_text(json.dumps(cfg, indent=1), encoding="utf-8"))
    print(f"written {out}")
    sys.exit(0)

import torch  # noqa: E402

import gnn  # noqa: E402
import score  # noqa: E402
import split as tsplit  # noqa: E402

ENC = arg("--enc", "dmpnn")
N = 1 if QUICK else int(arg("--n", 24))
EPOCHS = 2 if QUICK else int(arg("--epochs", 30))
PART, PARTS = (int(v) for v in arg("--part", "0/1").split("/"))      # settings i with i % PARTS == PART
HELD = [0] if QUICK else list(range(5))
out = RESULTS / f"net_tune_{ENC}{'__part' + str(PART) if PARTS > 1 else ''}{SUF}.csv"
t0 = time.time()

d = data.load()
mk = tsplit.masks(d)
folds = tsplit.dev_folds(d, 5, 0, dev=mk["dev"])
d = d[mk["dev"]].reset_index(drop=True)
folds = folds[mk["dev"]]
assert (folds >= 0).all(), "net_tune.py: a development row without a fold"
assert not (mk["test"] | mk["blocked"])[mk["dev"]].any()
y = d.y.to_numpy(float)
G = fam.family_of(d)
groups = d.paper_group.astype(str).to_numpy()
mols = gnn.Molecules(d, graphs=ENC == "dmpnn")
num, hot = gnn.cond_matrix(d, MATERIAL)
held = np.isin(folds, HELD)
S_steel = score.CellScorer(d, held & (G == "steel"), B=10)
S_all = score.CellScorer(d, held & np.isin(G, fam.AGG), group=None, B=10)
print(f"net_tune {ENC}: {len(d)} development rows, held-out folds {HELD}, {len(mols.smiles)} parent structures, "
      f"device {gnn.DEV}, build {data.build_id()}, target {data.TARGET}, material {MATERIAL}", flush=True)

rows = []
for i, s in enumerate(gnn.net_settings(N + 1)):
    if i % PARTS != PART:
        continue
    pred = np.full(len(d), np.nan)
    val, at = [], []
    for j in HELD:
        torch.manual_seed(j)
        r = np.random.default_rng(j)
        fit_idx, val_idx = gnn.val_split(folds != j, groups, r)
        t = gnn.Trainer(mols, num, hot, y, fit_idx, r, encoder=ENC, drop=s["drop"], width=s["width"])
        v, a = t.train(fit_idx, val_idx, epochs=EPOCHS, batch=s["batch"], lr=s["lr"], wd=s["wd"])
        pred[folds == j] = t.predict(np.flatnonzero(folds == j))
        t.close()
        val.append(v)
        at.append(a)
    st = S_steel.summary(pred, "steel", ci=False)
    sa = S_all.summary(pred, "all", ci=False)
    rows.append({"setting": i, **s, SELECT: st["r2c_all"], "pairs_steel": st["pairs_all"], "r2c_all": sa["r2c_all"],
                 "pairs_all": sa["pairs_all"], "val_rmse": float(np.mean(val)), "best_epoch": float(np.mean(at)),
                 "folds_scored": len(HELD), "folds_wanted": len(HELD), "n_settings": N + 1, "epochs": EPOCHS,
                 "build": data.build_id(), "target": data.TARGET, "material": MATERIAL})
    print(f"{ENC} {i}: {s} -> steel R2c {st['r2c_all']:.3f}, pairs {st['pairs_all']:.3f}; nine families R2c "
          f"{sa['r2c_all']:.3f}; early-stopping RMSE {np.mean(val):.3f}, best after {np.mean(at):.2f} epochs "
          f"({time.time() - t0:.0f} s)", flush=True)
    data.write_atomic(out, lambda f: pd.DataFrame(rows).to_csv(f, index=False))
print(f"written {out}")

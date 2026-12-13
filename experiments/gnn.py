"""Network arms: a molecule encoder joined with an MLP on conditions and material, trained from scratch per fold.

    dmpnn     the repository's D-MPNN (chemprop-style directed message passing) on the inhibitor graph
    mlp       an MLP on the per-molecule feature table (RDKit descriptors + Morgan counts)
    mlp_sar   an MLP on the compact description of sar.py (13 numbers + 33 functional groups)

Trainer holds one network: train() with early stopping, finetune() from the current weights on a few rows
(fm_finetune.py), state() / load() to return to the pretrained weights.

The encoders and the graph store are the ones of the earlier papers (src/moleculedb/models.py, featurize.py); only the
head is specific to this dataset. Runs on the GPU if there is one, else on the CPU.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from rdkit import Chem

from data import CACHE, CAT_COND, NUM_COND, mol_features, parent

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))
import moleculedb.featurize as _feat  # noqa: E402
from moleculedb.featurize import GraphStore  # noqa: E402
from moleculedb.models import DMPNN, TableEncoder, mlp  # noqa: E402

DEV = "cuda" if torch.cuda.is_available() else "cpu"
_feat.CACHE = CACHE                                       # graph cache next to the feature cache (not synced)
_feat._parallel = lambda fn, smiles, chunk=2000: fn(smiles)   # serial: a few thousand graphs, and no process
#                                                             pool from a script without a __main__ guard


class Molecules:
    """Parent structures of the dataset, the molecule id of every row, and the encoder inputs."""

    def __init__(self, d, graphs=True):
        par = {s: Chem.MolToSmiles(parent(s)) for s in d.isomeric_SMILES.unique()}
        first = {}
        for s, p in par.items():
            first.setdefault(p, s)
        self.smiles = sorted(first)
        idx = {s: i for i, s in enumerate(self.smiles)}
        self.mol_id = np.ascontiguousarray(d.isomeric_SMILES.map(lambda s: idx[par[s]]).to_numpy())
        self.store = GraphStore(self.smiles, device=DEV) if graphs else None
        # feature table per parent (the features are computed on the parent, so any SMILES with that parent serves)
        t = mol_features(sorted(d.isomeric_SMILES.unique())).loc[[first[p] for p in self.smiles]].to_numpy(np.float32)
        self.n_desc = sum(c.startswith("d_") for c in mol_features([d.isomeric_SMILES.iloc[0]]).columns)
        self.table = t

    def table_tensor(self, fit_mol, sar=False):
        """Standardised descriptors (statistics of the training molecules) and log1p fingerprint counts.
        sar=True: the compact description of sar.py instead (13 numbers standardised, 33 groups as 0/1)."""
        if sar:
            import sar as _sar
            t = _sar.table(self.smiles).to_numpy(np.float32).copy()
            n = len(_sar.NUMBERS)
            mu, sd = t[fit_mol, :n].mean(0), t[fit_mol, :n].std(0) + 1e-6
            t[:, :n] = np.clip((t[:, :n] - mu) / sd, -10, 10)
            return torch.as_tensor(t, dtype=torch.float32, device=DEV)
        t = self.table.copy()
        desc = np.clip(t[:, :self.n_desc], -1e6, 1e6)
        mu, sd = np.nanmean(desc[fit_mol], 0), np.nanstd(desc[fit_mol], 0) + 1e-6
        t[:, :self.n_desc] = np.clip(np.nan_to_num((desc - mu) / sd, nan=0.0), -10, 10)
        t[:, self.n_desc:] = np.log1p(t[:, self.n_desc:])
        return torch.as_tensor(t, dtype=torch.float32, device=DEV)


def cond_matrix(d, mat=None):
    """Conditions and material as (numeric columns, one-hot categories), plus the one-hot of active_metal (the metal
    of a salt, which the parent-based molecule encoders cannot see; every network arm has the molecule). Numeric
    columns are standardised in fit_predict; a missing value becomes 0 with a flag. mat: a material variant of
    data.MATERIALS (None: data.MATERIAL_DEFAULT); its categories are one-hot, its numbers (composition) numeric."""
    from data import material
    num, cats = [d[NUM_COND].to_numpy(np.float32)], list(CAT_COND)
    frames = [d[cats + ["active_metal"]].reset_index(drop=True)]
    m = material(d, mat)
    iscat = [c for c in m.columns if str(m[c].dtype) == "category"]
    frames.append(m[iscat])
    if len(m.columns) > len(iscat):
        num.append(m.drop(columns=iscat).to_numpy(np.float32))
    hot = pd.get_dummies(pd.concat(frames, axis=1), dtype=np.float32).to_numpy()
    return np.concatenate(num, 1), hot


class Net(nn.Module):
    def __init__(self, enc, n_cond, width=256, p=0.15):
        super().__init__()
        self.enc = enc
        self.cond = mlp(n_cond, 128, 64, p)
        self.head = nn.Sequential(mlp(width + 64, 256, 256, p), nn.Linear(256, 1))

    def forward(self, mol, cond):
        uniq, inv = torch.unique(mol, return_inverse=True)
        return self.head(torch.cat([self.enc(uniq)[inv], self.cond(cond)], 1)).squeeze(1)


def val_split(tr, groups, rng):
    """Row indices (fit, validation) of the training rows `tr` (boolean mask): 10 % of the groups are validation."""
    g = pd.Series(np.asarray(groups)[tr])
    ug = g.unique()
    val_groups = set(rng.choice(ug, max(1, len(ug) // 10), replace=False))
    tr_idx = np.flatnonzero(tr)
    is_val = g.isin(val_groups).to_numpy()
    return tr_idx[~is_val], tr_idx[is_val]


# Target scale: y is IP (data.TARGET; about -1.7 to 4.0 with the cap 99.99), used as it is.
Y_SCALE = 1.0


class Trainer:
    """One network with its inputs on the device. The numeric inputs and the molecule table are standardised with
    the statistics of the rows `norm_idx` (the rows of the first training); a later fine-tuning keeps them."""

    def __init__(self, mols, num, hot, y, norm_idx, rng, encoder="dmpnn", drop=0.2, width=64):
        self.rng = rng
        with np.errstate(all="ignore"):
            mu, sd = np.nanmean(num[norm_idx], 0), np.nanstd(num[norm_idx], 0)
        mu, sd = np.nan_to_num(mu), np.nan_to_num(sd) + 1e-6
        z = np.clip((num - mu) / sd, -10, 10)
        miss = np.isnan(z)
        self.C = torch.as_tensor(np.concatenate([np.where(miss, 0.0, z), miss.astype(np.float32), hot], 1),
                                 dtype=torch.float32, device=DEV)
        self.M = torch.as_tensor(mols.mol_id, dtype=torch.long, device=DEV)
        self.Y = torch.as_tensor(y / Y_SCALE, dtype=torch.float32, device=DEV)
        if encoder == "dmpnn":
            enc = DMPNN(mols.store, out=width, hidden=300, depth=4, p=drop)
        else:
            enc = TableEncoder(mols.table_tensor(np.unique(mols.mol_id[norm_idx]), sar=encoder == "mlp_sar"), out=width,
                               hidden=1024 if encoder == "mlp" else 256, p=drop)
        self.net = Net(enc, self.C.shape[1], width=width, p=drop).to(DEV)

    def _out(self, idx):
        self.net.eval()
        out = []
        with torch.no_grad():
            for s in range(0, len(idx), 2048):
                b = torch.as_tensor(idx[s:s + 2048], device=DEV)
                out.append(self.net(self.M[b], self.C[b]))
        return torch.cat(out) if out else torch.zeros(0, device=DEV)

    def predict(self, idx):
        """Predictions on the scale of y (IP), not clipped."""
        return (Y_SCALE * self._out(idx)).cpu().numpy()

    def state(self):
        return {k: w.detach().clone() for k, w in self.net.state_dict().items()}

    def load(self, state):
        self.net.load_state_dict(state)

    def _step(self, opt, sched, b, w=None):
        self.net.train()
        b = torch.as_tensor(b, device=DEV)
        if w is None:
            loss = nn.functional.mse_loss(self.net(self.M[b], self.C[b]), self.Y[b])
        else:
            loss = (((self.net(self.M[b], self.C[b]) - self.Y[b]) ** 2) * torch.as_tensor(w, dtype=torch.float32, device=DEV)).sum()
        opt.zero_grad(set_to_none=True)
        loss.backward()
        nn.utils.clip_grad_norm_(self.net.parameters(), 5.0)
        opt.step()
        sched.step()

    def train(self, fit_idx, val_idx, epochs=30, patience=12, batch=256, lr=2e-4, wd=1e-3, log=None):
        """Early stopping on the rows `val_idx`, checked four times per epoch (patience in checks): on unseen
        groups the best state often comes within the first epoch. Two warm-up epochs, then a cosine decay.
        Returns (best validation RMSE on the scale of y, epoch of the best state)."""
        net = self.net
        opt = torch.optim.AdamW(net.parameters(), lr=lr, weight_decay=wd)
        steps = len(fit_idx) // batch + 1
        sched = torch.optim.lr_scheduler.LambdaLR(opt, lambda s: min(1.0, (s + 1) / (2 * steps)) * 0.5 * (1 + np.cos(np.pi * min(1.0, s / (epochs * steps)))))
        best, best_state, best_at, bad, every, step, stop = np.inf, None, 0.0, 0, max(1, steps // 4), 0, False
        yv = self.Y[torch.as_tensor(val_idx, device=DEV)]
        for ep in range(epochs):
            perm = self.rng.permutation(fit_idx)
            for s in range(0, len(perm), batch):
                self._step(opt, sched, perm[s:s + batch])
                step += 1
                if step % every == 0:
                    v = float(nn.functional.mse_loss(self._out(val_idx), yv)) if len(val_idx) else 0.0
                    if v < best - 1e-5:
                        best, bad, best_at = v, 0, step / steps
                        best_state = self.state()
                    else:
                        bad += 1
                    if log and (step % (4 * every) == 0 or bad >= patience):
                        log(f"      epoch {step / steps:.2f}: val RMSE {Y_SCALE * v ** 0.5:.3f} (best {Y_SCALE * best ** 0.5:.3f})")
                    if bad >= patience:
                        stop = True
                        break
            if stop:
                break
        if best_state is not None:
            net.load_state_dict(best_state)
        return Y_SCALE * best ** 0.5, best_at

    def finetune(self, sup_idx, steps, lr, wd=1e-3, batch=64, src_idx=None, mix=0.0, head_only=False):
        """Continue from the current weights on the support rows for a fixed number of steps (no validation rows:
        with five support compounds there is nothing to hold out). Linear warm-up over the first tenth, then a
        cosine decay. mix > 0: every batch also holds as many source rows, weighted so that they carry the share
        `mix` of the loss (replay against forgetting). head_only: the molecule encoder and the condition MLP stay
        frozen."""
        for q in self.net.parameters():
            q.requires_grad_(True)
        if head_only:
            for q in list(self.net.enc.parameters()) + list(self.net.cond.parameters()):
                q.requires_grad_(False)
        opt = torch.optim.AdamW([q for q in self.net.parameters() if q.requires_grad], lr=lr, weight_decay=wd)
        warm = max(1, steps // 10)
        sched = torch.optim.lr_scheduler.LambdaLR(opt, lambda s: min(1.0, (s + 1) / warm) * 0.5 * (1 + np.cos(np.pi * min(1.0, s / steps))))
        nb = min(batch, len(sup_idx))
        order = np.zeros(0, dtype=int)
        for _ in range(steps):
            while len(order) < nb:
                order = np.concatenate([order, self.rng.permutation(sup_idx)])
            b, order, w = order[:nb], order[nb:], None
            if mix > 0:
                src = self.rng.choice(src_idx, nb, replace=False)
                w = np.concatenate([np.full(nb, (1 - mix) / nb), np.full(nb, mix / nb)])
                b = np.concatenate([b, src])
            self._step(opt, sched, b, w)
        for q in self.net.parameters():
            q.requires_grad_(True)

    def close(self):
        del self.net, self.C, self.M, self.Y
        if DEV == "cuda":
            torch.cuda.empty_cache()


def fit_predict(mols, num, hot, y, tr, te, groups, encoder="dmpnn", seed=0, epochs=30, patience=12, batch=256, lr=2e-4,
                drop=0.2, wd=1e-3, width=64, log=None, return_val=False):
    """Train on rows `tr` (boolean masks), early stopping on 10 % of the training groups (checked four
    times per epoch, patience in checks), predict rows `te`. `width` is the size of the molecule embedding.
    The target is used on its own scale (Y_SCALE); predictions are not clipped. return_val: also the best validation RMSE."""
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    fit_idx, val_idx = val_split(tr, groups, rng)
    t = Trainer(mols, num, hot, y, fit_idx, rng, encoder=encoder, drop=drop, width=width)
    v, _ = t.train(fit_idx, val_idx, epochs=epochs, patience=patience, batch=batch, lr=lr, wd=wd, log=log)
    p = t.predict(np.flatnonzero(te))
    t.close()
    return (p, v) if return_val else p


# Settings of the network arms (as net_tune.py had them). Setting 0 is the fixed setting of the first FM suite.
NET_GRID = {"lr": [5e-5, 2e-4, 1e-3], "drop": [0.1, 0.2, 0.4], "wd": [1e-3, 1e-1], "width": [64, 256], "batch": [64, 256]}
NET_DEFAULT = {"lr": 2e-4, "drop": 0.2, "wd": 1e-3, "width": 64, "batch": 256}


def net_settings(n=12, seed=0):
    rng = np.random.default_rng(seed)
    out = [dict(NET_DEFAULT)]
    while len(out) < n:
        s = {k: v[rng.integers(len(v))] for k, v in NET_GRID.items()}
        if s not in out:
            out.append(s)
    return out


def fit_predict_tuned(mols, num, hot, y, tr, te, groups, encoder="dmpnn", seed=0, n_settings=12, epochs=30, log=None):
    """Nested choice of the setting: every setting of net_settings(n_settings) is trained on the same
    90 % of the training groups with early stopping on the same other 10 % (as fit_predict, same seed), and the
    setting with the lowest validation RMSE is kept; its network predicts the rows `te`. The choice uses training
    rows only. Returns (prediction of the chosen setting, prediction of setting 0 = the untuned arm, table)."""
    rows, best, first = [], None, None
    for i, s in enumerate(net_settings(n_settings)):
        p, v = fit_predict(mols, num, hot, y, tr, te, groups, encoder=encoder, seed=seed, epochs=epochs, return_val=True,
                           **s)
        rows.append({"setting": i, **s, "val_rmse": float(v)})
        if log:
            log(f"    setting {i} {s}: validation RMSE {v:.2f}")
        if i == 0:
            first = p
        if best is None or v < best[0]:
            best = (v, p)
    return best[1], first, pd.DataFrame(rows)

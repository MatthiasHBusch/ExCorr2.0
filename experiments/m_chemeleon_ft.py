"""CheMeleon fine-tuned end to end on IE, with conditions + material (base+comp) + active metal as extra inputs.

    python m_chemeleon_ft.py [--rep 0] [--epochs 8] [--minutes 3.5] [--val | --final] [--verify] [--quick]

--final: one fit per --rep (seed) on all development rows (split.masks: every
row of the paper groups of the 10 steel test papers removed; early stopping on 10 % of the development paper groups),
predictions of the 684 test rows; output cache/m_m2/pred/test_ip__ft__chemeleon__seed<R>.parquet (read by
g_arms.py). Predictions are not capped (no clipping of predictions anywhere).

--val: paper CV on the development rows (split.masks dev); output val_ip__ft__chemeleon__rep<R>.parquet.
Without --val or --final: refused (a CV over all rows would hold the test papers).

The environment with CUDA torch had no chemprop, the one with chemprop 2.0.0 CPU torch only. So the
graphs are featurised with chemprop (m_chemeleon_graphs.py) and the BondMessagePassing forward pass of chemprop 2.0.0
(chemprop/nn/message_passing/base.py) is written out here in plain torch and loaded with the checkpoint
models/chemeleon_mp.pt; --verify compares its frozen output with the chemprop embeddings of
m_chemeleon_embed.py.

Network: CheMeleon message passing (d_h 2048, depth 6, pretrained) -> mean over atoms (2048) -> concatenated with the
condition vector of gnn.cond_matrix (numbers standardised on the fit rows, missing -> 0 + flag, one-hot categories)
-> Linear(., 256) -> ReLU -> Dropout 0.1 -> Linear(256, 1); target IP (d.y), MSE; predictions not capped. AdamW, lr 5e-5 for the message
passing, 1e-3 for the head, batch 256 rows (the unique parents of a batch are encoded once). Early stopping on 10 %
of the training paper groups (gnn.val_split), checked twice per epoch, patience 3 checks, at most --epochs epochs or
--minutes per fold. Paper hold-out: the folds of the study split (group_folds(paper_group, 5, rep)).
Writes cache/m_m2/pred/ip__ft__chemeleon__rep<R>.parquet.
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn as nn

import m_common as mc
from data import load
from gnn import cond_matrix, val_split
from models import group_folds

HERE = Path(__file__).resolve().parent
WEIGHTS = HERE / "models" / "chemeleon_mp.pt"
DEV = "cuda" if torch.cuda.is_available() else "cpu"


def arg(name, default):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


class Graphs:
    def __init__(self):
        z = np.load(mc.OUT / "chemeleon_graphs.npz", allow_pickle=True)
        self.smiles = list(z["smiles"])
        na, nb = z["n_atoms"], z["n_bonds"]
        ao, bo = np.r_[0, np.cumsum(na)], np.r_[0, np.cumsum(nb)]
        V, E, EI, R = (torch.as_tensor(z[k]) for k in ("V", "E", "edge_index", "rev"))
        self.V = [V[ao[i]:ao[i + 1]].to(DEV) for i in range(len(na))]
        self.E = [E[bo[i]:bo[i + 1]].to(DEV) for i in range(len(nb))]
        self.EI = [EI[:, bo[i]:bo[i + 1]].to(DEV) for i in range(len(nb))]
        self.R = [R[bo[i]:bo[i + 1]].to(DEV) for i in range(len(nb))]
        self.na, self.nb = na, nb

    def batch(self, ids):
        ids = list(ids)
        a_off = np.r_[0, np.cumsum(self.na[ids])][:-1]
        b_off = np.r_[0, np.cumsum(self.nb[ids])][:-1]
        V = torch.cat([self.V[i] for i in ids])
        E = torch.cat([self.E[i] for i in ids])
        EI = torch.cat([self.EI[i] + int(o) for i, o in zip(ids, a_off)], 1)
        R = torch.cat([self.R[i] + int(o) for i, o in zip(ids, b_off)])
        b = torch.repeat_interleave(torch.arange(len(ids), device=DEV), torch.as_tensor(self.na[ids], device=DEV))
        return V, E, EI, R, b, len(ids)


class BondMP(nn.Module):
    """chemprop 2.0.0 BondMessagePassing (undirected False, no V_d, dropout 0) + MeanAggregation."""

    def __init__(self):
        super().__init__()
        ck = torch.load(WEIGHTS, weights_only=True, map_location="cpu")
        hp = ck["hyper_parameters"]
        assert hp["undirected"] is False and hp["d_vd"] is None and hp["activation"] == "relu"
        self.depth = hp["depth"]
        self.W_i = nn.Linear(hp["d_v"] + hp["d_e"], hp["d_h"], bias=hp["bias"])
        self.W_h = nn.Linear(hp["d_h"], hp["d_h"], bias=hp["bias"])
        self.W_o = nn.Linear(hp["d_v"] + hp["d_h"], hp["d_h"])
        sd = {k: v for k, v in ck["state_dict"].items() if k.split(".")[0] in ("W_i", "W_h", "W_o")}
        missing = self.load_state_dict(sd, strict=True)
        self.d_h = hp["d_h"]

    def forward(self, V, E, EI, R, b, n):
        H0 = self.W_i(torch.cat([V[EI[0]], E], 1))
        H = torch.relu(H0)
        for _ in range(1, self.depth):
            M_all = torch.zeros(len(V), H.shape[1], device=H.device, dtype=H.dtype).index_add_(0, EI[1], H)[EI[0]]
            H = torch.relu(H0 + self.W_h(M_all - H[R]))
        M = torch.zeros(len(V), H.shape[1], device=H.device, dtype=H.dtype).index_add_(0, EI[1], H)
        Hv = torch.relu(self.W_o(torch.cat([V, M], 1)))
        s = torch.zeros(n, Hv.shape[1], device=H.device, dtype=H.dtype).index_add_(0, b, Hv)
        return s / torch.bincount(b, minlength=n).clamp(min=1).unsqueeze(1).to(H.dtype)


class Net(nn.Module):
    def __init__(self, n_cond):
        super().__init__()
        self.mp = BondMP()
        self.head = nn.Sequential(nn.Linear(self.mp.d_h + n_cond, 256), nn.ReLU(), nn.Dropout(0.1), nn.Linear(256, 1))

    def forward(self, G, mol, cond):
        uniq, inv = torch.unique(mol, return_inverse=True)
        h = self.mp(*G.batch(uniq.cpu().numpy()))
        return self.head(torch.cat([h[inv], cond], 1)).squeeze(1)


def embed_all(mp, G, bs=256):
    mp.eval()
    out = []
    with torch.no_grad():
        for s in range(0, len(G.smiles), bs):
            out.append(mp(*G.batch(range(s, min(s + bs, len(G.smiles))))))
    return torch.cat(out)


if __name__ == "__main__":
    t0 = time.time()
    G = Graphs()
    if "--verify" in sys.argv:
        mp = BondMP().to(DEV)
        e = embed_all(mp, G).cpu().numpy()
        ref = pd.read_parquet(mc.OUT / "chemeleon.parquet").loc[G.smiles].to_numpy()
        print(f"plain-torch vs chemprop embeddings: max abs diff {np.abs(e - ref).max():.2e}, "
              f"max rel {np.abs(e - ref).max() / np.abs(ref).max():.2e} ({time.time() - t0:.0f} s)")
        sys.exit(0)
    REP, EPOCHS, MINUTES = int(arg("--rep", 0)), int(arg("--epochs", 8)), float(arg("--minutes", 3.5))
    d = load()
    VAL = "--val" in sys.argv
    import split as _ts
    if not VAL and "--final" not in sys.argv:          # no CV that holds the test papers
        raise SystemExit("m_chemeleon_ft.py: give --val (paper CV on the development rows) or --final")
    if VAL:                                             # the development frame (split.masks dev)
        d = d[_ts.masks(d)["dev"]].reset_index(drop=True)
    y = d.y.to_numpy(float)          # IP (data.TARGET), the same numbers as mc.ip_target (cap data.IE_CAP, accelerators kept)
    assert np.allclose(y, mc.ip_target(d), equal_nan=True)
    FINAL = "--final" in sys.argv
    idx = {s: i for i, s in enumerate(G.smiles)}
    par = pd.read_csv(mc.OUT / "smiles.csv").set_index("smiles").parent
    mol = torch.as_tensor(d.isomeric_SMILES.map(lambda s: idx[par[s]]).to_numpy(), device=DEV)
    num, hot = cond_matrix(d, "base+comp")
    Y = torch.as_tensor(y, dtype=torch.float32, device=DEV)
    groups = d.paper_group.astype(str).to_numpy()
    if FINAL:
        import split as tsplit
        mk = tsplit.masks(d)
        folds = np.where(mk["test"], 0, np.where(mk["dev_newcomp" if "--newcomp" in sys.argv else "dev"], -1, -2))
    else:
        folds = group_folds(groups, 5, REP)
    pred = np.full(len(y), np.nan)
    for j in (range(1) if "--quick" in sys.argv or FINAL else range(5)):
        torch.manual_seed(REP * 10 + j)
        rng = np.random.default_rng(REP * 10 + j)
        tr, te = ((folds == -1), (folds == 0)) if FINAL else (folds != j, folds == j)
        fit, val = val_split(tr, groups, rng)
        with np.errstate(all="ignore"):
            mu, sd = np.nanmean(num[fit], 0), np.nanstd(num[fit], 0)
        mu, sd = np.nan_to_num(mu), np.nan_to_num(sd) + 1e-6
        z = np.clip((num - mu) / sd, -10, 10)
        miss = np.isnan(z)
        C = torch.as_tensor(np.concatenate([np.where(miss, 0, z), miss, hot], 1), dtype=torch.float32, device=DEV)
        net = Net(C.shape[1]).to(DEV)
        opt = torch.optim.AdamW([{"params": net.mp.parameters(), "lr": 5e-5}, {"params": net.head.parameters(), "lr": 1e-3}],
                                weight_decay=1e-3)

        def predict(rows):
            net.eval()
            with torch.no_grad():
                h = embed_all(net.mp, G)
                out = [net.head(torch.cat([h[mol[r]], C[r]], 1)).squeeze(1) for r in
                       (torch.as_tensor(rows[s:s + 4096], device=DEV) for s in range(0, len(rows), 4096))]
            return torch.cat(out)

        steps = len(fit) // 256 + 1
        every = max(1, steps // 2)
        best, best_state, bad, step, tf, stop = np.inf, None, 0, 0, time.time(), False
        for ep in range(EPOCHS):
            perm = rng.permutation(fit)
            for s in range(0, len(perm), 256):
                net.train()
                b = torch.as_tensor(perm[s:s + 256], device=DEV)
                loss = nn.functional.mse_loss(net(G, mol[b], C[b]), Y[b])
                opt.zero_grad(set_to_none=True)
                loss.backward()
                nn.utils.clip_grad_norm_(net.parameters(), 5.0)
                opt.step()
                step += 1
                if step % every == 0:
                    v = float(nn.functional.mse_loss(predict(val), Y[torch.as_tensor(val, device=DEV)]))
                    if v < best - 1e-5:
                        best, bad = v, 0
                        best_state = {k: w.detach().clone() for k, w in net.state_dict().items()}
                    else:
                        bad += 1
                    print(f"  fold {j} epoch {step / steps:.1f}: val RMSE {v ** 0.5:.3f} (best {best ** 0.5:.3f}) "
                          f"({time.time() - t0:.0f} s)", flush=True)
                    if bad >= 3 or time.time() - tf > 60 * MINUTES:
                        stop = True
                        break
                if "--quick" in sys.argv and step == 20:
                    print(f"  20 steps in {time.time() - tf:.0f} s", flush=True)
            if stop:
                break
        net.load_state_dict(best_state)
        pred[te] = predict(np.flatnonzero(te)).cpu().numpy()      # not capped
        del net, opt, best_state
        torch.cuda.empty_cache()
    if "--quick" in sys.argv:
        sys.exit(0)
    (mc.OUT / "pred").mkdir(parents=True, exist_ok=True)
    if FINAL:
        te = folds == 0
        pd.DataFrame({"sample_id": d.sample_id[te], "pred": pred[te],
                      "train_variant": "newcomp" if "--newcomp" in sys.argv else "dev"}).to_parquet(mc.OUT / "pred" / f"test_ip{'_newcomp' if '--newcomp' in sys.argv else ''}__ft__chemeleon__seed{REP}.parquet", index=False)
        print(f"ft chemeleon final seed {REP}: {int(te.sum())} test predictions written ({time.time() - t0:.0f} s)")
        sys.exit(0)
    pd.DataFrame({"sample_id": d.sample_id, "fold": folds, "pred": pred}).to_parquet(mc.OUT / "pred" / f"{'val_' if VAL else ''}ip__ft__chemeleon__rep{REP}.parquet", index=False)
    S = mc.Scorer(d, "ip", score_mask=mc.split_test(d, test_only=True)[0])     # no test-paper rows in the printed scores
    print("ft chemeleon rep", REP, {k: round(v, 3) for k, v in S.score(pred).items()}, f"({time.time() - t0:.0f} s)")

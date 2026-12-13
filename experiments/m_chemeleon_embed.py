"""Frozen CheMeleon embeddings (mean-aggregated 2048-d message-passing output) of every structure of
cache/m_m2/smiles.csv (the SMILES as stored and its parent). Same recipe as the CheMeleon encoder of the moleculedb
package (chemprop BondMessagePassing with the checkpoint's hyper-parameters, SimpleMoleculeMolGraphFeaturizer,
MeanAggregation).

Runs in an environment that has chemprop (chemprop 2.0.0, torch CPU is enough):
    python -X utf8 m_chemeleon_embed.py
Writes cache/m_m2/chemeleon.parquet (index = SMILES, 2048 float32 columns). No labels involved.
"""
import sys
import time
import os
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from chemprop import data, featurizers, nn
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent
WEIGHTS = HERE / "models" / "chemeleon_mp.pt"
# the work folder of data.py (EXCORR2_WORK for a smoke test)
OUT = (Path(os.environ["EXCORR2_WORK"]) if os.environ.get("EXCORR2_WORK") else Path(__file__).resolve().parent) / "cache" / "m_m2"


def model(device="cpu"):
    ckpt = torch.load(WEIGHTS, weights_only=True, map_location=device)
    mp = nn.BondMessagePassing(**ckpt["hyper_parameters"])
    mp.load_state_dict(ckpt["state_dict"])
    return mp.to(device).eval(), ckpt


def embed(smiles, bs=256):
    mp, _ = model()
    agg = nn.MeanAggregation()
    feat = featurizers.SimpleMoleculeMolGraphFeaturizer()
    out = np.full((len(smiles), mp.output_dim), np.nan, np.float32)
    t0 = time.time()
    for s in range(0, len(smiles), bs):
        mols, idx = [], []
        for i in range(s, min(s + bs, len(smiles))):
            m = Chem.MolFromSmiles(smiles[i])
            if m is not None and m.GetNumAtoms() > 0:
                mols.append(m)
                idx.append(i)
        if not mols:
            continue
        bmg = data.BatchMolGraph([feat(m) for m in mols])
        with torch.no_grad():
            out[idx] = agg(mp(bmg), bmg.batch).float().numpy()
        print(f"  {min(s + bs, len(smiles))}/{len(smiles)} ({time.time() - t0:.0f} s)", flush=True)
    return out


if __name__ == "__main__":
    t = pd.read_csv(OUT / "smiles.csv")
    u = sorted(set(t.smiles) | set(t.parent))
    if "--test" in sys.argv:
        u = u[:20]
    mp, ckpt = model()
    print("hyper-parameters:", {k: v for k, v in ckpt["hyper_parameters"].items() if not hasattr(v, "shape")})
    E = embed(u)
    bad = int(np.isnan(E).any(1).sum())
    print(f"{len(u)} structures embedded, {bad} failed, dim {E.shape[1]}")
    f = OUT / ("chemeleon_test.parquet" if "--test" in sys.argv else "chemeleon.parquet")
    pd.DataFrame(E, index=u, columns=[f"e{i}" for i in range(E.shape[1])]).to_parquet(f)
    print("written", f)

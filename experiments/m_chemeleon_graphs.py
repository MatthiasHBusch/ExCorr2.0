"""Chemprop graphs (SimpleMoleculeMolGraphFeaturizer, as CheMeleon was trained) of every parent structure of
cache/m_m2/smiles.csv -> cache/m_m2/chemeleon_graphs.npz, so that the fine-tuning (m_chemeleon_ft.py) can run on the
GPU in an environment that has CUDA torch but no chemprop. Run in an environment with chemprop (2.0.0):
    python -X utf8 m_chemeleon_graphs.py
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd
from chemprop import featurizers
from rdkit import Chem

# the work folder of data.py (EXCORR2_WORK for a smoke test)
OUT = (Path(os.environ["EXCORR2_WORK"]) if os.environ.get("EXCORR2_WORK") else Path(__file__).resolve().parent) / "cache" / "m_m2"
par = sorted(pd.read_csv(OUT / "smiles.csv").parent.unique())
feat = featurizers.SimpleMoleculeMolGraphFeaturizer()
V, E, EI, REV, na, nb = [], [], [], [], [], []
for s in par:
    g = feat(Chem.MolFromSmiles(s))
    V.append(g.V); E.append(g.E); EI.append(g.edge_index); REV.append(g.rev_edge_index)
    na.append(len(g.V)); nb.append(len(g.E))
np.savez(OUT / "chemeleon_graphs.npz", smiles=np.array(par, dtype=object), V=np.concatenate(V).astype(np.float32),
         E=np.concatenate(E).astype(np.float32), edge_index=np.concatenate(EI, 1).astype(np.int64),
         rev=np.concatenate(REV).astype(np.int64), n_atoms=np.array(na), n_bonds=np.array(nb))
print(f"{len(par)} graphs, {sum(na)} atoms, {sum(nb)} directed bonds, d_v {V[0].shape[1]}, d_e {E[0].shape[1]}")

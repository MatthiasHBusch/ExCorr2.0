"""Mordred 2D descriptors of every parent structure of cache/m_m2/smiles.csv -> cache/m_m2/mordred_raw.parquet
(index = parent SMILES; descriptor errors -> NaN). The label-free filter is applied in m_run.py (mordred_filtered). No labels."""
import time

import numpy as np
import pandas as pd
from mordred import Calculator, descriptors
from rdkit import Chem, RDLogger

import m_common as mc

RDLogger.DisableLog("rdApp.*")

if __name__ == "__main__":
    t0 = time.time()
    par = sorted(pd.read_csv(mc.OUT / "smiles.csv").parent.unique())
    calc = Calculator(descriptors, ignore_3D=True)
    mols = [Chem.MolFromSmiles(s) for s in par]
    df = calc.pandas(mols, nproc=6, quiet=True)
    df = df.apply(pd.to_numeric, errors="coerce").astype(np.float64)
    df = df.replace([np.inf, -np.inf], np.nan).clip(-1e12, 1e12).astype(np.float32)
    df.index = par
    df.columns = [str(c) for c in df.columns]
    df.to_parquet(mc.OUT / "mordred_raw.parquet")
    print(f"{len(par)} parents, {df.shape[1]} descriptors, {time.time() - t0:.0f} s")

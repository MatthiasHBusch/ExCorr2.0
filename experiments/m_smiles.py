"""The unique structures of data.load() (isomeric_SMILES) and their parent (largest fragment, data.parent) as a
SMILES list for the embedding scripts: cache/m_m2/smiles.csv. No labels."""
import pandas as pd
from rdkit import Chem

import m_common as mc
from data import load, parent

d = load()
u = sorted(d.isomeric_SMILES.unique())
par = [Chem.MolToSmiles(parent(s)) for s in u]
mc.OUT.mkdir(parents=True, exist_ok=True)
t = pd.DataFrame({"smiles": u, "parent": par})
t.to_csv(mc.OUT / "smiles.csv", index=False)
print(f"{len(t)} structures, {int((t.smiles != t.parent).sum())} with a parent that differs, {t.parent.nunique()} unique parents")

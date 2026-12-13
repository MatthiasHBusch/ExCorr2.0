"""Fill the molecule-feature cache for every structure c_compare.py will ask for (run once before its array:
parallel tasks would otherwise write cache/molfeat_fp1024.parquet at the same time). Covers ExCorr 2.0, ExCorr 1 as
released, the Gong collection and CORDATA."""
import oldsets
from data import load, mol_features

s = (set(load().isomeric_SMILES) | set(oldsets.released_excorr1().isomeric_SMILES) | set(oldsets.mendeley().isomeric_SMILES)
     | set(oldsets.cordata().isomeric_SMILES))
print(len(s), "structures;", mol_features(sorted(s)).shape)

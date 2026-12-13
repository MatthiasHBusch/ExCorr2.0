"""Molecule -> model input: graphs, descriptors, fingerprints.

Everything here works on the *molecule table* (one row per distinct structure), never on
samples. A solvent that appears in 100k solubility records is featurised once.

Three featurisations, because the question is which of them generalises:

* `GraphStore` — atom/bond graphs for message passing, packed into flat tensors that live
  on the GPU for the whole run. `batch(ids)` assembles a disjoint-union graph for any set
  of molecules with pure tensor ops, so no Python loop runs per molecule during training.
* `descriptors()` — the ~210 RDKit 2D descriptors, quantile-normalised. Hand-designed but
  physically motivated (logP, TPSA, charges, counts). They are also the *computed labels*
  for descriptor pretraining: predicting them is a free task on any molecule.
* `fingerprints()` (ECFP counts) lives in the experiment code and is reused.
"""

from __future__ import annotations

import hashlib
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
CACHE = ROOT / "results" / "cache"

# --------------------------------------------------------------------------------------
# Atom and bond features (chemprop-style, trimmed to what the corpus contains)
# --------------------------------------------------------------------------------------

ELEMENTS = [1, 3, 5, 6, 7, 8, 9, 11, 12, 13, 14, 15, 16, 17, 19, 20, 26, 29, 30, 34, 35, 53]
DEGREES = [0, 1, 2, 3, 4, 5, 6]
CHARGES = [-2, -1, 0, 1, 2]
N_HS = [0, 1, 2, 3, 4]
HYBRID = ["S", "SP", "SP2", "SP3", "SP3D", "SP3D2"]
BOND_TYPES = ["SINGLE", "DOUBLE", "TRIPLE", "AROMATIC"]
STEREO = ["STEREONONE", "STEREOZ", "STEREOE", "STEREOCIS", "STEREOTRANS", "STEREOANY"]


def _onehot(v, choices):
    out = [0.0] * (len(choices) + 1)  # last slot = other
    out[choices.index(v) if v in choices else -1] = 1.0
    return out


def atom_features(a) -> list[float]:
    return (
        _onehot(a.GetAtomicNum(), ELEMENTS)
        + _onehot(a.GetTotalDegree(), DEGREES)
        + _onehot(a.GetFormalCharge(), CHARGES)
        + _onehot(a.GetTotalNumHs(), N_HS)
        + _onehot(str(a.GetHybridization()), HYBRID)
        + [float(a.GetIsAromatic()), float(a.IsInRing()), a.GetMass() / 100.0]
        + [float(a.IsInRingSize(k)) for k in (3, 4, 5, 6, 7)]
        + [float(a.GetChiralTag() != 0)]
    )


def bond_features(b) -> list[float]:
    return (
        _onehot(str(b.GetBondType()), BOND_TYPES)
        + [float(b.GetIsConjugated()), float(b.IsInRing())]
        + _onehot(str(b.GetStereo()), STEREO)
    )


N_ATOM_FEAT = len(ELEMENTS) + len(DEGREES) + len(CHARGES) + len(N_HS) + len(HYBRID) + 5 + 3 + 5 + 1
N_BOND_FEAT = len(BOND_TYPES) + 1 + 2 + len(STEREO) + 1


def _graph(smiles: str):
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        # A placeholder single dummy atom keeps the table aligned; count them upstream.
        return np.zeros((1, N_ATOM_FEAT), np.float32), np.zeros((0, 2), np.int32), np.zeros((0, N_BOND_FEAT), np.float32)
    x = np.asarray([atom_features(a) for a in mol.GetAtoms()], np.float32)
    src, feats = [], []
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        f = bond_features(b)
        # directed pair (i->j, j->i) at positions 2k, 2k+1: the reverse of edge e is e ^ 1
        src += [(i, j), (j, i)]
        feats += [f, f]
    e = np.asarray(src, np.int32).reshape(-1, 2)
    ef = np.asarray(feats, np.float32).reshape(-1, N_BOND_FEAT)
    return x, e, ef


def _graphs_chunk(smiles: list[str]):
    return [_graph(s) for s in smiles]


def _key(smiles: list[str], tag: str) -> Path:
    h = hashlib.blake2b(("\n".join(smiles) + tag).encode(), digest_size=8).hexdigest()
    return CACHE / f"{tag}_{h}.npz"


def _parallel(fn, smiles: list[str], chunk: int = 2000):
    parts = [smiles[i : i + chunk] for i in range(0, len(smiles), chunk)]
    workers = max(1, min(len(parts), (os.cpu_count() or 4) - 2))
    if workers == 1:
        return [r for p in parts for r in fn(p)]
    with ProcessPoolExecutor(workers) as ex:
        return [r for res in ex.map(fn, parts) for r in res]


class GraphStore:
    """All molecule graphs of the table, packed flat on one device."""

    def __init__(self, smiles: list[str], device: str = "cuda"):
        import torch

        path = _key(smiles, "graphs")
        if path.exists():
            z = np.load(path)
            x, e, ef, a_ptr, e_ptr = z["x"], z["e"], z["ef"], z["a_ptr"], z["e_ptr"]
        else:
            graphs = _parallel(_graphs_chunk, smiles)
            x = np.concatenate([g[0] for g in graphs])
            e = np.concatenate([g[1] for g in graphs])
            ef = np.concatenate([g[2] for g in graphs])
            a_ptr = np.concatenate([[0], np.cumsum([len(g[0]) for g in graphs])]).astype(np.int64)
            e_ptr = np.concatenate([[0], np.cumsum([len(g[1]) for g in graphs])]).astype(np.int64)
            CACHE.mkdir(parents=True, exist_ok=True)
            np.savez(path, x=x, e=e, ef=ef, a_ptr=a_ptr, e_ptr=e_ptr)
        T = lambda v, dt: torch.as_tensor(v, device=device, dtype=dt)
        self.x = T(x, torch.float16)
        self.e = T(e, torch.long)  # local atom indices
        self.ef = T(ef, torch.float16)
        self.a_ptr = T(a_ptr, torch.long)
        self.e_ptr = T(e_ptr, torch.long)
        self.n_mol = len(smiles)
        self.torch = torch

    def batch(self, ids):
        """Disjoint union of the graphs of molecules `ids` (a LongTensor of unique ids).

        Returns atom features, bond features, src/dst (new global atom indices), the
        reverse-edge index, and the molecule index of every atom.
        """
        torch = self.torch
        dev = ids.device
        na = self.a_ptr[ids + 1] - self.a_ptr[ids]
        ne = self.e_ptr[ids + 1] - self.e_ptr[ids]
        a_off = torch.cumsum(na, 0) - na  # new offset of each molecule's first atom
        e_off = torch.cumsum(ne, 0) - ne
        A, E = int(na.sum()), int(ne.sum())
        atom_idx = torch.repeat_interleave(self.a_ptr[ids] - a_off, na) + torch.arange(A, device=dev)
        edge_idx = torch.repeat_interleave(self.e_ptr[ids] - e_off, ne) + torch.arange(E, device=dev)
        shift = torch.repeat_interleave(a_off, ne)
        src = self.e[edge_idx, 0] + shift
        dst = self.e[edge_idx, 1] + shift
        # every molecule contributes an even number of directed edges, so pairs survive
        rev = torch.arange(E, device=dev) ^ 1
        mol_of_atom = torch.repeat_interleave(torch.arange(len(ids), device=dev), na)
        return self.x[atom_idx].float(), self.ef[edge_idx].float(), src, dst, rev, mol_of_atom, na


# --------------------------------------------------------------------------------------
# RDKit descriptors — features and computed labels at once
# --------------------------------------------------------------------------------------


def _desc_chunk(smiles: list[str]):
    from rdkit import Chem, RDLogger
    from rdkit.Chem import Descriptors

    RDLogger.DisableLog("rdApp.*")
    names = [n for n, _ in Descriptors.descList]
    out = []
    for s in smiles:
        mol = Chem.MolFromSmiles(s)
        row = [np.nan] * len(names)
        if mol is not None:
            for k, (_, fn) in enumerate(Descriptors.descList):
                try:
                    row[k] = float(fn(mol))
                except Exception:
                    pass
        out.append(row)
    return out


def descriptors(smiles: list[str]) -> tuple[np.ndarray, list[str]]:
    """(n_mol, n_desc) float32, quantile-normalised to ~N(0,1), NaN -> 0; plus names.

    Normalisation is fitted on the whole molecule table. That is label-free and
    transductive — the test molecules' *structures* are seen, never their labels — and
    it is what chemprop's rdkit_2d_normalized does too.
    """
    from rdkit.Chem import Descriptors
    from sklearn.preprocessing import QuantileTransformer

    names = [n for n, _ in Descriptors.descList]
    path = _key(smiles, "rdkit_desc")
    if path.exists():
        raw = np.load(path)["raw"]
    else:
        raw = np.asarray(_parallel(_desc_chunk, smiles, chunk=1000), np.float64)
        CACHE.mkdir(parents=True, exist_ok=True)
        np.savez(path, raw=raw)
    raw = np.where(np.isfinite(raw), raw, np.nan)
    raw = np.clip(raw, -1e8, 1e8)
    keep = (np.nanstd(raw, 0) > 0) & (np.mean(np.isnan(raw), 0) < 0.5)
    raw = raw[:, keep]
    names = [n for n, k in zip(names, keep) if k]
    med = np.nanmedian(raw, 0)
    raw = np.where(np.isnan(raw), med, raw)
    qt = QuantileTransformer(n_quantiles=1000, output_distribution="normal", subsample=200_000, random_state=0)
    z = qt.fit_transform(raw).astype(np.float32)
    return np.clip(z, -5, 5), names

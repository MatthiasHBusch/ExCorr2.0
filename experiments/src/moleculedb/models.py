"""Molecule encoders and the system model that combines them.

An encoder maps a LongTensor of molecule-table ids to one vector per molecule. The system
model never knows which encoder it holds, so every arm is the same network with a
different first stage:

    ecfp        precomputed ECFP4 counts -> MLP                  (baseline)
    desc        RDKit 2D descriptors -> MLP                      (hand-designed physics)
    dmpnn       directed message passing on the molecular graph  (chemprop-style)
    dmpnn_desc  D-MPNN readout concatenated with descriptors     (chemprop's strongest recipe)
    table:<n>   any precomputed per-molecule matrix (CheMeleon, SMILES-LM embeddings)

The system model reads a measurement as two weighted sets of molecules plus a condition
vector:

    A-set  the subject, or — for a bulk property of a mixture — every component with its
           mole fraction. A pure liquid's density and a binary mixture's density take the
           same path; the pure one is just a set of size one.
    M-set  the environment: solvent(s), cosolvent, salt, weighted by composition.

A-set pooling is the fraction-weighted mean plus a pairwise term sum_{i<j} x_i x_j (z_i*z_j),
the smallest symmetric function that can represent non-ideal mixing (excess properties are
zero for a pure compound and peak near x = 0.5 — the pairwise term has exactly that shape).
"""

from __future__ import annotations

import torch
import torch.nn as nn


def mlp(i: int, h: int, o: int, p: float = 0.1, layers: int = 2) -> nn.Sequential:
    mods, d = [], i
    for _ in range(layers - 1):
        mods += [nn.Linear(d, h), nn.LayerNorm(h), nn.ReLU(), nn.Dropout(p)]
        d = h
    mods += [nn.Linear(d, o), nn.ReLU()]
    return nn.Sequential(*mods)


# --------------------------------------------------------------------------------------
# Encoders
# --------------------------------------------------------------------------------------


class TableEncoder(nn.Module):
    """Precomputed features per molecule (fingerprint, descriptors, foundation-model
    embedding) -> MLP. `log1p` for count fingerprints."""

    def __init__(self, table: torch.Tensor, out: int, hidden: int = 1024, p: float = 0.1, log1p: bool = False):
        super().__init__()
        self.register_buffer("table", table, persistent=False)
        self.log1p = log1p
        self.net = mlp(table.shape[1], hidden, out, p)
        self.out_dim = out

    def forward(self, ids: torch.Tensor) -> torch.Tensor:
        x = self.table[ids].float()
        return self.net(torch.log1p(x) if self.log1p else x)


class DMPNN(nn.Module):
    """Directed message passing (Yang et al. 2019, chemprop), batched on a GraphStore.

    Messages live on directed bonds; a bond's update excludes the message coming back
    along its own reverse, which is what stops information from echoing between two
    atoms. Readout is mean AND sum over atoms: mean for intensive properties, sum for
    extensive ones (heat capacity, boiling point grow with size), and the network picks.
    """

    def __init__(self, store, out: int, hidden: int = 300, depth: int = 4, p: float = 0.1, extra: torch.Tensor | None = None):
        super().__init__()
        from .featurize import N_ATOM_FEAT, N_BOND_FEAT

        self.store = store
        self.depth = depth
        self.W_i = nn.Linear(N_ATOM_FEAT + N_BOND_FEAT, hidden, bias=False)
        self.W_h = nn.Linear(hidden, hidden, bias=False)
        self.W_o = nn.Linear(N_ATOM_FEAT + hidden, hidden)
        self.drop = nn.Dropout(p)
        if extra is not None:
            self.register_buffer("extra", extra, persistent=False)
        else:
            self.extra = None
        n_extra = 0 if extra is None else extra.shape[1]
        self.readout = nn.Sequential(nn.Linear(2 * hidden + n_extra, out), nn.ReLU())
        self.hidden = hidden
        self.out_dim = out

    @property
    def atom_dim(self) -> int:
        return self.hidden

    def atoms(self, ids: torch.Tensor):
        """Atom embeddings after message passing, before pooling (for the coupled model)."""
        x, ef, src, dst, rev, mol, na = self.store.batch(ids)
        return self._mp(x, ef, src, dst, rev), mol, na

    def pool(self, hv, mol, na, ids=None):
        s = torch.zeros(len(na), self.hidden, device=hv.device, dtype=hv.dtype).index_add_(0, mol, hv)
        parts = [s / na.clamp(min=1).unsqueeze(1).to(s.dtype), s / 10.0]
        if self.extra is not None:
            parts.append(self.extra[ids].float())
        return self.readout(torch.cat(parts, 1))

    def _mp(self, x, ef, src, dst, rev):
        A = x.shape[0]
        h0 = torch.relu(self.W_i(torch.cat([x[src], ef], 1)))
        h = h0
        for _ in range(self.depth - 1):
            agg = torch.zeros(A, self.hidden, device=x.device, dtype=h.dtype).index_add_(0, dst, h)
            m = agg[src] - h[rev]
            h = self.drop(torch.relu(h0 + self.W_h(m)))
        agg = torch.zeros(A, self.hidden, device=x.device, dtype=h.dtype).index_add_(0, dst, h)
        return self.drop(torch.relu(self.W_o(torch.cat([x, agg], 1))))

    def forward(self, ids: torch.Tensor) -> torch.Tensor:
        x, ef, src, dst, rev, mol, na = self.store.batch(ids)
        A = x.shape[0]
        h0 = torch.relu(self.W_i(torch.cat([x[src], ef], 1)))
        h = h0
        for _ in range(self.depth - 1):
            agg = torch.zeros(A, self.hidden, device=x.device, dtype=h.dtype).index_add_(0, dst, h)
            m = agg[src] - h[rev]
            h = self.drop(torch.relu(h0 + self.W_h(m)))
        agg = torch.zeros(A, self.hidden, device=x.device, dtype=h.dtype).index_add_(0, dst, h)
        hv = self.drop(torch.relu(self.W_o(torch.cat([x, agg], 1))))
        s = torch.zeros(len(ids), self.hidden, device=x.device, dtype=hv.dtype).index_add_(0, mol, hv)
        mean = s / na.clamp(min=1).unsqueeze(1).to(s.dtype)
        parts = [mean, s / 10.0]
        if self.extra is not None:
            parts.append(self.extra[ids].float())
        return self.readout(torch.cat(parts, 1))


def _pack(h: torch.Tensor, mol: torch.Tensor, na: torch.Tensor):
    """Atoms (A, d), contiguous per molecule -> dense (M, L, d) plus padding mask (M, L)."""
    M, L = len(na), int(na.max()) if len(na) else 0
    off = torch.cumsum(na, 0) - na
    pos = torch.arange(h.shape[0], device=h.device) - off[mol]
    dense = h.new_zeros(M, max(L, 1), h.shape[1])
    dense[mol, pos] = h
    mask = torch.arange(max(L, 1), device=h.device)[None, :] >= na[:, None]
    return dense, mask, pos


class GPSEncoder(nn.Module):
    """GPS-style graph transformer (Rampášek et al. 2022): every layer adds a local
    message-passing update (GINE over bonds) and a global multi-head self-attention update
    over all atoms of the molecule. Local MP carries the bond structure; attention lets
    distant atoms (a donor and an acceptor at opposite ends of a chromophore) interact in
    one step instead of `depth` steps.
    """

    def __init__(self, store, out: int, d: int = 256, layers: int = 4, heads: int = 8, p: float = 0.1):
        super().__init__()
        from .featurize import N_ATOM_FEAT, N_BOND_FEAT

        self.store = store
        self.inp = nn.Linear(N_ATOM_FEAT, d)
        self.edge = nn.ModuleList([nn.Linear(N_BOND_FEAT, d) for _ in range(layers)])
        self.local = nn.ModuleList([nn.Sequential(nn.Linear(d, d), nn.ReLU(), nn.Linear(d, d)) for _ in range(layers)])
        self.attn = nn.ModuleList([nn.MultiheadAttention(d, heads, dropout=p, batch_first=True) for _ in range(layers)])
        self.ff = nn.ModuleList([nn.Sequential(nn.Linear(d, 2 * d), nn.ReLU(), nn.Dropout(p), nn.Linear(2 * d, d))
                                 for _ in range(layers)])
        self.n1 = nn.ModuleList([nn.LayerNorm(d) for _ in range(layers)])
        self.n2 = nn.ModuleList([nn.LayerNorm(d) for _ in range(layers)])
        self.drop = nn.Dropout(p)
        self.readout = nn.Sequential(nn.Linear(2 * d, out), nn.ReLU())
        self.d, self.out_dim, self.atom_dim = d, out, d

    def atoms(self, ids):
        x, ef, src, dst, rev, mol, na = self.store.batch(ids)
        h = self.inp(x)
        for i in range(len(self.attn)):
            msg = torch.relu(h[src] + self.edge[i](ef))
            agg = torch.zeros_like(h).index_add_(0, dst, msg)
            h_loc = self.local[i](h + agg)
            dense, mask, pos = _pack(h, mol, na)
            a, _ = self.attn[i](dense, dense, dense, key_padding_mask=mask, need_weights=False)
            h = self.n1[i](h + self.drop(h_loc) + self.drop(a[mol, pos]))
            h = self.n2[i](h + self.drop(self.ff[i](h)))
        return h, mol, na

    def pool(self, h, mol, na, ids=None):
        s = torch.zeros(len(na), self.d, device=h.device, dtype=h.dtype).index_add_(0, mol, h)
        return self.readout(torch.cat([s / na.clamp(min=1).unsqueeze(1).to(s.dtype), s / 10.0], 1))

    def forward(self, ids):
        h, mol, na = self.atoms(ids)
        return self.pool(h, mol, na)


_CHEMELEON_GRAPHS: dict = {}  # featurised graphs, shared by every ChemeleonEncoder in the process


class ChemeleonEncoder(nn.Module):
    """CheMeleon (Mordred-pretrained chemprop D-MPNN, d_h 2048, depth 6), fine-tuned.

    The frozen-embedding arm (`table:chemeleon`) is not how CheMeleon's authors use it;
    this is. Graphs are featurised once with chemprop's own featuriser (CheMeleon's
    weights expect exactly those 72 atom / 14 bond features) and batched per step.
    """

    def __init__(self, smiles: list[str], weights, out: int, device: str = "cuda"):
        super().__init__()
        from chemprop import featurizers, nn as cnn
        from rdkit import Chem, RDLogger

        RDLogger.DisableLog("rdApp.*")
        ckpt = torch.load(weights, weights_only=True, map_location="cpu")
        self.mp = cnn.BondMessagePassing(**ckpt["hyper_parameters"])
        self.mp.load_state_dict(ckpt["state_dict"])
        self.agg = cnn.MeanAggregation()
        # featurise once per process: every new model (each family fold, each scratch fit)
        # used to rebuild ~46 k chemprop MolGraph objects, and the copies piled up to 13-20 GB
        key = (len(smiles), hash(tuple(smiles)))
        if key not in _CHEMELEON_GRAPHS:
            feat = featurizers.SimpleMoleculeMolGraphFeaturizer()
            dummy = feat(Chem.MolFromSmiles("C"))
            graphs = []
            for s in smiles:
                m = Chem.MolFromSmiles(s)
                graphs.append(feat(m) if m is not None and m.GetNumAtoms() else dummy)
            _CHEMELEON_GRAPHS.clear()
            _CHEMELEON_GRAPHS[key] = graphs
        self.graphs = _CHEMELEON_GRAPHS[key]
        self.readout = nn.Sequential(nn.Linear(self.mp.output_dim, out), nn.ReLU())
        self.out_dim = out
        self.device = device

    def forward(self, ids: torch.Tensor) -> torch.Tensor:
        from chemprop.data import BatchMolGraph

        bmg = BatchMolGraph([self.graphs[i] for i in ids.tolist()])
        bmg.to(ids.device)
        return self.readout(self.agg(self.mp(bmg), bmg.batch))


# --------------------------------------------------------------------------------------
# System model
# --------------------------------------------------------------------------------------


def _encode_set(enc: nn.Module, ids: torch.Tensor, w: torch.Tensor):
    """(B, K) ids with -1 padding -> (B, K, D) embeddings, encoding each molecule once."""
    valid = ids >= 0
    B, K = ids.shape
    out = torch.zeros(B, K, enc.out_dim, device=ids.device)
    if valid.any():
        uniq, inv = torch.unique(ids[valid], return_inverse=True)
        z = enc(uniq)
        out[valid] = z[inv].to(out.dtype)
    return out * (w * valid).unsqueeze(-1), valid


class SystemModel(nn.Module):
    def __init__(self, analyte: nn.Module, medium: nn.Module, n_cond: int, n_tasks: int, width: int = 256, p: float = 0.1,
                 n_ctx: int = 0, d_ctx: int = 32, extra_in: int = 0):
        super().__init__()
        self.analyte = analyte
        self.medium = medium
        da, dm = analyte.out_dim, medium.out_dim
        # categorical context (material, method, unresolved medium): one learned vector per
        # token, summed. Index 0 is padding.
        self.ctx_emb = nn.Embedding(n_ctx + 1, d_ctx, padding_idx=0) if n_ctx else None
        hid = max(512, 2 * width)
        self.trunk = nn.Sequential(
            nn.Linear(2 * da + dm + n_cond + (d_ctx if n_ctx else 0) + extra_in, hid), nn.LayerNorm(hid), nn.ReLU(), nn.Dropout(p),
            nn.Linear(hid, width), nn.ReLU(),
        )
        self.head_w = nn.Parameter(torch.zeros(n_tasks, width))
        self.head_b = nn.Parameter(torch.zeros(n_tasks))

    def embed(self, a_ids, a_w, m_ids, m_w, cond, ctx=None):
        za, _ = _encode_set(self.analyte, a_ids, a_w)  # already weighted by x_i
        first = za.sum(1)
        # sum_{i<j} x_i x_j z_i*z_j = ((sum x z)^2 - sum (x z)^2) / 2, elementwise
        pair = 0.5 * (first * first - (za * za).sum(1))
        zm, _ = _encode_set(self.medium, m_ids, m_w)
        parts = [first, pair, zm.sum(1), cond]
        if self.ctx_emb is not None:
            parts.append(self.ctx_emb(ctx + 1).sum(1))
        return self.trunk(torch.cat(parts, 1))

    def forward(self, a_ids, a_w, m_ids, m_w, cond, task, ctx=None):
        h = self.embed(a_ids, a_w, m_ids, m_w, cond, ctx)
        return (h * self.head_w[task]).sum(-1) + self.head_b[task]


class CoupledSystemModel(SystemModel):
    """SystemModel plus atom-level coupling across the molecules of one measurement.

    Every atom of every participant (A-set and M-set) becomes a token, tagged with its
    set (A or M) and its component's fraction; a CLS token carries the conditions and the
    context tokens. Two transformer layers of joint self-attention let a solute atom see
    the solvent atoms, and the two components of a mixture see each other, before
    anything is pooled. The CLS output is appended to the pooled features, so the coupling
    can only add information: comparing against the uncoupled model isolates its value.
    """

    def __init__(self, analyte, medium, n_cond, n_tasks, width=256, p=0.1, n_ctx=0, d_ctx=32,
                 d_c: int = 128, layers: int = 2, heads: int = 4, max_atoms: int = 64):
        super().__init__(analyte, medium, n_cond, n_tasks, width, p, n_ctx, d_ctx, extra_in=d_c)
        self.proj_a = nn.Linear(analyte.atom_dim, d_c)
        self.proj_m = nn.Linear(medium.atom_dim, d_c)
        self.set_emb = nn.Embedding(2, d_c)
        self.frac = nn.Linear(1, d_c)
        self.cls = nn.Linear(n_cond + (d_ctx if n_ctx else 0), d_c)
        layer = nn.TransformerEncoderLayer(d_c, heads, 2 * d_c, p, batch_first=True, norm_first=True)
        self.couple = nn.TransformerEncoder(layer, layers, enable_nested_tensor=False)
        self.max_atoms = max_atoms  # per component; keeps the token count bounded for large ions

    def _set_tokens(self, enc, proj, set_id, ids, w):
        """Weighted pooled per-slot embeddings (B, K, D) and atom tokens (B, T, d_c) + mask."""
        B, K = ids.shape
        valid = ids >= 0
        pooled = torch.zeros(B, K, enc.out_dim, device=ids.device)
        if not valid.any():
            return pooled, None, None
        uniq, inv = torch.unique(ids[valid], return_inverse=True)
        h, mol, na = enc.atoms(uniq)
        z = enc.pool(h, mol, na, uniq)
        slot = torch.full((B, K), -1, device=ids.device, dtype=torch.long)
        slot[valid] = inv
        pooled[valid] = z[inv].to(pooled.dtype)
        off = torch.cumsum(na, 0) - na
        ht = proj(h)
        toks, masks = [], []
        for j in range(K):
            ok = slot[:, j] >= 0
            if not ok.any():
                continue
            u = slot[:, j].clamp(min=0)
            n_j = torch.where(ok, na[u], torch.zeros_like(na[u])).clamp(max=self.max_atoms)
            L = int(n_j.max())
            ar = torch.arange(L, device=ids.device)
            m = ar[None, :] >= n_j[:, None]
            idx = (off[u][:, None] + ar[None, :]).clamp(max=h.shape[0] - 1)
            tok = ht[idx] + self.set_emb.weight[set_id] + self.frac(w[:, j:j + 1]).unsqueeze(1)
            toks.append(tok.masked_fill(m.unsqueeze(-1), 0.0))
            masks.append(m)
        return pooled * (w * valid).unsqueeze(-1), torch.cat(toks, 1), torch.cat(masks, 1)

    def embed(self, a_ids, a_w, m_ids, m_w, cond, ctx=None):
        za, ta, ma = self._set_tokens(self.analyte, self.proj_a, 0, a_ids, a_w)
        zm, tm, mm = self._set_tokens(self.medium, self.proj_m, 1, m_ids, m_w)
        first = za.sum(1)
        pair = 0.5 * (first * first - (za * za).sum(1))
        parts = [first, pair, zm.sum(1), cond]
        c_in = [cond]
        if self.ctx_emb is not None:
            ce = self.ctx_emb(ctx + 1).sum(1)
            parts.append(ce)
            c_in.append(ce)
        cls = self.cls(torch.cat(c_in, 1)).unsqueeze(1)
        seq = [cls] + [x for x in (ta, tm) if x is not None]
        msk = [torch.zeros(cls.shape[0], 1, dtype=torch.bool, device=cls.device)] + [x for x in (ma, mm) if x is not None]
        out = self.couple(torch.cat(seq, 1), src_key_padding_mask=torch.cat(msk, 1))[:, 0]
        parts.append(out)
        return self.trunk(torch.cat(parts, 1))


class DescriptorHead(nn.Module):
    """Encoder + linear map onto the RDKit descriptor vector: the computed-label pretext
    task. Predicting ~200 physically meaningful numbers from the graph alone forces the
    encoder to learn what those numbers summarise — CheMeleon's recipe with RDKit in place
    of Mordred."""

    def __init__(self, enc: nn.Module, n_desc: int):
        super().__init__()
        self.enc = enc
        self.lin = nn.Linear(enc.out_dim, n_desc)

    def forward(self, ids):
        return self.lin(self.enc(ids))

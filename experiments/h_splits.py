"""Split groups: time, fingerprint clusters, author groups.

    time_periods(d)          period per row for the rolling-origin time split, and the first year of each period
    cluster_groups(d)        Butina clusters of the parents' Morgan fingerprints (Tanimoto distance 0.6), merged so
                             that one compound never falls into two clusters
    author_groups(d)         connected components of papers that share at least two authors; a paper without
                             authors is a group of its own
    author_keys(s)           the author keys of one `ref_authors` string
    flagged(d, what)         rows of the sensitivity runs (fm_run.py --without): "computed" or "figure"

Used by fm_run.py. Every function is deterministic (no seed).
"""
import unicodedata
from collections import defaultdict

import numpy as np
import pandas as pd

import rankm
from data import CACHE, FLAT, merge_groups, parent, write_atomic

# Rolling origin: a model trained on all papers published before the first year of a period predicts the rows of that
# period. Origins every two years from 2016: before 2016 there are about 26,000 rows to train on, after 2022 about
# 7,000 rows to test. TIME_CUT: the single cut (train before 2020, test from
# 2020 on), about a quarter of the rows.
ORIGINS = [2016, 2018, 2020, 2022]
TIME_CUT = 2020


def time_periods(d, origins=ORIGINS):
    """Fold per row: -1 for rows before the first origin (training only), i for rows from origins[i] up to the next
    origin, and -2 for rows without a year (never used: they cannot be placed before or after an origin).
    The year is that of the paper, not of the row: some papers carry several `Year` values (17 papers); a paper counts from its latest year, so all its rows fall on one side."""
    year = pd.to_numeric(d.Year, errors="coerce").astype(float)
    year = year.groupby(rankm.paper_key(d).astype(str).to_numpy()).transform("max").to_numpy(float)
    f = np.full(len(d), -1, dtype=int)
    for i, o in enumerate(origins):
        f[year >= o] = i
    f[np.isnan(year)] = -2
    return f, year


def cluster_groups(d, cutoff=0.6, radius=2, nbits=2048):
    """Butina clustering (RDKit) of the distinct parent structures on Morgan bit fingerprints, Tanimoto distance
    <= cutoff to the cluster centre. Cached per set of structures in CACHE/cluster_butina<cutoff>_flat.parquet.
    The structures are the stereo-free ones (data.FLAT): a cluster is a group key and must not depend on the
    configuration (the bit fingerprint has no chirality either)."""
    from rdkit import Chem, DataStructs
    from rdkit.Chem import rdFingerprintGenerator
    from rdkit.ML.Cluster import Butina
    smiles = sorted(d[FLAT].unique())
    f = CACHE / f"cluster_butina{int(cutoff * 100):02d}_flat.parquet"
    if f.exists():
        t = pd.read_parquet(f)
        if set(t.index) >= set(smiles):
            return _merged(d, t)
    par = {s: Chem.MolToSmiles(parent(s)) for s in smiles}
    uniq = sorted(set(par.values()))
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=nbits)
    fps = [gen.GetFingerprint(Chem.MolFromSmiles(p)) for p in uniq]
    dist = []
    for i in range(1, len(fps)):
        dist.extend(1 - np.asarray(DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i])))
    cl = Butina.ClusterData(dist, len(fps), cutoff, isDistData=True)
    of = {}
    for c, members in enumerate(cl):
        for m in members:
            of[uniq[m]] = f"cl{c}"
    t = pd.DataFrame({"cluster": [of[par[s]] for s in smiles]}, index=smiles)
    CACHE.mkdir(parents=True, exist_ok=True)
    write_atomic(f, t.to_parquet)
    return _merged(d, t)


def _merged(d, t):
    """Clusters merged over compound_key and over the InChIKey skeleton."""
    return merge_groups(merge_groups(d[FLAT].map(t.cluster).to_numpy(), d.compound), d.inchikey_skeleton)


def author_keys(s):
    out = set()
    for a in str(s).replace(";", ",").replace(" and ", ",").split(","):
        a = unicodedata.normalize("NFKD", a).encode("ascii", "ignore").decode().lower().replace(".", " ").replace("-", " ")
        tok = [t for t in a.split() if t]
        if len(tok) >= 2:
            out.add(f"{tok[-1]} {tok[0][0]}")
        elif tok and len(tok[0]) > 2:
            out.add(tok[0])
    return frozenset(out)


def author_groups(d, need=2):
    """Group per row: the connected component of its paper in the graph of papers that share at least `need` author
    keys. `ref_authors` exists for the mined blocks only; papers without authors (ExCorr 1, CORDATA, added rows) are
    groups of their own (their paper key). The paper identity is data.load()'s `paper_group` (papers linked by
    `repeats_values_of` count as one) when present."""
    paper = (d.paper_group if "paper_group" in d.columns else rankm.paper_key(d)).astype(str).to_numpy()
    auth = pd.Series(d.ref_authors.fillna("").astype(str).to_numpy()).groupby(paper).first().map(author_keys)
    up = {p: p for p in auth.index}

    def find(x):
        while up[x] != x:
            up[x] = up[up[x]]
            x = up[x]
        return x

    by_author = defaultdict(list)
    for p, keys in auth.items():
        for k in keys:
            by_author[k].append(p)
    pairs = defaultdict(int)                  # (paper, paper) -> number of shared keys, only for papers sharing one
    for ps in by_author.values():
        for i in range(len(ps)):
            for j in range(i + 1, len(ps)):
                pairs[(ps[i], ps[j]) if ps[i] < ps[j] else (ps[j], ps[i])] += 1
    for (a, b), n in pairs.items():
        if n >= need:
            ra, rb = find(a), find(b)
            if ra != rb:
                up[max(ra, rb)] = min(ra, rb)
    comp = {p: find(p) for p in auth.index}
    return np.array(["ag:" + comp[p] for p in paper], dtype=object)


def flagged(d, what):
    """Rows to leave out of training for --without."""
    if what == "computed":
        if "ie_computed" in d.columns:
            return d.ie_computed.fillna(False).astype(bool).to_numpy()
        return d.inferred_fields.fillna("").astype(str).str.contains("ie_percent").to_numpy()
    if what == "figure":
        v = d.value_from_figure
        return (v.fillna(False).astype(bool) if v.dtype == bool else
                v.fillna("").astype(str).str.lower().isin(["yes", "true", "1"])).to_numpy()
    return np.zeros(len(d), bool)

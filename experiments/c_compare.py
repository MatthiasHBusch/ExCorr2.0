"""A source of ExCorr 2.0 against ExCorr 2.0: the same model trained on the source and on the new data, same test rows.

    python c_compare.py --set excorr1|mendeley|cordata [--split paper|scaffold|random|all|a,b] [--rep R | --reps A-B]
                        [--models sar,full] [--quick] [--folds 0,1] [--force]

One call = one set, the given splits and repetitions, one output file per model:
    cache/c_pred/<set>__<split>__<model>__rep<R>.parquet   sample_id, fold, one column per arm ("<model>|<arm>"),
                                                            the S4 columns ("<model>|<arm> [source features]") and
                                                            the test subsets (in_both, in_source_papers, ...)
    cache/c_pred/<set>__<split>__<model>__rep<R>.json      training rows per arm and fold, how the source rows were
                                                            mapped to papers
Every arm predicts every row of ExCorr 2.0 (data.load()) once, from a model that did not train on that row's fold;
truth is always the value of ExCorr 2.0. g_compare.py scores the files. --quick (50 trees) and --folds (only these test
folds; the other rows stay NaN) are for smoke tests only.

Splits
    paper     primary design. Folds over paper groups: group_folds(d.paper_group, 5, rep), the folds of fm_run.py
              --split study (data.load: a paper with the papers linked to it by `repeats_values_of`). A test paper is
              in no training set of any arm.
    scaffold  secondary design. Folds over the merged scaffold groups: group_folds(d.scaffold, 5, rep). Other
              scaffolds of a test paper stay in training (the rows can then be scored by "paper seen / paper new").
    random    third design: folds over single rows,
              group_folds(d.sample_id, 5, rep). Compounds and papers of a test row are in training.

What a row may not be trained on when fold j is held out (BL[:, j]); the rules are the same for all three sources:
    rows of ExCorr 2.0          their own fold
    every source row            the folds of its twins: the rows of 2.0 that hold the same measurement (ExCorr 1:
                                same sample_id; Gong: the rows of 2.0 whose `mendeley_data_ids` name it; CORDATA: any
                                build row whose `cordata_mid` names it, and the recorded match to an ExCorr-1 row; every
                                sample id followed through the build's `duplicate_of` chain to a row of load())
      scaffold split            + the fold of the merged scaffold group of its compound (data.scaffold_key) and the
                                fold of the merged group of its own scaffold, + the twin folds of all rows of the same
                                paper and inhibitor name (Gong, CORDATA)
      paper split               + the folds of every paper of 2.0 that its paper in the source stands for, found
                                through (a) its DOI or key, (b) the paper's title (Gong), (c) the papers of the twins of
                                any row of the same source paper, (d) duplicate publications: a source paper whose
                                values the build marks as repeated (`repeats_values_of`) also stands for the earlier
                                paper. A source row whose paper cannot be linked to a paper of 2.0 (its paper is not in
                                the experiments' rows, or its identity is unknown) is in addition blocked in the fold of
                                every row of 2.0 with the same compound, base metal, concentration (2 % bins of mM)
                                and IE (rounded); and when >= 2 rows of such a source paper match rows of one paper of
                                2.0 so, the whole source paper is linked to that paper (e). The counts, and the residual
                                (still unlinked rows with value matches), are in the JSON file and in c_mapping.csv.
      random split              only the twin folds; a source row without any twin is in addition blocked in the
                                fold of every row of 2.0 with the same value key (as for unlinked rows above), so a
                                test measurement cannot come back through a source row the twin tables miss.
    rows derived from a pair    (our structures, recorded fields corrected, + medium): the rules of their source row
                                and the fold of their twin
    every version of a measurement   (a row of 2.0, its source rows, its derived rows: connected through the twin
                                relation) gets one block, the union over all versions, in every arm (paired or not),
                                so that a step between two arms is a difference in content, not in blocking. Each
                                paired arm holds a measurement once (pu: the first row of 2.0 per source measurement),
                                so the paired arms of Gong and CORDATA train on the same number of rows in every fold
                                (asserted).

--set excorr1 (both = the rows of 2.0 with a usable row of ExCorr 1 as released)
    released               ExCorr 1 as released (oldsets.py)
    released: kept         the same, only the measurements kept in 2.0 (so that the step to "v1" corrects
                           and does not also remove rows)
    v1                     the ExCorr-1 measurements as they are in ExCorr 2.0
    v1+added               + the values added from the ExCorr papers
    +10/25/50/75 %         + that share of the other papers of 2.0 (nested, seeded by the repetition); under the paper
                           split no test paper is in any of them, so the curve measures the number of training papers
    v2                     all of ExCorr 2.0
--set mendeley (the Gong collection; both = rows of 2.0 that a usable Gong row points to)
    mendeley, all papers   as published, all usable rows
    mendeley, same papers  its rows of papers that the mined block also holds
    pairs: as published    measurements both hold (one usable Gong row per row of 2.0), as published
    pairs: our structures  the same rows with the structure of 2.0, everything else as published
    pairs: corrected       the same measurements as in 2.0
    linked                 all rows of 2.0 a Gong row points to (also where the Gong row has no usable structure)
    mined                  everything mined from the papers (block "mined")
    v2                     all of ExCorr 2.0
--set cordata (both = rows of 2.0 that a usable CORDATA measurement points to)
    cordata, all           CORDATA as published
    pairs: as published / pairs: our structures       as for Gong
    pairs: recorded fields corrected                  the row of 2.0, but only in the fields
                           CORDATA records (structure, IE, concentration, temperature, time, pH, method, metal, alloy),
                           and only where CORDATA has a value: no field CORDATA left empty is filled; medium as CORDATA
                           records it (NaCl of the salt molarity or none), no printed composition
    pairs: + medium        the same with the medium of 2.0
    pairs: corrected       the rows of 2.0 (adds the fills of empty fields and the printed composition)
    v2                     all of ExCorr 2.0

S4: every arm trained on source rows also predicts the "both" rows with the source's own feature
row (the twin as published; for "our structures" the twin with our structure). Column "<model>|<arm> [source
features]", NaN outside "both". Against the column of the same arm it separates the encoding of the test row from the
content of the training set.

Models (features(): the inputs of fm_run.py's lgbm_sar and lgbm): sar = compact (sar.py + metal of a salt +
conditions + material), full = descriptors and fingerprints + metal of a salt + conditions + material. Material =
data.design block "mat": alloy group, base metal, composition as numbers, no composition basis.
"""
import json
import re
import sys
import time
import unicodedata
from pathlib import Path

import lightgbm as lgb
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

import oldsets
import rankm
import sar
from data import CACHE, CAT_COND, CAT_MAT, DATA, NUM_COND, design, load, scaffold_key
from models import LGBM, group_folds

HERE = Path(__file__).resolve().parent
AUDIT = HERE.parent / "data" / "earlier_collections"
K = 5
SPLITS = ("paper", "scaffold", "random", "steeltest")
# The comparison of the collections is scored on the steel test set only.
# split "steeltest": fold 0 = every row of the paper groups of the 10 test papers (split.masks blocked), fold 1 = the
# development rows; only fold 0 is held out and predicted (one fit per arm and repetition), with the blocking rules of
# the paper split (a source paper that stands for a test paper is not trained on). The CV splits paper / scaffold /
# random put the test papers into the cross-validation and are refused under the standard (CV_SPLITS_ALLOWED).
CV_SPLITS_ALLOWED = False
# --newcomp (with steeltest): in addition every row of the merged frame whose compound key or InChIKey
# skeleton is that of a test row is not trained on (the paper split: test papers, linked papers and test compounds removed from training).
SHARES = (0.10, 0.25, 0.50, 0.75)
SRC = " [source features]"
OUT = CACHE / "c_pred"


def arg(name, default):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


def norm_key(s):
    s = str(s if s is not None else "").strip().lower()
    for p in ("https://doi.org/", "http://doi.org/", "https://dx.doi.org/", "http://dx.doi.org/", "doi:"):
        if s.startswith(p):
            s = s[len(p):]
    return s


def norm_title(s):
    return re.sub(r"[^a-z0-9]", "", unicodedata.normalize("NFKD", str(s if s is not None else "")).lower())


def side_file(name):
    """A file of the build next to data.DATA, else in the release folder."""
    for p in (DATA.parent / name, AUDIT / "recheck" / "release" / "v2_0" / name, AUDIT / "corrected" / "v2_0" / name):
        if p.exists():
            return p
    raise FileNotFoundError(name)


class Papers:
    """The papers of the rows of d (rankm.paper_key) and the ways a source row reaches them."""

    def __init__(self, d, build, links):
        self.key = rankm.paper_key(d).astype(str).to_numpy()
        self.pid, self.names = pd.factorize(self.key)
        self.by_norm = {}
        for i, k in enumerate(self.names):
            self.by_norm.setdefault(norm_key(k), i)
        # papers that print the same values (repeat_links(): `repeats_values_of`, the pairs file of the build,
        # papers_v2_0.csv): a source row of either paper stands for both
        self.repeats = {}
        for b, a in links:
            self.repeats.setdefault(b, set()).add(a)
            self.repeats.setdefault(a, set()).add(b)
        # titles -> every DOI that carries the title (a set, not the first DOI): papers table of
        # the build (its `title` column; real titles for the ExCorr and CORDATA papers are used when the build has
        # them) and the References of rows with a DOI (titles of >= 20 letters)
        self.title_doi = {}
        pt = pd.read_csv(side_file("papers_v2_0.csv"), dtype=str).fillna("")
        pairs = list(zip(pt.title, pt.DOI)) + list(zip(build.References.fillna("").astype(str), build.DOI.fillna("").astype(str)))
        for t, doi in pairs:
            nt = norm_title(t)
            if len(nt) >= 20 and doi:
                self.title_doi.setdefault(nt, set()).add(norm_key(doi))

    def resolve(self, raw):
        """ids of the papers of d a raw key (DOI, 'ref:...', paper key of the build) stands for"""
        out, todo, seen = set(), [norm_key(raw)], set()
        while todo:
            k = todo.pop()
            if not k or k in seen:
                continue
            seen.add(k)
            if k in self.by_norm:
                out.add(self.by_norm[k])
            todo += list(self.repeats.get(k, ()))
        return out


# papers that print the same values: used to map source rows to papers (both directions) and in check(). The
# folds of the paper split come from data.load()'s `paper_group`, as in fm_run.py --split study.
def repeat_links():
    """Pairs (key B, key A) of normalised paper keys that print the same values, from every source that exists."""
    links = []
    names = set(pq.read_schema(DATA).names)
    if "repeats_values_of" in names:
        b = pd.read_parquet(DATA, columns=[c for c in ("DOI", "References", "source_block", "repeats_values_of") if c in names])
        b = b[b.repeats_values_of.fillna("").astype(str) != ""].fillna({"DOI": "", "References": ""})
        links += list(zip(rankm.paper_key(b).astype(str).map(norm_key), b.repeats_values_of.astype(str).map(norm_key)))
    f = DATA.parent / "repeated_values_pairs_v2_0.csv"
    if f.exists():
        t = pd.read_csv(f, dtype=str).fillna("")
        links += list(zip(t.later.map(norm_key), t.earlier.map(norm_key)))
    f = DATA.parent / "papers_v2_0.csv"
    if f.exists():
        t = pd.read_csv(f, dtype=str).fillna("")
        if "repeats_values_of" in t:
            t = t[(t.repeats_values_of != "") & (t.DOI != "")]
            for b, a in zip(t.DOI, t.repeats_values_of):
                for x in str(a).split(";"):
                    if x.strip():
                        links.append((norm_key(b), norm_key(x)))
    return [(b, a) for b, a in links if b and a and b != a]


def linker(links=None):
    """find(normalised key) -> root of its component over the repeat links (a key without links is its own root)."""
    up = {}

    def find(x):
        up.setdefault(x, x)
        while up[x] != x:
            up[x] = up[up[x]]
            x = up[x]
        return x

    for b, a in (repeat_links() if links is None else links):
        ra, rb = find(a), find(b)
        if ra != rb:
            up[max(ra, rb)] = min(ra, rb)
    return find


def value_key(t, ie):
    """compound | base metal | concentration bin | IE rounded. Rows without a concentration or an IE get no key
    (None): a missing value never matches."""
    c = pd.to_numeric(t.conc_mM, errors="coerce").to_numpy(float)
    ie = np.asarray(ie, float)
    ok = (c > 0) & np.isfinite(ie)
    cb = np.round(np.log10(np.where(ok, c, 1.0)) * 50).astype(int)    # bins of 10^(1/50): +-2.3 % around the centre
    key = (t.compound.astype(str).to_numpy() + "|" + t.BaseMaterial.astype(str).to_numpy() + "|" + cb.astype(str)
           + "|" + np.round(np.where(ok, ie, 0)).astype(int).astype(str))
    return np.where(ok, key, None).astype(object)


def value_matches(A, rows, d):
    """(row of A, row of d) pairs with equal value keys, for the given rows of A."""
    if not len(rows):
        return np.zeros((0, 2), int)
    kd = pd.DataFrame({"k": value_key(d, d.IE.to_numpy(float)), "v2": np.arange(len(d))}).dropna(subset=["k"])
    ku = pd.DataFrame({"k": value_key(A.iloc[rows], A.IE.to_numpy(float)[rows]), "a": rows}).dropna(subset=["k"])
    return ku.merge(kd, on="k")[["a", "v2"]].to_numpy().astype(int).reshape(-1, 2)


def read_build():
    names = set(pq.read_schema(DATA).names)
    cols = [c for c in ("sample_id", "DOI", "References", "source_block", "duplicate_of", "repeats_values_of", "cordata_mid")
            if c in names]
    b = pd.read_parquet(DATA, columns=cols)
    for c in cols:
        b[c] = b[c].fillna("").astype(str)
    return b


def chase(samples, pos2, dup):
    """Row of 2.0 per sample id: the sample itself if load() holds it, else the end of its `duplicate_of` chain."""
    out = []
    for s in samples:
        n = 0
        while s and s not in pos2 and n < 10:
            s, n = dup.get(s, ""), n + 1
        out.append(pos2.get(s, -1))
    return np.asarray(out, int)


def features(A, model):
    """The inputs of fm_run.features (arms lgbm_sar and lgbm, material block "mat"): compact = sar.features + the
    metal of a salt ("ion") + conditions + material; full = descriptors and fingerprint (+ "ion") + conditions +
    material. Material = data.design's default material variant (base metal and the composition as numbers), without
    the basis of the composition."""
    if model == "sar":
        X = pd.concat([sar.features(A), design(A, ("ion", "cond", "mat"))], axis=1)
    else:
        X = design(A, ("mol", "cond", "mat"))
    X = X.drop(columns=[c for c in X.columns if "basis" in str(c)])
    return X.set_axis([f"f{i}" for i in range(X.shape[1])], axis=1)


def preconditions(SET):
    """Files a cell needs; fail early with a clear message."""
    need = ["papers_v2_0.csv"] + (["mendeley_rows_all.csv"] if SET == "mendeley" else [])
    for name in need:
        try:
            side_file(name)
        except FileNotFoundError:
            raise SystemExit(f"c_compare.py: {name} of the build is needed next to {DATA} (or in recheck/release/v2_0); "
                             f"without it source rows are linked to fewer papers")


def check_cache(A, models, fill):
    """Full-model cells must find every structure in the molecule cache that c_prepare.py filled; otherwise parallel
    cells would write the shared cache at the same time."""
    if "full" not in models:
        return
    f = CACHE / "molfeat_fp1024.parquet"
    have = set(pd.read_parquet(f, columns=[]).index) if f.exists() else set()
    miss = set(A.isomeric_SMILES.astype(str)) - have
    if miss and not fill:
        raise SystemExit(f"c_compare.py: {len(miss)} structures are not in {f}; run c_prepare.py first (or pass --fill-cache "
                         f"for a single run on the PC). Examples: {sorted(miss)[:3]}")


# --------------------------------------------------------------------------------------------- the sources
def prepare(SET, models, fill_cache=False):
    """Everything that does not depend on the split and the repetition: the merged frame A (rows of 2.0 first, then
    the source frames), its features, the twins, the paper links, and the arm definitions."""
    t0 = time.time()
    preconditions(SET)
    d = load()
    d["set"] = "v2"
    n2 = len(d)
    build = read_build()
    links = repeat_links()
    P = Papers(d, build, links)
    block = d.source_block.astype(str).to_numpy()
    pos2 = dict(zip(d.sample_id.astype(str), range(n2)))
    dup = dict(zip(build.sample_id, build.duplicate_of)) if "duplicate_of" in build else {}
    bdoi = dict(zip(build.sample_id, build.DOI))
    info = {"set": SET, "rows_v2": n2, "papers_v2": int(len(P.names)), "repeat_links": len(links),
            "papers_table": str(side_file("papers_v2_0.csv")), "titles_in_papers_table": len(P.title_doi)}

    # each source frame: rows, source-paper key per row, raw paper keys per row, twins (local row, v2 row),
    # scaffold-propagation group (paper|inhibitor), real (True) or derived from a pair (False), the DOIs of the row
    # as the source or the build gives them (for the independent check)
    frames = []

    def add(t, gkey, cands, twins, sgroup, real, dois):
        frames.append(dict(t=t.reset_index(drop=True), gkey=np.asarray(gkey, dtype=object), cands=cands,
                           twins=twins.astype(int), sgroup=None if sgroup is None else np.asarray(sgroup, dtype=object),
                           real=real, dois=dois))
        return len(frames) - 1

    if SET == "excorr1":
        rel = oldsets.released_excorr1()
        bkey = dict(zip(build.sample_id, rankm.paper_key(build).astype(str)))
        gk = rel.sample_id.map(bkey).fillna("").astype(str).to_numpy()
        direct = np.array([pos2.get(s, -1) for s in rel.sample_id])
        chained = chase(rel.sample_id.map(lambda s: dup.get(s, "")), pos2, dup)        # follows chains
        tw = pd.concat([pd.DataFrame({"src": np.flatnonzero(direct >= 0), "v2": direct[direct >= 0]}),
                        pd.DataFrame({"src": np.flatnonzero(chained >= 0), "v2": chained[chained >= 0]})]).drop_duplicates()
        # paper keys: the build row of the same sample (repaired DOI), and also the DOI and reference as released
        # (690 released rows carry a DOI that the build corrected; both are blocked)
        cands = [[k, x, "ref:" + r] if r else [k, x] for k, x, r in zip(gk, rel.DOI, rel.References)]
        dois = [[bdoi.get(s, ""), x] for s, x in zip(rel.sample_id, rel.DOI)]
        f_src = add(rel, gk, cands, tw, None, True, dois)
        pairs_all = pd.DataFrame({"src": np.flatnonzero(direct >= 0), "v2": direct[direct >= 0]})
        info["released"] = {"usable_rows": len(rel), "with_twin_same_sample": int((direct >= 0).sum()),
                            "twin_through_duplicate_of": int(((chained >= 0) & (direct < 0)).sum())}
    elif SET == "mendeley":
        md = oldsets.mendeley()
        ra = pd.read_csv(side_file("mendeley_rows_all.csv"), usecols=["data_id", "DOI"], dtype=str).fillna("")
        doi = md.data_id.map(dict(zip(ra.data_id, ra.DOI))).fillna("")
        tmatch = md.title.map(lambda s: sorted(P.title_doi.get(norm_title(s), ())))
        cands = [[a] + b for a, b in zip(doi, tmatch)]
        ids = d.mendeley_data_ids.fillna("").astype(str)
        link = pd.DataFrame({"v2": np.repeat(np.arange(n2), ids.str.count(";") + 1),
                             "data_id": ids.str.split(";").explode().str.strip().to_numpy()})
        link = link[link.data_id != ""]
        linked_any = np.zeros(n2, bool)
        linked_any[link.v2.unique()] = True
        link["src"] = link.data_id.map(pd.Series(np.arange(len(md)), index=md.data_id))
        tw = link.dropna(subset=["src"]).astype({"src": int})[["src", "v2"]].drop_duplicates()
        f_src = add(md, "md:" + md.title, cands, tw, md.title + "|" + md.inhibitor, True, [[x] for x in doi])
        pairs_all = tw.drop_duplicates("v2")
        info["mendeley"] = {"usable_rows": len(md), "titles": int(md.title.nunique()),
                            "rows_doi_by_data_id": int((doi != "").sum()),
                            "rows_doi_by_title": int(((doi == "") & (tmatch.map(len) > 0)).sum()),
                            "rows_title_with_several_dois": int((tmatch.map(len) > 1).sum()),
                            "rows_of_2_0_pointed_to": int(linked_any.sum()), "rows_all_file": str(side_file("mendeley_rows_all.csv"))}
    else:
        cd = oldsets.cordata()
        # twins: every build row (in load() or not) that names the measurement in `cordata_mid`, followed to a row
        # of load() through `duplicate_of`; and the recorded match of a measurement to an ExCorr-1 sample, followed alike
        bm = build[build.cordata_mid != ""]
        ex = pd.DataFrame({"sample": np.repeat(bm.sample_id.to_numpy(), bm.cordata_mid.str.count(";") + 1),
                           "mid": bm.cordata_mid.str.split(";").explode().str.strip().to_numpy()})
        ex = ex[ex.mid != ""]
        link = pd.concat([pd.DataFrame({"v2": chase(ex["sample"], pos2, dup), "mid": ex.mid.to_numpy()}),
                          pd.DataFrame({"v2": chase(cd.twin_v1, pos2, dup), "mid": cd.mid.to_numpy()})], ignore_index=True)
        link = link[link.v2 >= 0]
        link["src"] = link.mid.map(pd.Series(np.arange(len(cd)), index=cd.mid))
        tw = link.dropna(subset=["src"]).astype({"src": int})[["src", "v2"]].drop_duplicates()
        gk = np.where(cd.DOI != "", "cd:" + cd.DOI.map(norm_key), "cd:ref:" + cd.References.str.lower())
        cands = [[x, "ref:" + r] if x else ["ref:" + r] for x, r in zip(cd.DOI, cd.References)]
        f_src = add(cd, gk, cands, tw, cd.title + "|" + cd.inhibitor, True, [[x] for x in cd.DOI])
        pairs_all = tw.drop_duplicates("v2")
        info["cordata"] = {"usable_rows": len(cd), "with_doi": int((cd.DOI != "").sum()), "rows_with_twin": int(tw.src.nunique())}

    # pairs_all: one source row per row of 2.0 (the "both" rows; the S4 queries). pu: one row of 2.0 per source
    # measurement (its first twin), so that every paired arm holds each measurement once
    pairs_all = pairs_all.reset_index(drop=True)
    pu = pairs_all.drop_duplicates("src").reset_index(drop=True)
    info["pairs"] = {"rows_of_2_0_with_a_usable_twin": len(pairs_all), "measurements_in_pairs": len(pu)}
    S = frames[f_src]["t"]
    gsrc, sgsrc = frames[f_src]["gkey"], frames[f_src]["sgroup"]
    dsrc = frames[f_src]["dois"]
    derived = {}                      # name -> frame index; rows aligned with `pu`

    def add_derived(name, fr):
        fr = fr.reset_index(drop=True)
        fr["_twin_sample"] = d.sample_id.to_numpy()[pu.v2.to_numpy()]
        derived[name] = add(fr, gsrc[pu.src], [[] for _ in range(len(fr))],
                            pd.DataFrame({"src": np.arange(len(fr)), "v2": pu.v2.to_numpy()}),
                            None if sgsrc is None else sgsrc[pu.src], False, [dsrc[i] for i in pu.src])

    if SET in ("mendeley", "cordata"):
        ms = oldsets.with_structure(S.iloc[pu.src.to_numpy()], d.isomeric_SMILES.to_numpy()[pu.v2.to_numpy()])
        assert len(ms) == len(pu)
        ms["set"] = "src_struct"
        add_derived("our structures", ms)
    if SET == "cordata":
        # correct only the fields CORDATA records, then add the medium
        c = S.iloc[pu.src.to_numpy()].reset_index(drop=True)
        rc = d.iloc[pu.v2.to_numpy()].reset_index(drop=True).copy()
        for col in ("AggressiveComponent", "medium_family", "medium_conc_M"):
            rc[col] = c[col].to_numpy()
        rc["material_composition"] = ""
        rc["material_designation"] = ""
        for col in ("pH", "Temperatue_Celsius", "duration_h"):
            rc[col] = rc[col].where(c[col].notna().to_numpy())
        for col in ("conc_mM", "log_conc_mM", "conc_ppm", "log_conc_ppm"):
            rc[col] = rc[col].where(c.conc_mM.notna().to_numpy())
        rc["log_duration_h"] = np.log10(rc.duration_h.where(rc.duration_h > 0))
        rc["set"] = "cd_recorded"
        rm = rc.copy()
        for col in ("AggressiveComponent", "medium_family", "medium_conc_M"):
            rm[col] = d[col].astype(object).to_numpy()[pu.v2.to_numpy()]
        rm["set"] = "cd_medium"
        add_derived("recorded fields corrected", rc)
        add_derived("+ medium", rm)

    # ---- merged frame
    A = pd.concat([d] + [f["t"] for f in frames], ignore_index=True)
    off = np.cumsum([n2] + [len(f["t"]) for f in frames])[:-1]
    nA = len(A)
    A["scaffold"] = scaffold_key(A, d)      # rows of a source in the merged scaffold groups of 2.0 (compound first)
    # also the merged group of the row's own scaffold (a source drawing of a compound can have
    # another scaffold than the rows of 2.0); a source row is blocked by both
    by_scaf = dict(zip(d.scaffold_smiles.astype(str), d.scaffold))
    A["scaffold_own"] = [by_scaf.get(s, "") if i >= n2 else "" for i, s in enumerate(A.scaffold_smiles.astype(str))]
    for c in CAT_COND + CAT_MAT + [c for c in ("active_metal", "conc_class") if c in A]:
        A[c] = A[c].astype(str).replace({"": "(none)", "nan": "(none)", "<NA>": "(none)", "None": "(none)"}).astype("category")
    for c in NUM_COND + ["y", "IE", "conc_mM", "conc_ppm", "duration_h"]:
        A[c] = pd.to_numeric(A[c], errors="coerce").astype(float)
    y = A.y.to_numpy(float)
    check_cache(A, models, fill_cache)
    XS = {m: features(A, m) for m in models}

    # ---- twins, source-paper groups, links to papers of 2.0 (global row numbers of A)
    gkey = np.full(nA, "", dtype=object)
    sgrp = np.full(nA, "", dtype=object)
    tw, ind_doi = [], [[] for _ in range(nA)]
    real = np.zeros(nA, bool)
    for f, o in zip(frames, off):
        n = len(f["t"])
        gkey[o:o + n] = f["gkey"]
        if f["sgroup"] is not None:
            sgrp[o:o + n] = f["sgroup"]
        tw.append(np.stack([f["twins"].src.to_numpy() + o, f["twins"].v2.to_numpy()], 1))
        real[o:o + n] = f["real"]
        for i, ds in enumerate(f["dois"]):
            ind_doi[o + i] = [norm_key(x) for x in ds if x]
    TW = np.concatenate(tw).astype(int)
    G, gnames = pd.factorize(pd.Series(gkey))
    G = np.where(np.arange(nA) < n2, -1, G)
    edges = set()
    for f, o in zip(frames, off):
        for i, cs in enumerate(f["cands"]):
            for c in cs:
                for p in P.resolve(c):
                    edges.add((G[o + i], p))
    n_edges_keys = len(edges)
    for a_, v in TW:
        edges.add((G[a_], P.pid[v]))
    E = np.array(sorted(edges), dtype=int).reshape(-1, 2)
    linked_g = np.zeros(len(gnames), bool)
    linked_g[E[:, 0]] = True
    # rows of a source paper that links to no paper of 2.0: block by value; and promote value matches to paper links
    # >= 2 rows of an unlinked source group that match rows of one paper of 2.0 by value key make
    # the group a group of that paper, so all its rows are blocked in that paper's fold
    unl = np.flatnonzero(real & (G >= 0) & ~linked_g[np.clip(G, 0, None)])
    VMB = value_matches(A, unl, d)
    promoted = pd.DataFrame(columns=["g", "p", "a"])
    if len(VMB):
        t = pd.DataFrame({"a": VMB[:, 0], "g": G[VMB[:, 0]], "p": P.pid[VMB[:, 1]]})
        cnt = t.groupby(["g", "p"]).a.nunique().reset_index()
        promoted = cnt[cnt.a >= 2]
        if len(promoted):
            E = np.unique(np.vstack([E, promoted[["g", "p"]].to_numpy().astype(int)]), axis=0)
            linked_g[promoted.g.to_numpy()] = True
    # the residual: value matches of rows whose group is still unlinked (ctx["VM"])
    VM = VMB[~linked_g[G[VMB[:, 0]]]] if len(VMB) else VMB
    # random split: source rows without a twin are blocked by value
    twinless = np.flatnonzero(real & ~np.isin(np.arange(nA), TW[:, 0]))
    VT = value_matches(A, twinless, d)
    is_twinless = np.zeros(nA, bool)
    is_twinless[twinless] = True
    # versions of one measurement (twin relation, incl. derived rows): one block per component, applied to every
    # member in every arm
    gr = coo_matrix((np.ones(len(TW)), (TW[:, 0], TW[:, 1])), shape=(nA, nA))
    ncomp, lab = connected_components(gr, directed=False)
    size = np.bincount(lab, minlength=ncomp)
    COMP = np.where(size[lab] > 1, lab, -1)
    sp = np.zeros(n2, bool)
    sp[np.isin(P.pid, E[:, 1])] = True
    S0 = frames[f_src]
    o0, n0 = off[f_src], len(S0["t"])
    srows = np.arange(o0, o0 + n0)
    has_doi = np.array([any(str(c).startswith("10.") for c in cs) for cs in S0["cands"]])
    res_g = pd.Series(G[VM[:, 0]]).value_counts() if len(VM) else pd.Series(dtype=int)
    res_top = (pd.DataFrame({"g": G[VM[:, 0]], "p": P.pid[VM[:, 1]], "a": VM[:, 0]}).groupby(["g", "p"]).a.nunique()
               if len(VM) else pd.Series(dtype=int))
    info["mapping"] = {
        "source_rows": int(n0), "source_papers": int(pd.Series(S0["gkey"]).nunique()),
        "rows_linked_to_a_paper_of_2_0": int(linked_g[G[srows]].sum()),
        "rows_unlinked_paper_known_by_doi": int((~linked_g[G[srows]] & has_doi).sum()),
        "rows_unlinked_identity_unknown": int((~linked_g[G[srows]] & ~has_doi).sum()),
        "groups_linked_by_value_matches": int(promoted.g.nunique()) if len(promoted) else 0,
        "rows_in_groups_linked_by_value_matches": int(np.isin(G[srows], promoted.g.to_numpy()).sum()) if len(promoted) else 0,
        "residual_unlinked_groups_with_value_matches": int(len(res_g)),
        "residual_unlinked_rows_with_value_matches": int(len(np.unique(VM[:, 0]))) if len(VM) else 0,
        "residual_rows_in_those_groups": int(np.isin(G[srows], res_g.index.to_numpy()).sum()) if len(res_g) else 0,
        "residual_max_rows_matching_one_paper": int(res_top.max()) if len(res_top) else 0,
        "papers_of_2_0_linked": int(len(np.unique(E[:, 1]))), "links_from_keys_and_titles": n_edges_keys,
        "rows_of_2_0_in_linked_papers": int(sp.sum()),
        "rows_without_twin": int(is_twinless[srows].sum()),
        "rows_without_twin_with_a_value_match": int(len(np.unique(VT[np.isin(VT[:, 0], srows), 0]))) if len(VT) else 0,
        "rows_in_multi_version_components": int((COMP >= 0).sum())}

    # ---- subsets of the test rows
    both = np.zeros(n2, bool)
    both[pairs_all.v2.to_numpy()] = True
    subsets = {"in_both": both, "in_source_papers": sp}
    if SET == "mendeley":
        subsets["in_linked"] = linked_any

    # ---- arms: name -> rows of A (each row once; the block comes from BL, the same for a row in every arm)
    isv2 = np.arange(nA) < n2
    blk = np.concatenate([block, np.full(nA - n2, "")])
    psrc_all, pv2_all = pairs_all.src.to_numpy() + o0, pairs_all.v2.to_numpy()
    usrc, uv2 = pu.src.to_numpy() + o0, pu.v2.to_numpy()
    drow = {name: np.arange(len(pu)) + off[i] for name, i in derived.items()}
    # S4: the derived row of a measurement for every "both" row of it
    upos = pd.Series(np.arange(len(pu)), index=pu.src.to_numpy())
    dq = {name: rows[upos.loc[pairs_all.src.to_numpy()].to_numpy()] for name, rows in drow.items()}
    ARMS, QUERY, PAIRED = {}, {}, []
    if SET == "excorr1":
        v1a = isv2 & np.isin(blk, ["excorr_v1", "excorr_added"])
        others = pd.unique(P.key[~np.isin(block, ["excorr_v1", "excorr_added"])])
        ARMS["released"] = srows
        ARMS["released: kept"] = usrc
        ARMS["v1"] = np.flatnonzero(isv2 & (blk == "excorr_v1"))
        ARMS["v1+added"] = np.flatnonzero(v1a)
        ARMS["_shares"] = others            # resolved per repetition (seeded)
        ARMS["v2"] = np.flatnonzero(isv2)
        QUERY = {"released": (psrc_all, pv2_all), "released: kept": (psrc_all, pv2_all)}
        PAIRED = ["released: kept", "v1"]
        info["released"]["v1_rows_without_a_usable_released_row"] = int(len(np.setdiff1d(ARMS["v1"], uv2)))
    elif SET == "mendeley":
        same_g = np.zeros(len(gnames), bool)
        mined_p = np.unique(P.pid[block == "mined"])
        same_g[E[np.isin(E[:, 1], mined_p), 0]] = True
        ARMS["mendeley, all papers"] = srows
        ARMS["mendeley, same papers"] = srows[same_g[G[srows]]]
        ARMS["pairs: as published"] = usrc
        ARMS["pairs: our structures"] = drow["our structures"]
        ARMS["pairs: corrected"] = uv2
        ARMS["linked"] = np.flatnonzero(linked_any)
        ARMS["mined"] = np.flatnonzero(isv2 & (blk == "mined"))
        ARMS["v2"] = np.flatnonzero(isv2)
        QUERY = {"mendeley, all papers": (psrc_all, pv2_all), "mendeley, same papers": (psrc_all, pv2_all),
                 "pairs: as published": (psrc_all, pv2_all), "pairs: our structures": (dq["our structures"], pv2_all)}
        PAIRED = ["pairs: as published", "pairs: our structures", "pairs: corrected"]
    else:
        ARMS["cordata, all"] = srows
        ARMS["pairs: as published"] = usrc
        for name in ("our structures", "recorded fields corrected", "+ medium"):
            ARMS[f"pairs: {name}"] = drow[name]
        ARMS["pairs: corrected"] = uv2
        ARMS["v2"] = np.flatnonzero(isv2)
        QUERY = {"cordata, all": (psrc_all, pv2_all), "pairs: as published": (psrc_all, pv2_all),
                 "pairs: our structures": (dq["our structures"], pv2_all)}
        PAIRED = ["pairs: as published", "pairs: our structures", "pairs: recorded fields corrected", "pairs: + medium",
                  "pairs: corrected"]
    # the independent twin table of check(): rebuilt from the columns of A, not from the frames above
    ITW = independent_twins(A, d, n2, build, dup, pos2)
    print(f"{SET}: {n2} rows of ExCorr 2.0, {nA - n2} source rows (derived included), models {list(XS)}; "
          f"mapping {info['mapping']} ({time.time() - t0:.0f} s)", flush=True)
    return dict(SET=SET, d=d, n2=n2, A=A, nA=nA, y=y, XS=XS, G=G, E=E, TW=TW, VM=VM, VMB=VMB, VT=VT, COMP=COMP,
                twinless=is_twinless, linked_g=linked_g, sgrp=sgrp, isv2=isv2, ARMS=ARMS, QUERY=QUERY, PAIRED=PAIRED,
                subsets=subsets, info=info, paper=P.key, pid=P.pid,
                find=linker(links), ind_doi=ind_doi, ITW=ITW, v1a=None if SET != "excorr1" else v1a)


def independent_twins(A, d, n2, build, dup, pos2):
    """(row of A, row of d) for every row of A that holds the measurement of a row of d, from the columns of A alone:
    the same sample id (released ExCorr 1), the Gong data_id in `mendeley_data_ids`, the CORDATA mid in any build row's
    `cordata_mid` or its `twin_v1`, the `_twin_sample` of a derived row; every sample id followed through
    `duplicate_of` to its end."""
    out = []
    src = np.arange(n2, len(A))
    sid = A.sample_id.astype(str).to_numpy()
    s = pd.Series(sid[src], index=src)
    if "_twin_sample" in A:
        ts = A._twin_sample.fillna("").astype(str).to_numpy()[src]
        s = s.where(ts == "", pd.Series(ts, index=src))
    v = chase(s.to_numpy(), pos2, dup)
    out.append(np.stack([src[v >= 0], v[v >= 0]], 1))
    if "data_id" in A:
        ids = d.mendeley_data_ids.fillna("").astype(str)
        m = {}
        for i, x in enumerate(ids):
            for k in x.split(";"):
                if k.strip():
                    m.setdefault(k.strip(), []).append(i)
        di = A.data_id.fillna("").astype(str).to_numpy()
        out += [np.array([[a, j] for a in src if di[a] in m for j in m[di[a]]], int).reshape(-1, 2)]
    if "mid" in A:
        bm = build[build.cordata_mid != ""]
        m = {}
        for smp, x in zip(bm.sample_id, bm.cordata_mid):
            j = chase([smp], pos2, dup)[0]
            if j >= 0:
                for k in x.split(";"):
                    if k.strip():
                        m.setdefault(k.strip(), set()).add(j)
        mi = A.mid.fillna("").astype(str).to_numpy()
        t1 = A.twin_v1.fillna("").astype(str).to_numpy() if "twin_v1" in A else np.full(len(A), "")
        rows = []
        for a in src:
            for j in m.get(mi[a], ()):
                rows.append((a, j))
            if t1[a]:
                j = chase([t1[a]], pos2, dup)[0]
                if j >= 0:
                    rows.append((a, j))
        out.append(np.array(rows, int).reshape(-1, 2))
    return np.unique(np.vstack(out), axis=0)


def blocked(ctx, split, folds):
    """BL[i, j]: row i of A may not be trained on when fold j is held out."""
    A, n2, nA = ctx["A"], ctx["n2"], ctx["nA"]
    BL = np.zeros((nA, K), bool)
    BL[np.arange(n2), folds] = True
    TW = ctx["TW"]
    BL[TW[:, 0], folds[TW[:, 1]]] = True
    if split == "scaffold":
        fos = dict(zip(ctx["d"].scaffold, folds))
        for col in ("scaffold", "scaffold_own"):           # compound group and own scaffold group (W8)
            own = pd.Series(A[col][n2:].to_numpy()).map(fos).fillna(-1).astype(int).to_numpy()
            r = np.flatnonzero(own >= 0) + n2
            BL[r, own[own >= 0]] = True
        # twin folds of all rows of the same paper and inhibitor name
        sg = ctx["sgrp"]
        has = np.flatnonzero(sg != "")
        if len(has):
            twb = np.zeros((nA, K), bool)
            twb[TW[:, 0], folds[TW[:, 1]]] = True
            g, _ = pd.factorize(pd.Series(sg[has]))
            gt = np.zeros((g.max() + 1, K), bool)
            np.logical_or.at(gt, g, twb[has])
            BL[has] |= gt[g]
    elif split == "random":
        VT = ctx["VT"]
        if len(VT):
            BL[VT[:, 0], folds[VT[:, 1]]] = True
    else:
        # papers of 2.0 a source paper stands for (keys, titles, twins, repeated values, value matches), and the
        # value matches of rows of still unlinked groups
        fop = np.zeros(ctx["pid"].max() + 1, int)
        fop[ctx["pid"]] = folds
        E, G = ctx["E"], ctx["G"]
        bg = np.zeros((G.max() + 1, K), bool)
        bg[E[:, 0], fop[E[:, 1]]] = True
        r = np.flatnonzero(G >= 0)
        BL[r] |= bg[G[r]]
        VMB = ctx["VMB"]
        if len(VMB):
            BL[VMB[:, 0], folds[VMB[:, 1]]] = True
    # one block per measurement: the union over its versions, for every version (W2)
    C = ctx["COMP"]
    m = np.flatnonzero(C >= 0)
    cb = np.zeros((C.max() + 1, K), bool)
    np.logical_or.at(cb, C[m], BL[m])
    BL[m] |= cb[C[m]]
    return BL


def arm_rows(ctx, rep, BL):
    """name -> (training rows of A, their block matrix) for this repetition."""
    out = {}
    for name, idx in ctx["ARMS"].items():
        if name == "_shares":
            others = idx
            share = pd.Series(np.arange(len(others)) / len(others), index=np.random.default_rng(rep).permutation(others))
            ps = np.full(ctx["nA"], np.nan)
            ps[:ctx["n2"]] = pd.Series(ctx["paper"]).map(share).to_numpy(float)
            for s in SHARES:
                i = np.flatnonzero(ctx["v1a"] | (ps < s))
                out[f"+{int(round(100 * s))} %"] = (i, BL[i])
            continue
        assert len(np.unique(idx)) == len(idx), name
        out[name] = (idx, BL[idx])
    if "v2" in out:                           # keep the order of the docstring: shares before v2
        out["v2"] = out.pop("v2")
    # the paired arms train on the same number of rows in every fold (W3)
    if ctx["PAIRED"]:
        n = {a: (~out[a][1]).sum(0) for a in ctx["PAIRED"]}
        ref = n[ctx["PAIRED"][0]]
        if ctx["SET"] != "excorr1":
            assert all((v == ref).all() for v in n.values()), {a: v.tolist() for a, v in n.items()}
    return out


def check(ctx, split, folds, arms, only=None):
    """Leakage check, independent of the block matrix and of the tables that build it. For every
    arm and test fold j the training rows hold
        no row of 2.0 of fold j;
        no row that holds the measurement of a row of fold j, by the independent twin table (independent_twins());
        scaffold split: no row with the compound (compound_key) of a test row, and no row whose own Bemis-Murcko
            scaffold (scaffold_smiles) is that of a test row;
        paper split: no row with a DOI (as the source or the build gives it; Gong: through mendeley_rows_all.csv) of
            a test paper or of a paper that prints the same values as a test paper (repeat_links()).
    Counted, not asserted: training rows whose value key equals a test row's; and the W1 residual: training source
    rows of a group that links to no paper of 2.0 and whose value key equals a test row's (paper split)."""
    A, n2, d = ctx["A"], ctx["n2"], ctx["d"]
    ITW = ctx["ITW"]
    find = ctx["find"]
    vk = value_key(A, A.IE.to_numpy(float))
    comp = A.compound.astype(str).to_numpy()
    scs = A.scaffold_smiles.astype(str).to_numpy()
    rd = [(i, find(x)) for i, ds in enumerate(ctx["ind_doi"]) for x in ds]
    rd = pd.DataFrame(rd, columns=["i", "root"]) if rd else pd.DataFrame(columns=["i", "root"])
    groots = np.array([find(norm_key(k)) for k in ctx["paper"]])
    G, lg = ctx["G"], ctx["linked_g"]
    unlinked = (G >= 0) & ~lg[np.clip(G, 0, None)]
    out = []
    for j in sorted(set(int(f) for f in folds)):
        if only is not None and j not in only:
            continue
        te = folds == j
        twin_te = np.zeros(len(A), bool)
        twin_te[ITW[te[ITW[:, 1]], 0]] = True
        same_value = pd.Series(vk).isin(set(vk[:n2][te]) - {None}).to_numpy() & pd.notna(vk)
        bad = np.zeros(len(A), bool)
        if split == "scaffold":
            bad = np.isin(comp, np.unique(comp[:n2][te])) | np.isin(scs, np.unique(scs[:n2][te]))
        elif split == "paper":
            bad[rd.i[rd.root.isin(set(groots[te]))].to_numpy(int)] = True
        for a, (idx, bl) in arms.items():
            tr = idx[~bl[:, j]]
            assert not te[tr[tr < n2]].any(), (a, j, "row of the test fold")
            assert not twin_te[tr].any(), (a, j, "twin of a test row", int(twin_te[tr].sum()))
            assert not bad[tr].any(), (a, j, f"{split}: row of a test compound / scaffold / paper", int(bad[tr].sum()))
            out.append({"arm": a, "fold": j, "train_rows": len(tr),
                        "train_rows_value_equal_to_a_test_row": int(same_value[tr].sum()),
                        "w1_residual": int((same_value & unlinked)[tr].sum()) if split == "paper" else 0})
    return pd.DataFrame(out)


def run(ctx, split, rep, models, quick=False, only_folds=None, force=False, do_check=True):
    SET, d, n2, A, y = ctx["SET"], ctx["d"], ctx["n2"], ctx["A"], ctx["y"]
    OUT.mkdir(parents=True, exist_ok=True)
    NEWCOMP = "--newcomp" in sys.argv          # also every row of a test compound left out of training
    if NEWCOMP and split != "steeltest":
        raise SystemExit("--newcomp only with --split steeltest")
    tag = split + ("-newcomp" if NEWCOMP else "")
    todo = [m for m in models if force or not (OUT / f"{SET}__{tag}__{m}__rep{rep}.parquet").exists()]
    if not todo:
        print(f"{SET} {split} rep {rep}: files exist, nothing to do")
        return
    t0 = time.time()
    if split == "steeltest":
        import split as tsplit
        folds = np.where(tsplit.masks(d)["blocked"], 0, 1).astype(int)
        only_folds = [0]
    else:
        if not CV_SPLITS_ALLOWED:
            raise SystemExit(f"c_compare.py --split {split}: the cross-validation splits hold the steel test papers; under "
                             f"the design of the paper only --split steeltest is run")
        groups = {"paper": d.paper_group.astype(str).to_numpy(), "scaffold": d.scaffold.to_numpy(), "random": d.sample_id.to_numpy()}[split]
        folds = np.asarray(group_folds(pd.Series(groups), K, rep)).astype(int)
    rule = "paper" if split == "steeltest" else split
    BL = blocked(ctx, rule, folds)
    if NEWCOMP:     # every row of A (ExCorr 2.0, source and derived rows) with a test compound (key or skeleton)
        import split as tsplit
        tcr = tsplit.test_compound_rows(A.compound, A.inchikey_skeleton, d, tsplit.masks(d))
        BL[tcr, 0] = True
        # every version of a measurement shares the block (as in blocked(), W2): a Gong row drawn as another structure
        # than its twin in 2.0 is blocked when either version holds a test compound, so the paired arms stay paired
        C = ctx["COMP"]
        mm = np.flatnonzero(C >= 0)
        cb = np.zeros(C.max() + 1, bool)
        np.logical_or.at(cb, C[mm], BL[mm, 0])
        BL[mm, 0] |= cb[C[mm]]
        print(f"  --newcomp: {int(tcr.sum())} rows of the merged frame hold a test compound and are not trained on", flush=True)
    arms = arm_rows(ctx, rep, BL)
    if NEWCOMP:
        for a_, (idx, bl) in arms.items():
            assert not tcr[idx[~bl[:, 0]]].any(), (a_, "a training row with a test compound")
    chk = None
    if do_check:                                  # seconds; stops the run on any leak
        chk = check(ctx, rule, folds, arms, only=only_folds)
        print(f"  leakage check passed ({split}, rep {rep}); training rows whose value key equals a test row's, "
              f"fold 0: " + ", ".join(f"{r.arm} {r.train_rows_value_equal_to_a_test_row}" for r in chk[chk.fold == 0].itertuples())
              + f"; W1 residual (unlinked source rows with a test value) max per arm and fold {int(chk.w1_residual.max())}",
              flush=True)
    params = dict(LGBM, random_state=rep)
    if quick:
        params.update(n_estimators=50, learning_rate=0.2)
    fl = range(K) if only_folds is None else only_folds
    sizes = []
    for m in todo:
        X = ctx["XS"][m]
        P = {f"{m}|{a}": np.full(n2, np.nan, dtype=np.float32) for a in arms}
        P.update({f"{m}|{a}{SRC}": np.full(n2, np.nan, dtype=np.float32) for a in ctx["QUERY"]})
        for j in fl:
            te = np.flatnonzero(folds == j)
            for a, (idx, bl) in arms.items():
                tr = idx[~bl[:, j]]
                model = lgb.LGBMRegressor(**params).fit(X.iloc[tr], y[tr])
                P[f"{m}|{a}"][te] = model.predict(X.iloc[te])          # no clipping (IP target)
                if a in ctx["QUERY"]:
                    q, v = ctx["QUERY"][a]
                    k = folds[v] == j
                    if k.any():
                        P[f"{m}|{a}{SRC}"][v[k]] = model.predict(X.iloc[q[k]])
                if m == todo[0]:
                    sizes.append({"arm": a, "fold": j, "train_rows": int(len(tr)),
                                  "train_compounds": int(A.compound.iloc[tr].nunique()),
                                  "train_papers_of_2_0": int(len(np.unique(ctx["pid"][tr[tr < n2]])))})
            print(f"  {SET} {split} rep {rep} {m}: fold {j} done ({time.time() - t0:.0f} s)", flush=True)
        res = pd.DataFrame({"sample_id": d.sample_id.to_numpy(), "fold": folds, **P, **ctx["subsets"]})
        res.to_parquet(OUT / f"{SET}__{tag}__{m}__rep{rep}.parquet", index=False)
        meta = {**ctx["info"], "split": split, "rep": rep, "model": m, "quick": quick, "folds_run": list(fl), "training": sizes,
                "check": None if chk is None else chk.to_dict("records")}
        (OUT / f"{SET}__{tag}__{m}__rep{rep}.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
        yy = d.y.to_numpy()
        for k, p in P.items():
            for sub in ("in_both", "all"):
                s = (ctx["subsets"][sub] if sub != "all" else np.ones(n2, bool)) & ~np.isnan(p)
                if s.sum() > 2:
                    r2 = 1 - ((yy[s] - p[s]) ** 2).sum() / ((yy[s] - yy[s].mean()) ** 2).sum()
                    print(f"    {k:52s} R2 on {sub:7s} ({s.sum():6d} rows) {r2:.3f}")


if __name__ == "__main__":
    SET = arg("--set", "excorr1")
    assert SET in ("excorr1", "mendeley", "cordata"), SET
    split = arg("--split", "paper")
    splits = list(SPLITS) if split == "all" else split.split(",")
    assert all(s in SPLITS for s in splits), split
    if "--reps" in sys.argv:
        lo, hi = (int(x) for x in arg("--reps", "0-9").split("-"))
        reps = range(lo, hi + 1)
    else:
        reps = [int(arg("--rep", 0))]
    models = arg("--models", "sar,full").split(",")
    folds_arg = arg("--folds", None)
    only = [int(x) for x in folds_arg.split(",")] if folds_arg else None
    ctx = prepare(SET, models, fill_cache="--fill-cache" in sys.argv)
    for sp in splits:
        for rep in reps:
            run(ctx, sp, rep, models, quick="--quick" in sys.argv, only_folds=only, force="--force" in sys.argv)

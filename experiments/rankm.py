"""Scores of the order inside a paper, next to R2 on rows.

    paper_key(d)    DOI, else the reference string, else one group per source block. A DOI without a "/" (the
                    prefix "10.1016" that ExCorr 1 holds for about 20 papers whose DOI was cut off) is no DOI: such
                    rows fall back to their reference string
    cell_key(d)     number of the cell of identical conditions per row (-1: no concentration): one paper, alloy
                    (the printed Alloy string, plus alloy_group, or alloy_family in older builds),
                    medium and its strength, method, temperature and concentration as reported
    rank_scores(y, p, paper, cell, compound)
                    rho_paper   Spearman inside a paper, papers with >= 5 rows, weighted by rows
                    rho_cell    Spearman of compounds inside a cell with >= 3 compounds, weighted by compounds
                    acc_cell    share of compound pairs (>= 5 points of IE apart) of a cell ordered right, weighted
                                by compounds

The ">= 5 points of IE" rule of acc_cell and pair_scores belongs to the IE scale. Since the target is
IP (data.TARGET), rank_scores / pair_scores must be given y on the IE scale or are not to be used; the scorer of the
standard is score.CellScorer (row pairs of different compounds, no minimum difference). Callers that still pass d.y
(fam.Scorer) are guarded as not converted.

Is the order inside a cell more than "the bigger molecule is the
better inhibitor"?

    size_inputs(d)  heavy atoms, molar mass and logP of the parent structure per row (RDKit, as data.mol_features);
                    used as the "prediction" of a trivial ranking (bigger, heavier, more lipophilic = better)
    pair_scores(y, p, paper, cell, compound, size, max_size_diff=2)
                    the pairs of rank_scores (same cells, same >= 5-point rule) and on top:
                    acc_cell_similar   acc_cell on the pairs whose heavy-atom counts differ by at most
                                       max_size_diff (weighted by compounds per cell, as acc_cell)
                    pairs_similar      number of these pairs
                    acc_pairs          share of all pairs ordered right, pairs pooled (no cell weighting)
                    acc_size_disagree  among the pairs where the order by p and the order by size differ (neither
                                       tied), the share in which p is right: 0.5 = p adds nothing to size in these
                                       pairs; pairs_size_disagree = their number
"""
import numpy as np
import pandas as pd
from scipy.stats import rankdata


def paper_key(d):
    ref = d.References.fillna("").astype(str)
    doi = d.DOI.fillna("").astype(str)
    doi = doi.where(doi.str.contains("/", regex=False), "")
    return doi.where(doi != "", ("ref:" + ref).where(ref != "", "noref:" + d.source_block.astype(str)))


def cell_key(d, paper=None):
    paper = paper_key(d) if paper is None else paper
    conc = (d.conc_value.astype(str) + " " + d.conc_unit.astype(str)).where(d.conc_value.astype(str) != "")
    conc = conc.fillna(("mM " + d.conc_mM.map("{:.3g}".format)).where(d.conc_mM.notna()))
    conc = conc.fillna(("ppm " + d.conc_ppm.map("{:.3g}".format)).where(d.conc_ppm.notna()))
    cell = d.assign(P=paper, T=d.Temperatue_Celsius.round(0), M=d.medium_conc_M.round(4), ck=conc).groupby(
        ["P", "Alloy", *[c for c in ("alloy_group", "alloy_family") if c in d.columns][:1], "AggressiveComponent", "M", "Method", "T", "ck"],
        dropna=False, observed=True,
        sort=False).ngroup().to_numpy()
    return np.where(conc.notna().to_numpy(), cell, -1)


def spearman(a, b):
    ra, rb = rankdata(a), rankdata(b)
    sa, sb = ra.std(), rb.std()
    return float(((ra - ra.mean()) * (rb - rb.mean())).mean() / (sa * sb)) if sa > 0 and sb > 0 else np.nan


def rank_scores(y, p, paper, cell, compound):
    y, p = np.asarray(y, float), np.asarray(p, float)
    t = pd.DataFrame({"paper": np.asarray(paper), "cell": np.asarray(cell), "c": np.asarray(compound), "y": y, "p": p})
    num = den = 0.0
    for _, g in t.groupby("paper", sort=False):
        if len(g) >= 5 and g.y.std() > 0:
            r = spearman(g.y.to_numpy(), g.p.to_numpy())
            num, den = num + len(g) * (0.0 if np.isnan(r) else r), den + len(g)
    out = {"rho_paper": num / den if den else np.nan}
    t = t[t.cell >= 0].groupby(["cell", "c"], sort=False)[["y", "p"]].mean().reset_index()
    t = t[t.groupby("cell").c.transform("size") >= 3]
    num = den = acc = accw = 0.0
    for _, g in t.groupby("cell", sort=False):
        yy, pp = g.y.to_numpy(), g.p.to_numpy()
        if yy.std() > 0:
            r = spearman(yy, pp)
            num, den = num + len(g) * (0.0 if np.isnan(r) else r), den + len(g)
        dy, dp = yy[:, None] - yy[None, :], pp[:, None] - pp[None, :]
        m = np.triu(np.abs(dy) >= 5, 1)
        if m.any():
            a = ((np.sign(dy[m]) == np.sign(dp[m])).sum() + 0.5 * (dp[m] == 0).sum()) / m.sum()
            acc, accw = acc + len(g) * a, accw + len(g)
    out.update({"rho_cell": num / den if den else np.nan, "acc_cell": acc / accw if accw else np.nan, "cells": int(t.cell.nunique())})
    return out


def size_inputs(d):
    """Heavy atoms, molar mass and logP of the parent structure (largest fragment) of each row of d, from the
    cached molecule features of data.py (same numbers as the model inputs d_HeavyAtomCount, d_MolWt, d_MolLogP)."""
    import data
    mf = data.mol_features(sorted(d.isomeric_SMILES.unique()))
    mf = mf.loc[d.isomeric_SMILES]
    return {"heavy atoms": mf.d_HeavyAtomCount.to_numpy(float), "molar mass": mf.d_MolWt.to_numpy(float),
            "logP": mf.d_MolLogP.to_numpy(float)}


def pair_scores(y, p, paper, cell, compound, size, max_size_diff=2):
    """Scores on the compound pairs of the cells of rank_scores (see the module docstring). size: heavy atoms per
    row (the per-compound mean inside a cell is used, as for y and p)."""
    t = pd.DataFrame({"cell": np.asarray(cell), "c": np.asarray(compound), "y": np.asarray(y, float),
                      "p": np.asarray(p, float), "s": np.asarray(size, float)})
    t = t[t.cell >= 0].groupby(["cell", "c"], sort=False)[["y", "p", "s"]].mean().reset_index()
    t = t[t.groupby("cell").c.transform("size") >= 3]
    acc_s = accw_s = 0.0
    n_sim = right_all = n_all = right_dis = n_dis = 0.0
    for _, g in t.groupby("cell", sort=False):
        yy, pp, ss = g.y.to_numpy(), g.p.to_numpy(), g.s.to_numpy()
        dy, dp, ds = yy[:, None] - yy[None, :], pp[:, None] - pp[None, :], ss[:, None] - ss[None, :]
        m = np.triu(np.abs(dy) >= 5, 1)
        if not m.any():
            continue
        ok = (np.sign(dy) == np.sign(dp)) + 0.5 * (dp == 0)
        right_all, n_all = right_all + ok[m].sum(), n_all + m.sum()
        ms = m & (np.abs(ds) <= max_size_diff)
        if ms.any():
            acc_s, accw_s, n_sim = acc_s + len(g) * ok[ms].mean(), accw_s + len(g), n_sim + ms.sum()
        md = m & (dp != 0) & (ds != 0) & (np.sign(dp) != np.sign(ds))
        right_dis, n_dis = right_dis + (np.sign(dy) == np.sign(dp))[md].sum(), n_dis + md.sum()
    return {"acc_cell_similar": acc_s / accw_s if accw_s else np.nan, "pairs_similar": int(n_sim),
            "acc_pairs": right_all / n_all if n_all else np.nan, "pairs": int(n_all),
            "acc_size_disagree": right_dis / n_dis if n_dis else np.nan, "pairs_size_disagree": int(n_dis)}

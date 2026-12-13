"""Shared pieces of the molecule-representation pilot (scorer, rows, folds, descriptions).

Scorer: paper hold-out (5 folds by paper_group, models.group_folds, seed = repetition), out-of-fold
predictions of all rows, scored inside cells of identical conditions (rankm.cell_key != -1, cell with >= 2 different
compounds). Per family group (steel; copper; Al = al_unalloyed + al_2x7x + al_other; Mg; rest = stainless + cu_alloys +
zinc):
    r2c    1 - SSE / SST with the cell mean taken off values and predictions, pooled over the group's cells
    pairs  share of compound pairs of a cell in the right order (score.pair_acc: pairs of rows of different
           compounds with different values; a tie in the prediction counts 0.5), pooled over the group's cells
and r2p: R2 inside papers (paper mean off both sides, score.centred_r2 with the paper key) over the rows of the nine
families of fam.AGG.
Cells are nested in papers, so every score is a ratio of sums over papers; the paired bootstrap over papers
(2,000 draws) reweights these per-paper sums.
"""
import numpy as np
import pandas as pd

import fam
import rankm
from data import CACHE

GROUPS = {"steel": ["steel"], "copper": ["copper"], "Al": ["al_unalloyed", "al_2x7x", "al_other"], "Mg": ["mg"],
          "rest": ["stainless", "cu_alloys", "zinc"]}
FM = CACHE / "fm_pred"
OUT = CACHE / "m_m2"


# pair_acc / centred_r2: the one implementation is in score.py
from score import centred_r2, pair_acc  # noqa: E402,F401


# ------------------------------------------------------------------ the scored rows
import data as _data  # noqa: E402
IP_CAP = _data.IP_CAP                         # IP of IE = data.IE_CAP; one constant


def ip_target(d):
    """Inhibition power: IP = -log10(1 - IE/100), IE capped at data.IE_CAP from
    above only, accelerators (IE < 0) kept: negative IP. This is data.ip_of(d.IE) = d.y."""
    return _data.ip_of(d.IE.to_numpy(float))


def steel21_papers(test_only=False):
    """The 21 qualifying steel papers: results/fs_steel_papers.csv (steel papers with >= 30 values, a cell of
    >= 5 compounds and SD of the values inside their cells >= 10 IE points)."""
    from data import RESULTS
    t = pd.read_csv(RESULTS / "fs_steel_papers.csv")
    if test_only:          # the test papers are the rows with test == True
        t = t[t.test.astype(str).str.lower() == "true"]
    # otherwise all 21 qualifying papers (a superset of the test papers)
    return set(t.paper.astype(str))


def split_test(d, test_only=False):
    """(mask of the rows kept for the selection, mask of the rows of the 21 test papers). Every row of the paper groups
    (d.paper_group) of any row of the test papers is removed from the selection data."""
    paper = rankm.paper_key(d).astype(str).to_numpy()
    is_test_paper = np.isin(paper, list(steel21_papers(test_only)))
    groups = set(d.paper_group.astype(str).to_numpy()[is_test_paper])
    keep = ~np.isin(d.paper_group.astype(str).to_numpy(), list(groups))
    return keep, is_test_paper


class Scorer:
    def __init__(self, d, target="ie", score_mask=None):
        """score_mask: rows that may enter the scores (None: all). Validation tables leave out the rows of the paper
        groups of the test papers."""
        self.d = d
        self.target = target
        if target == "ie":      # d.y is IP; there is no IE target
            raise SystemExit("m_common.Scorer: target 'ie' is not supported (d.y is the inhibition power IP)")
        self.y = ip_target(d)
        self.paper = rankm.paper_key(d).astype(str).to_numpy()
        self.fam = fam.family_of(d)
        cell = np.asarray(rankm.cell_key(d))
        comp = d.compound.astype(str).to_numpy()
        t = pd.DataFrame({"cell": cell, "c": comp})
        nc = t[t.cell != -1].groupby("cell").c.nunique()
        self.inc = (cell != -1) & (t.cell.map(nc).fillna(0).to_numpy() >= 2)
        sm = np.ones(len(d), bool) if score_mask is None else np.asarray(score_mask, bool)
        self.inc &= sm                 # cells lie inside papers, so whole cells leave
        self.cell, self.comp = cell, comp
        self.agg = np.isin(self.fam, fam.AGG) & sm
        grp = np.full(len(d), "", dtype=object)
        for g, members in GROUPS.items():
            grp[np.isin(self.fam, members)] = g
        self.grp = grp
        # per-cell structures for fast pair counting: rows of scored cells sorted by cell
        idx = np.flatnonzero(self.inc)
        self.sc_idx = idx[np.argsort(cell[idx], kind="stable")]
        ce = cell[self.sc_idx]
        self.sc_bounds = np.flatnonzero(np.r_[True, ce[1:] != ce[:-1], True])
        # pairs: for each cell, index pairs (i, j) with different compounds and y_i > y_j (global row indices)
        I, J = [], []
        for a, b in zip(self.sc_bounds[:-1], self.sc_bounds[1:]):
            r = self.sc_idx[a:b]
            yy, cc = self.y[r], comp[r]
            ok = (cc[:, None] != cc[None, :]) & (yy[:, None] - yy[None, :] > 0)
            ii, jj = np.nonzero(ok)
            I.append(r[ii]); J.append(r[jj])
        self.pI, self.pJ = np.concatenate(I), np.concatenate(J)
        self.pid, self.papers = pd.factorize(self.paper)
        self.npap = len(self.papers)
        s21 = steel21_papers(test_only=True)        # the 10 test papers (m21: name kept from the 21-paper set)
        self.m21 = np.isin(np.asarray(self.papers, dtype=str), list(s21)).astype(float)
        if score_mask is not None:            # selection tables: no test-paper scores at all
            self.m21[:] = 0.0

    def summary(self):
        return {"rows_in_cells": int(self.inc.sum()), "cells": int(len(np.unique(self.cell[self.inc]))),
                "papers": int(len(np.unique(self.paper[self.inc]))), "pairs": int(len(self.pI))}

    def per_paper(self, p):
        """Per paper and group: SSE and SST inside cells, pairs right and total; and SSE / SST inside papers over the
        nine families. Returns dict of arrays (npap,) keyed (group, stat) plus ('papers', stat)."""
        y, inc = self.y, self.inc
        cm_y = pd.Series(y[inc]).groupby(self.cell[inc]).transform("mean").to_numpy()
        cm_p = pd.Series(p[inc]).groupby(self.cell[inc]).transform("mean").to_numpy()
        e = ((y[inc] - cm_y) - (p[inc] - cm_p)) ** 2
        s = (y[inc] - cm_y) ** 2
        pid_c, grp_c = self.pid[inc], self.grp[inc]
        dp = p[self.pI] - p[self.pJ]
        right = (dp > 0) + 0.5 * (dp == 0)
        pid_p, grp_p = self.pid[self.pI], self.grp[self.pI]
        out = {}
        for g in GROUPS:
            m = grp_c == g
            out[(g, "sse")] = np.bincount(pid_c[m], e[m], self.npap)
            out[(g, "sst")] = np.bincount(pid_c[m], s[m], self.npap)
            m = grp_p == g
            out[(g, "right")] = np.bincount(pid_p[m], right[m], self.npap)
            out[(g, "n")] = np.bincount(pid_p[m], minlength=self.npap).astype(float)
        # inside papers over the nine families (papers with >= 2 rows there; centred_r2 semantics)
        a = self.agg
        key = self.paper[a]
        n = pd.Series(key).map(pd.Series(key).value_counts()).to_numpy()
        big = n >= 2
        ya, pa, pida = y[a][big], p[a][big], self.pid[a][big]
        ym = ya - pd.Series(ya).groupby(pida).transform("mean").to_numpy()
        pm = pa - pd.Series(pa).groupby(pida).transform("mean").to_numpy()
        out[("papers", "sse")] = np.bincount(pida, (ym - pm) ** 2, self.npap)
        out[("papers", "sst")] = np.bincount(pida, ym ** 2, self.npap)
        return out

    def metrics(self, pp, w=None):
        f = (lambda v: v.sum()) if w is None else (lambda v: v @ w)
        r = {}
        for g in GROUPS:
            r[f"r2c_{g}"] = 1 - f(pp[(g, "sse")]) / f(pp[(g, "sst")])
            r[f"pairs_{g}"] = f(pp[(g, "right")]) / f(pp[(g, "n")])
            if g == "steel" and self.m21.any():       # the fixed steel test set (21 papers), same out-of-fold predictions
                m = self.m21
                r["r2c_steel21"] = 1 - f(pp[(g, "sse")] * m) / f(pp[(g, "sst")] * m)
                r["pairs_steel21"] = f(pp[(g, "right")] * m) / f(pp[(g, "n")] * m)
        r["r2p"] = 1 - f(pp[("papers", "sse")]) / f(pp[("papers", "sst")])
        return r

    def score(self, p):
        return self.metrics(self.per_paper(np.asarray(p, float)))


def boot_weights(n, B=2000, seed=0):
    rng = np.random.default_rng(seed)
    return rng.multinomial(n, np.full(n, 1.0 / n), size=B).T.astype(float)     # (npap, B)


def compare(S, preds, ref, W, groups=None):
    """preds, ref: rep -> prediction (common reps used). Mean difference and 95 % paired-bootstrap interval over
    papers for r2c and pairs of the groups (steel21: the fixed steel set; its bootstrap draws the 21 papers only)."""
    groups = groups or (("steel", "steel21", "copper") if S.m21.any() else ("steel", "copper", "Al", "Mg", "rest"))
    reps = sorted(set(preds) & set(ref))
    PA = [S.per_paper(preds[r]) for r in reps]
    PR = [S.per_paper(ref[r]) for r in reps]
    out = {"d_reps": len(reps)}
    n21 = int(S.m21.sum())
    W21 = boot_weights(n21, W.shape[1], seed=1) if n21 else None
    sel21 = np.flatnonzero(S.m21)
    for g in groups:
        gg = "steel" if g == "steel21" else g
        for m, (a, b) in {"r2c": ("sse", "sst"), "pairs": ("right", "n")}.items():
            def val(P, w):
                if g == "steel21":
                    w = w[:n21] if w.ndim == 1 else W21
                    v = [(P_[(gg, a)][sel21] @ w) / (P_[(gg, b)][sel21] @ w) for P_ in P]
                else:
                    v = [(P_[(gg, a)] @ w) / (P_[(gg, b)] @ w) for P_ in P]
                return np.mean(v, axis=0)
            one = np.ones(S.npap)
            if m == "r2c":
                d0 = (1 - val(PA, one)) - (1 - val(PR, one))
                db = (1 - val(PA, W)) - (1 - val(PR, W))
            else:
                d0 = val(PA, one) - val(PR, one)
                db = val(PA, W) - val(PR, W)
            lo, hi = np.percentile(db, [2.5, 97.5])
            out[f"d_{m}_{g}"], out[f"d_{m}_{g}_lo"], out[f"d_{m}_{g}_hi"] = float(d0), float(lo), float(hi)
    return out


def load_cached(d, arm, reps):
    """rep -> prediction aligned with d, from cache/fm_pred/study__<arm>__rep<R>.parquet (missing reps skipped)."""
    out = {}
    for r in reps:
        f = FM / f"study__{arm}__rep{r}.parquet"
        if f.exists():
            t = pd.read_parquet(f, columns=["sample_id", "pred"]).set_index("sample_id").pred
            p = t.reindex(d.sample_id).to_numpy()
            if np.isnan(p).any():
                print(f"{f.name}: {int(np.isnan(p).sum())} rows without prediction, skipped")
                continue
            out[r] = p
    return out


def summarise(S, preds, label, W=None, ref=None):
    rows = [S.score(preds[r]) for r in sorted(preds)]
    t = pd.DataFrame(rows)
    out = {"arm": label, "reps": len(rows)}
    for c in t.columns:
        out[c] = t[c].mean()
        out[c + "_sd"] = t[c].std(ddof=1) if len(rows) > 1 else np.nan
    if ref is not None and W is not None:
        out.update(compare(S, preds, ref, W))
    return out

"""Analysis families of the alloys and the scores per family.

    family_of(d)      the analysis family of every row (FAMILIES; from BaseMaterial and alloy_family)
    check_counts(d)   rows and papers per family against the expected table (EXPECTED); stops if they differ
    Scorer(d, mask)   per-family scores of predictions on the rows of `mask`, with a paired percentile bootstrap over
                      the test papers drawn inside each family
    nb_interval(x)    the corrected resampled t interval of a mean difference over repetitions (models.summarise)

Scores per family g (rows of the family in the test set; every row is a test row once):
    r2          1 - SSE_g / SST_g, SST_g around the mean of the family's own test values
    mae, rmse   in percentage points of IE
    r2_between  R2 of the paper means: per paper (inside the family) the mean truth against the mean prediction,
                weighted by rows, SST around the family mean (as s6_paper_variants.paper_scores, r2_between)
    r2_within   R2 inside papers: truth and prediction both centred per paper (inside the family)
    rho_paper   Spearman inside a paper, papers with >= 5 rows (inside the family), weighted by rows (rankm)
    rho_cell    Spearman of the compound means inside a cell of identical conditions (rankm.cell_key) with >= 3
                compounds, weighted by compounds
    acc_cell    share of the compound pairs of a cell (>= 5 points of IE apart) ordered right, ties 1/2, per cell,
                weighted by compounds (rankm.rank_scores)
A paper with rows on two families counts as one paper in each family (unit = family x paper).

Aggregates over the nine families (FAMILIES without "other metals", which is reported but not aggregated):
    macro       the plain mean of the nine family values (every family counts the same)
    pooled      sums over the nine families before the ratio: 1 - sum SSE_g / sum SST_g (every row counts the same,
                but the variance between families is not counted); MAE and RMSE over all rows of the nine; r2_between /
                r2_within from the summed per-family sums; rho_paper / rho_cell / acc_cell from the summed weights
    plain       R2 over all rows of the nine families, SST around the one overall mean (variance between families
                counted: the score of the earlier text)

Bootstrap (INTERVALS): test papers drawn with replacement inside each family, as many as the family has, so that
every family is present in every draw with its own number of papers; a paper with rows on two families is drawn
independently in each. The same draws serve every arm, split and repetition on the same rows, so intervals of
differences are paired. Per draw the score is computed in every repetition and averaged over the repetitions; draw
0 is the sample itself. The trained models are fixed, so the interval says how much a score depends on which papers
are in the test set, not how much it depends on the training set; the latter is in the SD over repetitions and in
the corrected resampled t interval of differences (nb_interval; models.summarise, factor 1/R + K/(K-1)).
"""
import numpy as np
import pandas as pd
from scipy.stats import t as tdist

import rankm

# (key, label, short label for figures, members (alloy_family) or base metal)
FAMILIES = [
    ("steel", "carbon / low-alloy steel, iron", "steel, iron"),
    ("stainless", "stainless steel", "stainless"),
    ("copper", "copper", "copper"),
    ("cu_alloys", "copper alloys", "Cu alloys"),
    ("al_unalloyed", "aluminium (unalloyed)", "Al unalloyed"),
    ("al_2x7x", "Al 2xxx / 7xxx", "Al 2xxx/7xxx"),
    ("al_other", "Al alloys (other)", "Al alloys, other"),
    ("mg", "magnesium and alloys", "Mg"),
    ("zinc", "zinc", "zinc"),
    ("other", "other metals", "other metals"),
]
KEYS = [k for k, _, _ in FAMILIES]
LABEL = {k: lab for k, lab, _ in FAMILIES}
SHORT = {k: s for k, _, s in FAMILIES}
AGG = KEYS[:-1]                      # the nine families of the aggregates
# Fe-base intermetallic (10 rows, 1 paper) goes to "steel": the expected counts (40,525 rows) include it; the
# Fe-base metallic glass goes to "other metals" (922 rows there, as in the table).
STEEL = {"mild steel", "carbon steel", "pipeline / OCTG steel", "steel (other)", "reinforcing steel", "iron", "cast iron",
         "Fe-base intermetallic"}
CU_ALLOYS = {"brass", "bronze", "copper-nickel"}
AL_UNALLOYED = {"aluminium", "Al 1xxx"}
AL_2X7X = {"Al 2xxx", "Al 7xxx"}
AL_OTHER = {"Al 3xxx", "Al 5xxx", "Al 6xxx", "Al alloy (other)"}
EXPECTED = {"steel": (40525, 1857), "stainless": (1355, 60), "copper": (4241, 265), "cu_alloys": (1023, 67),
            "al_unalloyed": (3097, 138), "al_2x7x": (655, 44), "al_other": (1698, 64), "mg": (2247, 58),
            "zinc": (1007, 55), "other": (922, 46)}
METRICS = ["r2", "mae", "rmse", "r2_between", "r2_within", "rho_paper", "rho_cell", "acc_cell"]
TARGETS = KEYS + ["macro", "pooled", "plain"]
K_FOLDS = 5


def family_of(d):
    """Analysis family key per row (np.ndarray of str). Stops on a base metal / alloy family it does not know."""
    bm = d.BaseMaterial.astype(str).to_numpy()
    af = d.alloy_family.astype(str).to_numpy()
    out = np.full(len(d), "other", dtype=object)
    rules = [("steel", (bm == "Fe") & np.isin(af, list(STEEL))),
             ("stainless", (bm == "Fe") & (af == "stainless steel")),
             ("copper", (bm == "Cu") & (af == "copper")),
             ("cu_alloys", (bm == "Cu") & np.isin(af, list(CU_ALLOYS))),
             ("al_unalloyed", (bm == "Al") & np.isin(af, list(AL_UNALLOYED))),
             ("al_2x7x", (bm == "Al") & np.isin(af, list(AL_2X7X))),
             ("al_other", (bm == "Al") & np.isin(af, list(AL_OTHER))),
             ("mg", bm == "Mg"),
             ("zinc", bm == "Zn")]
    for k, m in rules:
        assert not (m & (out != "other")).any(), f"row in two families ({k})"
        out[m] = k
    # rows of Fe / Cu / Al that no rule took: only the Fe-base metallic glass may stay in "other metals"
    left = (out == "other") & np.isin(bm, ["Cu", "Al", "Mg", "Zn"])
    left |= (out == "other") & (bm == "Fe") & (af != "Fe-base metallic glass")
    if left.any():
        raise SystemExit(f"fam.family_of: unassigned rows {pd.Series(bm[left] + ' / ' + af[left]).value_counts().to_dict()}")
    return out


def check_counts(d, fam=None):
    """Rows and papers (rankm.paper_key) per family must equal the expected table (EXPECTED)."""
    fam = family_of(d) if fam is None else fam
    paper = rankm.paper_key(d).astype(str).to_numpy()
    t = pd.DataFrame({"f": fam, "p": paper}).groupby("f").agg(rows=("p", "size"), papers=("p", "nunique"))
    got = {k: (int(t.loc[k, "rows"]), int(t.loc[k, "papers"])) for k in t.index}
    if got != EXPECTED:
        raise SystemExit(f"fam.check_counts: rows / papers per family differ from the expected counts: {got} against {EXPECTED}")
    return t.loc[KEYS]


def nb_interval(diffs, k=K_FOLDS):
    """(mean, sd, lo, hi) of per-repetition differences, corrected resampled t interval (models.summarise)."""
    x = np.asarray(diffs, float)
    x = x[np.isfinite(x)]
    if len(x) < 2:
        return (float(x.mean()) if len(x) else np.nan), np.nan, np.nan, np.nan
    sd = x.std(ddof=1)
    half = tdist.ppf(0.975, len(x) - 1) * np.sqrt((1 / len(x) + k / (k - 1)) * sd ** 2)
    return float(x.mean()), float(sd), float(x.mean() - half), float(x.mean() + half)


def _ranks_in_groups(g, v):
    """Average ranks of v inside the groups g (codes 0..G-1). v is rounded to 9 decimals first, so that two means
    that are equal up to the order of summation tie (np.bincount sums in another order than pandas)."""
    return pd.Series(np.round(v, 9)).groupby(g).rank(method="average").to_numpy()


class Scorer:
    """Per-family scores on the rows of `mask` (all rows if None), with B stratified paper-bootstrap draws.

    s = Scorer(d, mask, B); V = s.evaluate(p)  ->  array (B + 1, len(TARGETS), len(METRICS)); draw 0 = the sample.
    """

    def __init__(self, d, mask=None, B=2000, seed=0, fam=None, rank=True, agg_min_papers=1):
        mask = np.ones(len(d), bool) if mask is None else np.asarray(mask, bool)
        self.mask = mask
        dd = d[mask]
        self.fam = (family_of(d) if fam is None else np.asarray(fam))[mask]
        self.y = dd.y.to_numpy(float)
        paper = rankm.paper_key(dd).astype(str).to_numpy()
        self.paper = paper
        unit = pd.Series(self.fam).astype(str) + "|" + paper
        self.uid, uniq = pd.factorize(unit)
        self.U = len(uniq)
        self.ufam = np.array([u.split("|", 1)[0] for u in uniq], dtype=object)
        self.fidx = {k: np.flatnonzero(self.ufam == k) for k in KEYS}
        self.present = [k for k in KEYS if len(self.fidx[k])]
        self.B = B
        rng = np.random.default_rng(seed)
        C = np.zeros((B + 1, self.U))
        C[0] = 1.0
        for k in KEYS:                             # papers drawn inside each family
            ix = self.fidx[k]
            if len(ix):
                C[1:, ix] = rng.multinomial(len(ix), np.full(len(ix), 1 / len(ix)), B)
        self.C = C
        self.Cf = {k: np.ascontiguousarray(C[:, ix]) for k, ix in self.fidx.items() if len(ix)}
        self.n_u = np.bincount(self.uid, minlength=self.U).astype(float)
        # families that enter macro / pooled: the nine, each with >= agg_min_papers test papers (a small test subset
        # such as the 43 uncovered papers has families of 1 to 3 papers, where a family R2 is not defined usefully)
        self.agg = [k for k in AGG if len(self.fidx[k]) >= max(1, agg_min_papers)]
        self.counts = {k: (int(self.n_u[self.fidx[k]].sum()), len(self.fidx[k])) for k in KEYS}
        ia = np.concatenate([self.fidx[k] for k in self.agg]) if self.agg else np.array([], int)
        self.counts.update({t: (int(self.n_u[ia].sum()), len(set(self.paper[np.isin(self.uid, ia)]))) for t in ("macro", "pooled", "plain")})
        self.ybar_u = np.bincount(self.uid, self.y, minlength=self.U) / self.n_u
        self.rank = rank
        if rank:
            self._prepare_rank(dd)

    # ------------------------------------------------------------------ order inside papers and cells
    def _prepare_rank(self, dd):
        """Fixed parts of rankm.rank_scores on the rows of the scorer, by unit: the cells (>= 3 compounds), the
        compound pairs >= 5 points apart, the papers with >= 5 rows and varying truth."""
        cell = rankm.cell_key(dd, pd.Series(self.paper, index=dd.index))
        comp = dd.compound.astype(str).to_numpy()
        ok = cell >= 0
        cc_key = pd.Series(cell[ok]).astype(str) + "|" + comp[ok]
        cc, cc_uniq = pd.factorize(cc_key)
        self.r_rows = np.flatnonzero(ok)
        self.r_cc = cc
        ncc = len(cc_uniq)
        cnt = np.bincount(cc, minlength=ncc).astype(float)
        self.r_cnt = cnt
        ycc = np.bincount(cc, self.y[ok], minlength=ncc) / cnt
        cell_of_cc = np.zeros(ncc, int)
        cell_of_cc[cc] = cell[ok]
        unit_of_cc = np.zeros(ncc, int)
        unit_of_cc[cc] = self.uid[ok]
        size = pd.Series(cell_of_cc).map(pd.Series(cell_of_cc).value_counts()).to_numpy()
        keep = np.flatnonzero(size >= 3)                 # compound entries of cells with >= 3 compounds
        self.r_keep = keep
        self.r_ycc = ycc[keep]
        cg, cg_uniq = pd.factorize(cell_of_cc[keep])
        self.r_cg = cg                                    # cell code per kept entry
        G = len(cg_uniq)
        self.r_G = G
        self.r_gsize = np.bincount(cg, minlength=G).astype(float)
        self.r_gunit = np.zeros(G, int)
        self.r_gunit[cg] = unit_of_cc[keep]
        # truth ranks inside cells (fixed) and whether the truth varies in a cell
        ry = _ranks_in_groups(cg, self.r_ycc)
        my = np.bincount(cg, ry, minlength=G) / self.r_gsize
        self.r_ryc = ry - my[cg]
        self.r_vy = np.bincount(cg, self.r_ryc ** 2, minlength=G) / self.r_gsize
        # pairs inside cells, >= 5 points apart
        order = np.argsort(cg, kind="stable")
        starts = np.r_[0, np.cumsum(np.bincount(cg, minlength=G))]
        A, Bp, Gp = [], [], []
        for g in range(G):
            ix = order[starts[g]:starts[g + 1]]
            i, j = np.triu_indices(len(ix), 1)
            a, b = ix[i], ix[j]
            m = np.abs(self.r_ycc[a] - self.r_ycc[b]) >= 5
            A.append(a[m]); Bp.append(b[m]); Gp.append(np.full(m.sum(), g))
        self.p_a, self.p_b, self.p_g = np.concatenate(A), np.concatenate(Bp), np.concatenate(Gp)
        self.p_sdy = np.sign(self.r_ycc[self.p_a] - self.r_ycc[self.p_b])
        self.p_n = np.bincount(self.p_g, minlength=G).astype(float)
        # papers (units) with >= 5 rows and varying truth
        ryu = _ranks_in_groups(self.uid, self.y)
        myu = np.bincount(self.uid, ryu, minlength=self.U) / self.n_u
        self.u_ryc = ryu - myu[self.uid]
        self.u_vy = np.bincount(self.uid, self.u_ryc ** 2, minlength=self.U) / self.n_u
        self.u_ok = (self.n_u >= 5) & (self.u_vy > 1e-9)

    def _rank_stats(self, p):
        """Per unit: [rho_paper num, den, rho_cell num, den, acc_cell num, den] (rankm.rank_scores' sums)."""
        out = np.zeros((self.U, 6))
        # rho_paper
        rp = _ranks_in_groups(self.uid, p)
        mp = np.bincount(self.uid, rp, minlength=self.U) / self.n_u
        rpc = rp - mp[self.uid]
        vp = np.bincount(self.uid, rpc ** 2, minlength=self.U) / self.n_u
        cov = np.bincount(self.uid, self.u_ryc * rpc, minlength=self.U) / self.n_u
        with np.errstate(invalid="ignore", divide="ignore"):
            r = np.where(vp > 1e-9, cov / np.sqrt(self.u_vy * vp), 0.0)
        out[self.u_ok, 0] = (self.n_u * r)[self.u_ok]
        out[self.u_ok, 1] = self.n_u[self.u_ok]
        # cells
        G = self.r_G
        pcc = (np.bincount(self.r_cc, p[self.r_rows], minlength=len(self.r_cnt)) / self.r_cnt)[self.r_keep]
        rc = _ranks_in_groups(self.r_cg, pcc)
        mc = np.bincount(self.r_cg, rc, minlength=G) / self.r_gsize
        rcc = rc - mc[self.r_cg]
        vc = np.bincount(self.r_cg, rcc ** 2, minlength=G) / self.r_gsize
        cv = np.bincount(self.r_cg, self.r_ryc * rcc, minlength=G) / self.r_gsize
        yv = self.r_vy > 1e-9
        with np.errstate(invalid="ignore", divide="ignore"):
            rr = np.where(vc > 1e-9, cv / np.sqrt(self.r_vy * vc), 0.0)
        np.add.at(out[:, 2], self.r_gunit[yv], (self.r_gsize * rr)[yv])
        np.add.at(out[:, 3], self.r_gunit[yv], self.r_gsize[yv])
        dp = pcc[self.p_a] - pcc[self.p_b]
        agree = (self.p_sdy == np.sign(dp)).astype(float) + 0.5 * (dp == 0)
        acc = np.bincount(self.p_g, agree, minlength=G)
        has = self.p_n > 0
        np.add.at(out[:, 4], self.r_gunit[has], (self.r_gsize * acc / np.where(has, self.p_n, 1))[has])
        np.add.at(out[:, 5], self.r_gunit[has], self.r_gsize[has])
        return out

    # ------------------------------------------------------------------ sums per unit and scores
    def unit_stats(self, p):
        """Per unit (family x paper): n, sum y, sum y^2, SSE, SAE, within SSE, within SST, n*(ybar-pbar)^2,
        n*ybar^2 (= sy^2/n), then the six rank sums."""
        p = np.asarray(p, float)
        if len(p) == len(self.mask):                  # a vector over all rows of d: take the scorer's rows
            p = p[self.mask]
        y, u, n = self.y, self.uid, self.n_u
        pbar = np.bincount(u, p, minlength=self.U) / n
        yc, pc = y - self.ybar_u[u], p - pbar[u]
        S = np.stack([n, n * self.ybar_u, np.bincount(u, y * y, minlength=self.U),
                      np.bincount(u, (y - p) ** 2, minlength=self.U), np.bincount(u, np.abs(y - p), minlength=self.U),
                      np.bincount(u, (yc - pc) ** 2, minlength=self.U), np.bincount(u, yc ** 2, minlength=self.U),
                      n * (self.ybar_u - pbar) ** 2, n * self.ybar_u ** 2], 1)
        R = self._rank_stats(p) if self.rank else np.full((self.U, 6), np.nan)
        return np.hstack([S, R])

    @staticmethod
    def _metrics(T):
        """Scores from summed statistics T (..., 15)."""
        n, sy, syy, sse, sae, ssew, sstw, ssb_err, sybb = (T[..., i] for i in range(9))
        with np.errstate(divide="ignore", invalid="ignore"):
            sst = syy - sy ** 2 / n
            out = [1 - sse / sst, sae / n, np.sqrt(sse / n), 1 - ssb_err / (sybb - sy ** 2 / n), 1 - ssew / sstw,
                   T[..., 9] / T[..., 10], T[..., 11] / T[..., 12], T[..., 13] / T[..., 14]]
        return np.stack(out, -1)

    def evaluate(self, p):
        """(B + 1, len(TARGETS), len(METRICS)) for one prediction vector (all rows of d or the rows of the mask)."""
        S = self.unit_stats(p)
        V = np.full((self.B + 1, len(TARGETS), len(METRICS)), np.nan)
        fam_sums = {}
        for i, k in enumerate(KEYS):
            ix = self.fidx[k]
            if not len(ix):
                continue
            T = self.Cf[k] @ np.nan_to_num(S[ix])
            fam_sums[k] = T
            V[:, i] = self._metrics(T)
        agg = [k for k in self.agg if k in fam_sums]
        ia = [KEYS.index(k) for k in agg]
        V[:, TARGETS.index("macro")] = np.nanmean(V[:, ia], 1)       # mean over the families present
        Tp = sum(fam_sums[k] for k in agg)
        pooled = np.full((self.B + 1, len(METRICS)), np.nan)
        with np.errstate(divide="ignore", invalid="ignore"):
            sse = Tp[:, 3]
            sst_g = sum(fam_sums[k][:, 2] - fam_sums[k][:, 1] ** 2 / fam_sums[k][:, 0] for k in agg)
            ssb_g = sum(fam_sums[k][:, 8] - fam_sums[k][:, 1] ** 2 / fam_sums[k][:, 0] for k in agg)
            pooled[:, 0] = 1 - sse / sst_g
            pooled[:, 1] = Tp[:, 4] / Tp[:, 0]
            pooled[:, 2] = np.sqrt(sse / Tp[:, 0])
            pooled[:, 3] = 1 - Tp[:, 7] / ssb_g
            pooled[:, 4] = 1 - Tp[:, 5] / Tp[:, 6]
            pooled[:, 5] = Tp[:, 9] / Tp[:, 10]
            pooled[:, 6] = Tp[:, 11] / Tp[:, 12]
            pooled[:, 7] = Tp[:, 13] / Tp[:, 14]
        V[:, TARGETS.index("pooled")] = pooled
        V[:, TARGETS.index("plain")] = self._metrics(Tp)              # one overall mean: between-family variance counted
        return V

    def evaluate_reps(self, preds):
        """preds: rep -> prediction vector. Returns (reps, V stacked (R, B+1, T, M))."""
        reps = sorted(preds)
        return reps, np.stack([self.evaluate(preds[r]) for r in reps])


def _count_cols(scorer, t):
    if scorer is None:
        return {}
    n, p = scorer.counts.get(t, (np.nan, np.nan))
    return {"n_rows": n, "n_papers": p, "in_aggregate": (t in scorer.agg) if t in KEYS else np.nan}


def summary_rows(V, reps, scorer=None, **keys):
    """Rows (one per target) of mean over repetitions, SD over repetitions and the paper-bootstrap interval of the
    rep-averaged score, for every metric. V: (R, B+1, T, M)."""
    pt = V[:, 0]                                                    # R x T x M
    bt = np.nanmean(V[:, 1:], 0)                                    # B x T x M
    rows = []
    for ti, t in enumerate(TARGETS):
        if np.isnan(pt[:, ti, 0]).all():
            continue
        r = {**keys, "family": t, "reps": len(reps), **_count_cols(scorer, t)}
        for mi, m in enumerate(METRICS):
            v = pt[:, ti, mi]
            r[m] = np.nanmean(v) if np.isfinite(v).any() else np.nan
            r[f"{m}_sd"] = np.nanstd(v, ddof=1) if np.isfinite(v).sum() > 1 else np.nan
            b = bt[:, ti, mi]
            r[f"{m}_lo"], r[f"{m}_hi"] = (np.nanpercentile(b, [2.5, 97.5]) if np.isfinite(b).any() else (np.nan, np.nan))
        rows.append(r)
    return rows


def diff_rows(Va, Vb, reps, metrics=("r2", "mae", "r2_between", "r2_within", "acc_cell"), scorer=None, **keys):
    """Rows of the difference arm a - arm b on the same rows and draws: mean over repetitions, share of repetitions
    with a positive difference, paired paper-bootstrap interval, corrected resampled t interval over repetitions."""
    D = Va - Vb
    pt, bt = D[:, 0], np.nanmean(D[:, 1:], 0)
    rows = []
    for ti, t in enumerate(TARGETS):
        if np.isnan(pt[:, ti, 0]).all():
            continue
        r = {**keys, "family": t, "reps": len(reps), **_count_cols(scorer, t)}
        for m in metrics:
            mi = METRICS.index(m)
            v = pt[:, ti, mi]
            mean, sd, nlo, nhi = nb_interval(v)
            r[f"d_{m}"], r[f"d_{m}_sd"], r[f"d_{m}_nb_lo"], r[f"d_{m}_nb_hi"] = mean, sd, nlo, nhi
            r[f"d_{m}_pos"] = float(np.mean(v > 0)) if np.isfinite(v).any() else np.nan
            b = bt[:, ti, mi]
            r[f"d_{m}_lo"], r[f"d_{m}_hi"] = (np.nanpercentile(b, [2.5, 97.5]) if np.isfinite(b).any() else (np.nan, np.nan))
        rows.append(r)
    return rows


def variance_decomposition(d, fam=None, mask=None):
    """Per family: SST of the test values split into between papers, between cells inside a paper, and inside cells
    (rankm.cell_key; a row without a cell (no concentration) is a cell of its own, so its variance counts as between
    cells); inside cells further into between compounds (cell x compound means) and replicates of one compound."""
    fam = (family_of(d) if fam is None else np.asarray(fam))
    mask = np.ones(len(d), bool) if mask is None else mask
    paper = rankm.paper_key(d).astype(str)
    cell = rankm.cell_key(d, paper)
    cellk = np.where(cell >= 0, cell.astype(str), "row" + pd.Series(np.arange(len(d))).astype(str))
    t = pd.DataFrame({"f": fam, "p": paper.to_numpy(), "c": cellk, "k": d.compound.astype(str).to_numpy(),
                      "y": d.y.to_numpy(float), "nocell": cell < 0})[mask]
    rows = []
    for k in KEYS:
        g = t[t.f == k]
        if g.empty:
            continue
        y = g.y.to_numpy()
        sst = ((y - y.mean()) ** 2).sum()
        mp = g.groupby("p").y.transform("mean").to_numpy()
        mc = g.groupby(["p", "c"]).y.transform("mean").to_numpy()
        mk = g.groupby(["p", "c", "k"]).y.transform("mean").to_numpy()
        between_p = ((mp - y.mean()) ** 2).sum()
        between_c = ((mc - mp) ** 2).sum()
        inside_c = ((y - mc) ** 2).sum()
        inside_c_comp = ((mk - mc) ** 2).sum()
        rows.append({"family": k, "rows": len(g), "papers": g.p.nunique(), "rows_without_cell": int(g.nocell.sum()),
                     "sd_y": y.std(ddof=0), "share_between_papers": between_p / sst,
                     "share_between_cells_in_paper": between_c / sst, "share_inside_cells": inside_c / sst,
                     "share_inside_cells_between_compounds": inside_c_comp / sst,
                     "share_inside_cells_same_compound": (inside_c - inside_c_comp) / sst})
    return pd.DataFrame(rows)


def self_test(d):
    """The rank sums must reproduce rankm.rank_scores (rho_cell, acc_cell on all rows; rho_paper on one family,
    where unit = paper); R2 / MAE per family must match a direct computation."""
    rng = np.random.default_rng(1)
    fam = family_of(d)
    p = d.y.to_numpy(float) + rng.normal(0, 20, len(d))
    s = Scorer(d, B=2, fam=fam)
    R = s._rank_stats(p).sum(0)
    paper = rankm.paper_key(d).astype(str).to_numpy()
    ref = rankm.rank_scores(d.y.to_numpy(), p, paper, rankm.cell_key(d, pd.Series(paper, index=d.index)), d.compound.to_numpy())
    # rho_cell: tolerance 1e-3, because rankm (no rounding) counts one cell of 5,368 whose compound means differ only
    # in floating-point noise as a cell with varying truth; here those means tie (_ranks_in_groups). acc_cell exact.
    for name, v, tol in (("rho_cell", R[2] / R[3], 1e-3), ("acc_cell", R[4] / R[5], 1e-9)):
        assert abs(v - ref[name]) < tol, (name, v, ref[name])
    m = fam == "copper"
    dc = d[m]
    s2 = Scorer(dc, B=2, fam=fam[m])
    V = s2.evaluate(p[m])
    pc = rankm.paper_key(dc).astype(str).to_numpy()
    ref2 = rankm.rank_scores(dc.y.to_numpy(), p[m], pc, rankm.cell_key(dc, pd.Series(pc, index=dc.index)), dc.compound.to_numpy())
    i = KEYS.index("copper")
    assert abs(V[0, i, METRICS.index("rho_paper")] - ref2["rho_paper"]) < 1e-9, (V[0, i, 5], ref2["rho_paper"])
    yy = dc.y.to_numpy()
    assert abs(V[0, i, 0] - (1 - ((yy - p[m]) ** 2).sum() / ((yy - yy.mean()) ** 2).sum())) < 1e-9
    return {"rho_cell": R[2] / R[3], "acc_cell": R[4] / R[5], "rho_paper_copper": V[0, i, 5]}

"""Is the gain from the data of other alloys more than chance, and against which own-alloy baseline? From the cells of
fm_fewshot.py.

    python fm_signif.py [--boot 4000] [--model sar] [--by BaseMaterial|alloy_family] [--min-papers 10] [--with-quick]

Run fm_fewshot_report.py first (Table S3 is put together from its long file). Rows and stand-in rule as in
fm_fewshot_report.py: a fold with fewer than k compounds left uses its "all" cell, so every k is scored on the same
test rows; all arms of a pair are scored on the same rows.

Per alloy family, k and pair of arms (A - B, see PAIRS): the difference in R2 on the alloy's test rows, with

    d_r2, sd, reps_positive  mean, SD and share of positive values over the repetitions (fold assignment, support
                             draw, model seed)
    boot_lo, boot_hi         95 % interval from a bootstrap over the papers of the alloy's test rows (squared errors
                             averaged over the repetitions first): how much the difference depends on which papers
                             were measured, with the trained models held fixed. Training-set variation is not in it.
                             Draws whose resampled sum of squares is below 5 % of the observed one are dropped.
    p_boot, p_two            one-sided share of bootstrap differences <= 0; two-sided bootstrap p-value
    d_mae, d_rho             MAE of B minus MAE of A, Spearman of A minus Spearman of B (both: positive = A better),
                             mean over repetitions
    d_auc70, d_auc80         AUROC of A minus AUROC of B for "IE >= 70" / ">= 80"
    selected_on_test         True for the pair against own_best_test

The pair ("pooled_w", "own_best_test") compares with the own-side arm (own, own_mean, own_mean_med, own_reg, own_cv)
that has the highest R2 on the test rows of that family and k: a selection on the test rows that favours the own
side, so this gain is a lower bound and the one reported as the main comparison. own_cv, chosen by an inner CV on the
support rows, is an honest selection but noisy on small supports and can score below own; its gain is printed beside.
Same-metal against other-metal pools are compared only on the families that have all three pools.

Over the families, per k and pair (fm_signif<tag>_overall.csv; only families with at least --min-papers papers, the
rule of fm_fewshot_report.py; the same over all families in fm_signif<tag>_overall_allfam.csv):

    mean_d_r2, median_d_r2   over the families
    boot_lo, boot_hi         interval of the mean, papers resampled inside each family, families fixed
    fam_lo, fam_hi           interval of the mean, families resampled as well (two-stage bootstrap)
    med_fam_lo, med_fam_hi   the same for the median
    positive                 families with d_r2 > 0 (point estimates)
    significant, _neg        families whose own 95 % interval lies above / below zero, unadjusted
    sig_holm, sig_bh         families with a positive difference that stay significant at 5 % after Holm
                             (family-wise error) or Benjamini-Hochberg (false discovery rate) over the families of
                             that row, on the two-sided bootstrap p-values
    p_sign, p_wilcoxon       sign and signed-rank test over the family differences; they treat the families as
                             independent, which they are not (shared other-alloy pool, related families): descriptive
    d_mae, d_rho             means over the families

By paper coverage (fm_signif<tag>_strata.csv): test rows are split by `paper_seen` of
fm_fewshot.py: "own" (the test row's paper is in the support, so the own model can know its level), "other_only"
(its paper has rows only on other families) and "new" (new to every model). R2 within a stratum, per family (mean
over repetitions) and with the rows of all main families pooled (interval from a bootstrap over papers,
the same paper weights applied to every repetition, then averaged). A stratum with fewer than 30 rows or 3 papers
gets no number (`note`); n_papers is written.

Table S3 (fm_table_s3<tag>.csv): per family, k = 5 and k = all, R2 of the arms with SD over repetitions and the
gains of pooled_w over own, own_cv and own_best_test with intervals; MAE, Spearman and AUROC (>= 80) per arm.
"""
# Target IP: y = d.y is IP; "IE >= 70 / 80" is y >= data.ip_of(70 / 80); R2, MAE and
# Spearman are on the IP scale. fm_fewshot.py runs on the development rows only.
import sys

import numpy as np
import pandas as pd
from scipy.stats import binomtest, false_discovery_control, wilcoxon

import rankm
from data import RESULTS, load
from fm_fewshot_report import MIN_PAPERS, OWN_SIDE, TAG, cells, families      # TAG: <_sar>_<base|family>

BOOT = int(sys.argv[sys.argv.index("--boot") + 1]) if "--boot" in sys.argv else 4000

KS = ["5", "10", "20", "50", "100", "200", "all"]
PAIRS = [("pooled_w", "own"), ("pooled", "own"), ("pooled_w", "pooled"),
         ("pooled_w", "own_cv"), ("pooled", "own_cv"), ("pooled_w", "own_best_test"),
         ("same_metal", "own"), ("same_metal_w", "own"), ("other_metal", "own"), ("other_metal_w", "own"),
         ("same_metal_w", "own_cv"), ("other_metal_w", "own_cv"), ("same_metal", "own_cv"), ("other_metal", "own_cv"),
         ("pooled_w", "same_metal_w"), ("pooled_w", "zero_offset"), ("own_cv", "own"), ("own_mean", "own")]
STRATA_PAIRS = [("pooled_w", "own"), ("pooled_w", "own_cv"), ("pooled", "own")]
STRATA = ["new", "own", "other_only"]
STRATA_MIN_ROWS, STRATA_MIN_PAPERS = 30, 3      # a stratum below either gets no number
SST_TOL = 0.05                                  # bootstrap draws whose resampled sum of squares falls below 5 % of the
                                                # observed one are dropped (one paper drawn many times, constant y)


def holm(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    adj = np.empty_like(p)
    adj[o] = np.minimum(1, np.maximum.accumulate(p[o] * (len(p) - np.arange(len(p)))))
    return adj


def pboot(bd):
    """One-sided share <= 0 and a two-sided p-value, from bootstrap differences (+1 smoothing: never exactly 0)."""
    n = len(bd)
    lo, hi = ((bd <= 0).sum() + 1) / (n + 1), ((bd >= 0).sum() + 1) / (n + 1)
    return float((bd <= 0).mean()), float(min(1.0, 2 * min(lo, hi)))


def auroc(y, p, thr):
    from sklearn.metrics import roc_auc_score
    lab = np.asarray(y) >= float(__import__('data').ip_of(thr))      # IE >= thr on the IP scale
    return float(roc_auc_score(lab, p)) if 0 < lab.sum() < len(lab) else np.nan


def r2(y, p):
    return 1 - ((y - p) ** 2).sum() / ((y - y.mean()) ** 2).sum()


def spearman(y, p):
    return pd.Series(y).rank().corr(pd.Series(p).rank())


if __name__ == "__main__":
    d = load()
    fam = families(d)
    paper = pd.Series(pd.factorize(rankm.paper_key(d))[0], index=d.sample_id)
    d = d.set_index("sample_id")
    rng = np.random.default_rng(0)
    rows, draws, strata_rows, by_alloy = [], {}, [], {}
    for alloy, rep, r in cells(d, TAG):
        r["paper"] = paper.loc[r.sample_id].to_numpy()
        strata_rows.append(r[r.arm.isin({a for p in STRATA_PAIRS for a in p})].assign(alloy=alloy, rep=rep))
        by_alloy.setdefault(alloy, []).append(r)
    if not by_alloy:
        raise SystemExit("no cells of fm_fewshot.py found")
    for alloy, frames in by_alloy.items():
        ids = frames[0].query("k == '0'").sample_id.unique()
        y = d.y.loc[ids].to_numpy()
        g = pd.factorize(paper.loc[ids].to_numpy())[0]
        n = g.max() + 1
        c = rng.multinomial(n, np.full(n, 1 / n), BOOT).astype(float)
        reps = len(frames)
        pred = {}                                         # (k, arm) -> rows x reps matrix of predictions
        for k in KS:
            for arm in sorted(set().union(*[set(f.arm) for f in frames])):
                cols = [f[(f.k == k) & (f.arm == arm)].set_index("sample_id").pred.reindex(ids) for f in frames]
                P = pd.concat(cols, axis=1).to_numpy()
                if np.isnan(P).all(0).any():              # an arm missing in a repetition
                    continue
                pred[(k, arm)] = P
        for k in KS:
            avail = [a for a in OWN_SIDE if (k, a) in pred]
            if avail:                                     # own-side arm best on the test rows (favours the own side)
                best = max(avail, key=lambda a: np.nanmean([r2(y[~np.isnan(p)], p[~np.isnan(p)]) for p in pred[(k, a)].T]))
                pred[(k, "own_best_test")] = pred[(k, best)]
                pred[(k, "own_best_test", "name")] = best
            for a, b in PAIRS:
                if (k, a) not in pred or (k, b) not in pred:
                    continue
                PA, PB = pred[(k, a)], pred[(k, b)]
                ok = ~np.isnan(PA).any(1) & ~np.isnan(PB).any(1)
                if ok.mean() < 0.95:
                    continue
                A, B = (y[ok, None] - PA[ok]) ** 2, (y[ok, None] - PB[ok]) ** 2
                sst = ((y[ok] - y[ok].mean()) ** 2).sum()
                per_rep = (B.sum(0) - A.sum(0)) / sst
                S = np.stack([np.bincount(g[ok], w, minlength=n) for w in (A.mean(1), B.mean(1), y[ok], y[ok] ** 2, np.ones(ok.sum()))])
                sa, sb, sy, syy, nn = (c @ S[i] for i in range(5))
                den = syy - sy ** 2 / np.maximum(nn, 1)
                bd = np.where(den > SST_TOL * sst, (sb - sa) / np.where(den > 0, den, 1), np.nan)   # degenerate draws out
                draws[(alloy, k, a, b)] = bd
                bdf = bd[np.isfinite(bd)]
                p1, p2 = pboot(bdf)
                mae = [np.abs(y[ok] - PB[ok, i]).mean() - np.abs(y[ok] - PA[ok, i]).mean() for i in range(reps)]
                rho = [spearman(y[ok], PA[ok, i]) - spearman(y[ok], PB[ok, i]) for i in range(reps)]
                auc = {t: np.array([auroc(y[ok], PA[ok, i], t) - auroc(y[ok], PB[ok, i], t) for i in range(reps)]) for t in (70, 80)}
                rows.append({"alloy": alloy, "k": k, "arm": a, "minus": b, "minus_is": pred.get((k, b, "name"), b),
                             "selected_on_test": b == "own_best_test",
                             "n_test": int(ok.sum()), "papers": int(n), "few_papers": bool(fam.few_papers.get(alloy, False)), "reps": reps,
                             "r2_arm": 1 - A.mean(1).sum() / sst, "r2_minus": 1 - B.mean(1).sum() / sst,
                             "d_r2": per_rep.mean(), "sd": per_rep.std(ddof=1) if reps > 1 else np.nan, "reps_positive": float((per_rep > 0).mean()),
                             "boot_lo": np.percentile(bdf, 2.5), "boot_hi": np.percentile(bdf, 97.5), "p_boot": p1, "p_two": p2,
                             "d_mae": float(np.mean(mae)), "d_rho": float(np.mean(rho)),
                             "d_auc70": float(np.nanmean(auc[70])) if np.isfinite(auc[70]).any() else np.nan,
                             "d_auc80": float(np.nanmean(auc[80])) if np.isfinite(auc[80]).any() else np.nan})
    r = pd.DataFrame(rows)
    if r.empty:
        raise SystemExit("no (family, k, pair) with all repetitions on >= 95 % of the test rows (a --quick run of fold 0 "
                         "with several repetitions has different test rows per repetition: use --all-folds there)")
    RESULTS.mkdir(parents=True, exist_ok=True)
    r.to_csv(RESULTS / f"fm_signif{TAG}.csv", index=False)
    pd.set_option("display.width", 250, "display.max_columns", 40)
    print("k = all, per alloy family, pooled_w against own, against own_cv (own side chosen by inner CV) and against "
          "own_best_test (selected on the test rows: favours the own side, the conservative gain):")
    print(r[(r.k == "all") & (r.arm == "pooled_w") & r.minus.isin(["own", "own_cv", "own_best_test"])].drop(columns="k")
          .round(3).sort_values(["minus", "n_test"], ascending=[True, False]).to_string(index=False))

    def overall(t_all, main_only):
        orows = []
        for (k, a, b), t in t_all.groupby(["k", "arm", "minus"], sort=False):
            if main_only:
                t = t[~t.few_papers]
            if len(t) == 0:
                continue
            D = np.stack([draws[(al, k, a, b)] for al in t.alloy])            # families x bootstrap samples
            D = np.where(np.isfinite(D), D, np.nan)
            m = np.nanmean(D, 0)
            pick = rng.integers(0, len(D), (D.shape[1], len(D)))               # families resampled, per draw
            fam_mean = np.array([np.nanmean(D[pick[i], i]) for i in range(D.shape[1])])
            fam_med = np.array([np.nanmedian(D[pick[i], i]) for i in range(D.shape[1])])
            x = t.d_r2.to_numpy()
            p2 = t.p_two.to_numpy()
            pos = x > 0
            orows.append({"k": k, "arm": a, "minus": b, "families": len(t), "mean_d_r2": x.mean(), "median_d_r2": np.median(x),
                          "boot_lo": np.nanpercentile(m, 2.5), "boot_hi": np.nanpercentile(m, 97.5),
                          "fam_lo": np.nanpercentile(fam_mean, 2.5), "fam_hi": np.nanpercentile(fam_mean, 97.5),
                          "med_fam_lo": np.nanpercentile(fam_med, 2.5), "med_fam_hi": np.nanpercentile(fam_med, 97.5),
                          "positive": int(pos.sum()), "significant": int((t.boot_lo > 0).sum()), "significant_neg": int((t.boot_hi < 0).sum()),
                          "sig_holm": int(((holm(p2) < 0.05) & pos).sum()), "sig_bh": int(((false_discovery_control(p2) < 0.05) & pos).sum()),
                          "p_sign": binomtest(int(pos.sum()), len(x), 0.5).pvalue,
                          "p_wilcoxon": wilcoxon(x).pvalue if len(x) > 1 and (x != 0).any() else np.nan,
                          "d_mae": t.d_mae.mean(), "d_rho": t.d_rho.mean(), "d_auc70": t.d_auc70.mean(), "d_auc80": t.d_auc80.mean(),
                          "selected_on_test": b == "own_best_test"})
        o = pd.DataFrame(orows)
        o["k"] = pd.Categorical(o.k, KS, ordered=True)
        return o.sort_values(["arm", "minus", "k"])

    o = overall(r, True)
    o.to_csv(RESULTS / f"fm_signif{TAG}_overall.csv", index=False)
    overall(r, False).to_csv(RESULTS / f"fm_signif{TAG}_overall_allfam.csv", index=False)
    print(f"\nover the alloy families with >= {MIN_PAPERS} papers"
          " (mean and median difference in R2; boot: papers resampled; fam: families resampled too;"
          " significant: own 95 % interval excludes zero, unadjusted / Holm / BH):")
    print(o.round(3).to_string(index=False))
    print("\nheadline gain of pooled_w: against own_best_test (conservative) and, beside it, against own_cv and own "
          "(mean / median over the main families; interval with families resampled):")
    for k in KS:
        t = o[(o.k == k) & (o.arm == "pooled_w")].set_index("minus")
        if len(t):
            print(f"  k {k:>3}: " + "; ".join(f"- {b} {t.mean_d_r2[b]:+.3f} / {t.median_d_r2[b]:+.3f} ({t.fam_lo[b]:+.2f} to {t.fam_hi[b]:+.2f})"
                                               for b in ("own_best_test", "own_cv", "own") if b in t.index))
    cv = r[(r.arm == "own_cv") & (r.minus == "own") & ~r.few_papers]
    if len(cv):
        print("\nown_cv below own (main families): " + ", ".join(f"k {k}: {int((g.d_r2 < 0).sum())} of {len(g)}"
                                                           for k, g in cv.groupby("k", sort=False)))
    # same-metal against other-metal pools: only on the families that have all three pools; the weighted arms give the
    # support the same share of the weight (fm_fewshot.py); the unweighted arms beside
    six = ["pooled_w", "same_metal_w", "other_metal_w", "pooled", "same_metal", "other_metal"]
    trio = r[~r.few_papers & (r.minus == "own_cv") & r.arm.isin(six)]
    if (trio.arm == "same_metal_w").any():
        have = trio.groupby(["k", "alloy"]).arm.nunique()
        print("\npools against own_cv, only on the families that have all three pools (mean / median of d_r2):")
        for k in KS:
            fams = [al for (kk, al), nn in have.items() if kk == k and nn == 6]
            if not fams:
                continue
            t = trio[(trio.k == k) & trio.alloy.isin(fams)].groupby("arm").d_r2.agg(["mean", "median"])
            print(f"  k {k:>3} ({len(fams)} families): " + "; ".join(f"{a} {t.loc[a, 'mean']:+.3f} / {t.loc[a, 'median']:+.3f}" for a in six))

    # by paper coverage
    s = pd.concat(strata_rows)
    s["y"] = d.y.loc[s.sample_id].to_numpy()
    main = set(fam.index[~fam.few_papers])
    P = int(paper.max()) + 1
    cb = rng.multinomial(P, np.full(P, 1 / P), 2000).astype(float)      # paper weights, shared by all strata
    srows = []
    for k in KS:
        sk = s[s.k == k]
        if sk.empty:
            continue
        w = sk.pivot_table(index=["alloy", "rep", "sample_id", "paper_seen", "paper"], columns="arm", values="pred").reset_index()
        w["y"] = d.y.loc[w.sample_id].to_numpy()
        for a, b in STRATA_PAIRS:
            if a not in w or b not in w:
                continue
            ww = w.dropna(subset=[a, b])
            for st in STRATA:
                x = ww[ww.paper_seen == st]
                if x.empty:
                    continue
                per = x.groupby(["alloy", "rep"]).apply(lambda q: pd.Series({"n": len(q), "d": r2(q.y, q[a]) - r2(q.y, q[b])
                                                                            if len(q) >= STRATA_MIN_ROWS and q.paper.nunique() >= STRATA_MIN_PAPERS else np.nan}))
                for al, q in per.groupby(level="alloy"):
                    srows.append({"k": k, "arm": a, "minus": b, "stratum": st, "alloy": al, "n_rows": q.n.mean(), "d_r2": q.d.mean()})
                xm = x[x.alloy.isin(main)]
                n_pap = xm.paper.nunique()
                if len(xm) / max(1, xm.rep.nunique()) < STRATA_MIN_ROWS or n_pap < STRATA_MIN_PAPERS:
                    if not xm.empty:
                        srows.append({"k": k, "arm": a, "minus": b, "stratum": st, "alloy": "(main families pooled)",
                                      "n_rows": len(xm) / xm.rep.nunique(), "n_papers": n_pap, "d_r2": np.nan,
                                      "note": f"fewer than {STRATA_MIN_ROWS} rows or {STRATA_MIN_PAPERS} papers"})
                    continue
                per_rep, bd = [], []
                for rep, q in xm.groupby("rep"):
                    ea, eb, yy = (q.y - q[a]) ** 2, (q.y - q[b]) ** 2, q.y
                    per_rep.append(r2(yy, q[a]) - r2(yy, q[b]))
                    S = np.stack([np.bincount(q.paper, v, minlength=P) for v in (ea, eb, yy, yy ** 2, np.ones(len(q)))])
                    sa, sb, sy, syy, nn = (cb @ S[i] for i in range(5))
                    den = syy - sy ** 2 / np.maximum(nn, 1)
                    sst_q = ((yy - yy.mean()) ** 2).sum()
                    bd.append(np.where(den > SST_TOL * sst_q, (sb - sa) / np.where(den > 0, den, 1), np.nan))
                bd = np.stack(bd)
                bd = np.nanmean(np.where(np.isfinite(bd), bd, np.nan), 0)
                srows.append({"k": k, "arm": a, "minus": b, "stratum": st, "alloy": "(main families pooled)",
                              "n_rows": len(xm) / xm.rep.nunique(), "n_papers": n_pap, "d_r2": float(np.mean(per_rep)),
                              "boot_lo": np.nanpercentile(bd, 2.5), "boot_hi": np.nanpercentile(bd, 97.5)})
    st = pd.DataFrame(srows)
    st.to_csv(RESULTS / f"fm_signif{TAG}_strata.csv", index=False)
    print("\nby paper coverage, rows of the main families pooled (R2 within the stratum, difference A - B):")
    print(st[st.alloy == "(main families pooled)"].drop(columns="alloy").round(3).to_string(index=False))

    # Table S3
    lf = RESULTS / f"fm_fewshot{TAG}_long.csv"
    if lf.exists():
        lg = pd.read_csv(lf, dtype={"k": str})
        tab = fam.loc[fam.index.isin(r.alloy)].reset_index()[["alloy", "base", "rows", "papers", "compounds", "few_papers"]]
        z = lg[(lg.k == "0") & (lg.arm == "pooled")].set_index("alloy")
        tab["others_only_k0"] = tab.alloy.map(z.r2)
        for k in ("5", "all"):
            for arm in ("own", "own_mean", "own_cv", "pooled", "pooled_w", "same_metal_w", "other_metal_w", "zero_offset"):
                q = lg[(lg.k == k) & (lg.arm == arm)].set_index("alloy")
                tab[f"{arm}_k{k}"] = tab.alloy.map(q.r2)
                tab[f"{arm}_k{k}_sd"] = tab.alloy.map(q.sd)
                for met in ("mae", "rho", "auc80"):
                    if met in q:
                        tab[f"{arm}_k{k}_{met}"] = tab.alloy.map(q[met])
            for b in ("own", "own_cv", "own_best_test"):
                q = r[(r.k == k) & (r.arm == "pooled_w") & (r.minus == b)].set_index("alloy")
                for col in ("d_r2", "boot_lo", "boot_hi"):
                    tab[f"gain_vs_{b}_k{k}_{col}"] = tab.alloy.map(q[col])
        tab.sort_values("rows", ascending=False).to_csv(RESULTS / f"fm_table_s3{TAG}.csv", index=False)
        print(f"\nTable S3 -> {RESULTS / f'fm_table_s3{TAG}.csv'}")

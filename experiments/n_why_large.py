"""The ten test papers (appendix), and the per-paper scores of the paper cross-validation that n_noise.py reads.

    python n_why_large.py   -> results/n_why_large_testpapers.csv, n_why_large_numbers.txt, n_why_large_papers_cv.csv

(a) Per-paper R2 inside cells of the paper CV over the development rows (fm_run.py --split study, lgbm_sar, reps
    0-19 = the "new paper" predictions of t_cells.py), for every steel paper with a scored cell (rows with a
    prediction, cells with >= 2 compounds, within-cell variance > 0), with the paper's rows in cells, cells and
    compounds per cell and the spread over the reps.N_REPS (20) repetitions.
(b) The same for pairs right (pairs of different compounds inside a cell, ties in the prediction counted half).
    (a) and (b) are written to n_why_large_papers_cv.csv only, as an input of n_noise.py (section 2 and its figure).
(c) The per-paper table of the 10 test papers (g_main_variance_shares.csv, g_main_papers.csv, paper split), used by
    the manuscript (n_why_large_numbers.txt, n_why_large_testpapers.csv).
The measurement scatter, the consistency of orders and the noise simulation are in n_noise.py.
"""
import numpy as np
import pandas as pd

import data
import fam
import rankm
import score
import reps
import split as tsplit
from data import CACHE, RESULTS, load


def per_paper(S, p):
    """per unit (= paper here): r2c, pairs right, rows in cells, pair count."""
    o = S.per_unit(p)
    with np.errstate(all="ignore"):
        return 1 - o["sse"] / o["sst"], o["right"] / o["npairs"], o["rows_in_cells"], o["npairs"], o["sst"]


if __name__ == "__main__":
    d = load()
    mk = tsplit.masks(d)
    G = mk["family"]
    paper = mk["paper"]
    L = [f"THE 10 TEST PAPERS (n_why_large.py; build {data.build_id()}, target {data.TARGET}, "
         f"material {data.MATERIAL_DEFAULT}).", ""]

    # ---------------------------------------------------------------- (a), (b) per-paper scores of the paper CV (input of n_noise.py)
    dv = d[mk["dev"]].reset_index(drop=True)
    Gd, pd_ = G[mk["dev"]], paper[mk["dev"]]
    P = {}
    reps.expect([r for r in range(reps.N_REPS) if (CACHE / "fm_pred" / f"study__lgbm_sar__rep{r}.parquet").exists()], reps.N_REPS, "n_why_large: study__lgbm_sar")
    for r in range(reps.N_REPS):
        t = pd.read_parquet(CACHE / "fm_pred" / f"study__lgbm_sar__rep{r}.parquet")
        P[r] = t[t.fold >= 0].set_index("sample_id").pred.reindex(dv.sample_id).to_numpy(float)
    ok = (Gd == "steel") & np.all([np.isfinite(p) for p in P.values()], axis=0)
    S = score.CellScorer(dv, ok, group=None, B=1)
    R2, PR = [], []
    for r in range(reps.N_REPS):
        a_, b_, ric, npair, sst = per_paper(S, P[r])
        R2.append(a_)
        PR.append(b_)
    R2, PR = np.array(R2), np.array(PR)
    cell = np.asarray(rankm.cell_key(dv))
    inc = S.inc
    tc = pd.DataFrame({"paper": pd_[inc], "cell": cell[inc], "c": dv.compound.astype(str).to_numpy()[inc]})
    cells = tc.groupby("paper").cell.nunique()
    cpc = tc.groupby(["paper", "cell"]).c.nunique().groupby("paper").mean()
    T = pd.DataFrame({"paper": S.upaper, "rows_in_cells": ric, "pairs_n": npair, "sst": sst,
                      "r2c": R2.mean(0), "r2c_sd": R2.std(0), "r2c_min": R2.min(0), "r2c_max": R2.max(0),
                      "pairs": PR.mean(0), "pairs_sd": PR.std(0)})
    T["cells"] = T.paper.map(cells).fillna(0).astype(int)
    T["compounds_per_cell"] = T.paper.map(cpc)
    T = T[(T.rows_in_cells > 0) & (T.sst > 0)].reset_index(drop=True)
    T.to_csv(RESULTS / "n_why_large_papers_cv.csv", index=False, float_format="%.5g")

    # ---------------------------------------------------------------- (c) table of the 10 test papers
    vs = pd.read_csv(RESULTS / "g_main_variance_shares.csv")
    pp = pd.read_csv(RESULTS / "g_main_papers.csv")
    pp = pp[pp.arm == "compact [new paper and new compounds]"][["paper", "r2c", "pairs", "pairs_n"]]
    V = vs.merge(pp, on="paper", how="left")
    L.append(f"(c) THE 10 TEST PAPERS (cap {data.IE_CAP:g}; g_main_variance_shares.csv, g_main_papers.csv, headline "
             "compact model): share of the within-cell SST, share of the pairs, rows in cells, per-paper R2c, pairs right")
    L += [f"  {r.paper:38s} SST {r.sst_share:6.1%}  pairs {r.pairs_share:6.1%}  {int(r.rows_in_cells):4d} rows in cells  "
          f"R2c {r.r2c:+.3f}  pairs {r.pairs:.3f}" for r in V.itertuples()]
    L.append(f"  the two largest SST shares together: {V.sst_share.nlargest(2).sum():.1%}")
    # counts of the scored test rows (steel test papers, finite target), cells as in score.CellScorer
    # (rankm.cell_key, >= 2 compounds); written for make_tables.py (tables/n_s_testpapers)
    St = score.CellScorer(d, mk["test"] & (G == "steel"), group=None, B=1)
    rr = St.rows
    comp_all = d.compound.astype(str).to_numpy()
    tp = pd.DataFrame({"paper": paper[rr], "compound": comp_all[rr], "in_cells": St.inc[rr],
                       "cell": np.asarray(St.cell)[rr]})
    TP = tp.groupby("paper").agg(values=("compound", "size"), rows_in_cells=("in_cells", "sum"),
                                 compounds=("compound", "nunique")).reset_index()
    TP["cells"] = TP.paper.map(tp[tp.in_cells].groupby("paper").cell.nunique()).fillna(0).astype(int)
    # spread inside the paper's cells on the IP scale: root mean square of IP minus its cell mean over the rows in cells.
    # No SD is computed on the IE scale; the quantity of the qualification rule (IE clipped to 0-100) is
    # taken as recorded from fs_steel_papers.csv by make_tables.py
    tc_ = pd.DataFrame({"paper": paper[St.inc], "cell": np.asarray(St.cell)[St.inc], "ie": St.ie[St.inc],
                        "ip": d.y.to_numpy(float)[St.inc]})
    TP["year"] = TP.paper.map(pd.Series(d.Year.astype(str).to_numpy()[rr], index=paper[rr]).groupby(level=0).first())
    # on the IP scale (scatter and spread are compared in IP; n_noise.py section 4)
    tc_["dev_ip"] = tc_.ip - tc_.groupby("cell").ip.transform("mean")
    TP["sd_in_cells_ip"] = TP.paper.map(tc_.groupby("paper").dev_ip.apply(lambda v: float(np.sqrt((v ** 2).mean()))))
    TP = TP.merge(V[["paper", "pairs_n"]], on="paper", how="left")
    tot = {"values": int(rr.sum()), "rows_in_cells": int(St.inc.sum()), "cells": int(tp[tp.in_cells].cell.nunique()),
           "compounds": int(tp.compound.nunique()), "pairs": int(len(St.pI))}
    # last row: totals over the test set (compounds and cells counted once over all papers)
    pd.concat([TP, pd.DataFrame([{"paper": "total", "values": tot["values"], "rows_in_cells": tot["rows_in_cells"],
                                  "compounds": tot["compounds"], "cells": tot["cells"], "pairs_n": tot["pairs"]}])]
              ).to_csv(RESULTS / "n_why_large_testpapers.csv", index=False)
    L.append(f"  totals of the scored test rows: {tot['values']} values, {tot['rows_in_cells']} rows in cells, {tot['cells']} cells, "
             f"{tot['compounds']} compounds, {tot['pairs']} pairs (n_why_large_testpapers.csv)")
    (RESULTS / "n_why_large_numbers.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))

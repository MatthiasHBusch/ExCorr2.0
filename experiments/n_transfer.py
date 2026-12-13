"""Results 2, transfer learning across metals: the scenarios of fm_fewshot.py
(a model for one target class, k compounds of the target known). Draws only; reads the
files of fm_fewshot_report.py and fm_signif.py.

    python fm_fewshot_report.py --model sar --by BaseMaterial ; python fm_fewshot_report.py --model sar --by alloy_family
    python fm_signif.py --model sar --by BaseMaterial ; python fm_signif.py --model sar --by alloy_family
    python n_transfer.py     -> figs/n_transfer.png/.pdf (main), figs/n_fewshot_sar_base.png/.pdf and
                                figs/n_fewshot_sar_family.png/.pdf (per class, SI), results/n_transfer_numbers.txt

Main figure, per kind of target class (base metal; alloy family): mean over the classes with >= 10 papers of R2 (IP
scale, the alloy's rows of held-out scaffold folds) against k for the model of the target class only ("own"), the
same chosen by an inner CV ("own_cv"), all classes pooled ("pooled") and pooled with the target rows weighted up
("pooled_w"); panel b/e: the same curves for R2 inside cells (median over the classes) where the target class's test rows hold >= 30 rows in
cells (fm_fewshot_report.MIN_CELL_ROWS), averaged over the classes that have it at every k (named in the numbers file);
panel d: the gain of pooled_w over the best own-side model (fm_signif.py, classes and papers resampled).
SI figures: per class, R2 against k for the arms above; R2 inside cells as open markers where available.
Stops with a message naming the missing file when the cluster results are not fetched / reported yet.
"""
import numpy as np
import pandas as pd

import data
from data import RESULTS

KS = ["0", "5", "10", "20", "50", "100", "200", "all"]
WORD = {"base": ("base metal", "base metals"), "family": ("alloy family", "alloy families")}
CURVES = (("own", "#8C8C8C", "o", "full", "target class only"), ("own_cv", "#6E6E6E", "o", "none", "target class only, chosen by inner CV"),
          ("pooled", "#A8C0E0", "o", "full", "all classes pooled"), ("pooled_w", "#4C72B0", "o", "full", "all classes, target rows weighted up"))


def need(name):
    f = RESULTS / name
    if not f.exists():
        raise SystemExit(f"n_transfer.py: {f} is missing. Fetch the few-shot cells (cluster/cells_final_transfer_*_cpu.txt) and run "
                         "fm_fewshot_report.py and fm_signif.py with --model sar --by BaseMaterial / alloy_family first.")
    return pd.read_csv(f, dtype={"k": str})


if __name__ == "__main__":
    data.no_archive()
    import score
    import matplotlib.pyplot as plt
    import n_style as st
    L = [f"TRANSFER ACROSS METALS (n_transfer.py; development rows, target {data.TARGET}, build {data.build_id()}). Scores on "
         "the target class's rows of held-out scaffold folds; means over the classes with >= 10 papers (R2 inside cells also "
         "as the median over the classes: a few unstable classes drive the mean at small k). R2 inside cells is taken inside "
         "cells of one held-out fold. Gain intervals (fm_signif.py): classes and their papers resampled with the fitted models "
         "held fixed (training-set variation is not in them). 'Best own-side model' is, per class and k, the own-side arm with "
         "the highest R2 on the scored rows themselves: an optimistic reference, so the gain is a conservative estimate. An "
         "interval end within 0.01 of 0 'touches 0'.", ""]
    T = {tag: need(f"fm_fewshot_sar_{tag}_long.csv") for tag in ("base", "family")}
    F = {tag: need(f"fm_fewshot_sar_{tag}_families.csv").set_index("alloy") for tag in ("base", "family")}
    O = {tag: need(f"fm_signif_sar_{tag}_overall.csv") for tag in ("base", "family")}
    # drawn at the printed width (st.WIDTH) with the type sizes of n_style
    fig, ax = plt.subplots(2, 3, figsize=(st.WIDTH, 6.4))
    TICKS = dict(rotation=90)
    for row, tag in enumerate(("base", "family")):
        word, words = WORD[tag]
        m = T[tag]
        m = m[~m.few_papers.astype(bool)]
        n_cls = m.alloy.nunique()
        a, c, g = ax[row, 0], ax[row, 1], ax[row, 2]
        x = np.arange(len(KS))
        for arm, col, mk, fill, lab in CURVES:
            s = m[m.arm == arm].groupby("k").r2.mean().reindex(KS)
            a.plot(x, s, color=col, marker=mk, ms=3.5, lw=1.2, mfc="white" if fill == "none" else col, mec=col, label=lab)
        a.axhline(0, color=st.MUTED, lw=0.6)
        a.set_xticks(x, KS, **TICKS)
        a.set_ylabel(f"R2, mean over\n{n_cls} {words}")
        a.set_title(f"{'ad'[row]}) {word.capitalize()}:\nR2")
        # R2 inside cells: classes that have it at every k for pooled_w
        have = m[(m.arm == "pooled_w")].groupby("alloy").r2c.apply(lambda s: bool(s.notna().all()))   # every k of the arm (k >= 5)
        ok_cls = list(have[have].index)
        mc = m[m.alloy.isin(ok_cls)]
        for arm, col, mk, fill, lab in CURVES:
            s = mc[mc.arm == arm].groupby("k").r2c.median().reindex(KS)
            c.plot(x, s, color=col, marker=mk, ms=3.5, lw=1.2, mfc="white" if fill == "none" else col, mec=col)
        c.axhline(0, color=st.MUTED, lw=0.6)
        c.set_xticks(x, KS, **TICKS)
        c.set_ylabel(f"R2 inside cells,\nmedian over {len(ok_cls)}")
        c.set_title(f"{'be'[row]}) {word.capitalize()}:\nR2 inside cells")
        o = O[tag]
        h = o[(o.arm == "pooled_w") & (o.minus == "own_best_test")].set_index("k").reindex(KS[1:])
        xs = np.arange(1, len(KS))
        g.errorbar(xs, h.mean_d_r2, yerr=[h.mean_d_r2 - h.fam_lo, h.fam_hi - h.mean_d_r2], fmt="D", color=st.DARK, ms=3.5, capsize=2, lw=0, elinewidth=1)
        g.axhline(0, color=st.MUTED, lw=0.6)
        g.set_xticks(x, KS, **TICKS)
        g.set_xlim(-0.4, len(KS) - 0.5)
        g.set_ylabel("R2 gain of pooled, weighted\nover the best own-side model")
        g.set_title(f"{'cf'[row]}) {word.capitalize()}:\ngain")
        L.append(f"{words}: {n_cls} classes with >= 10 papers (left out: "
                 f"{', '.join(sorted(set(T[tag].alloy) - set(m.alloy))) or 'none'}); R2 inside cells at every k in {len(ok_cls)}: "
                 f"{', '.join(ok_cls)}")
        for arm, *_ in CURVES:
            s = m[m.arm == arm].groupby("k").r2.mean().reindex(KS)
            sc = mc[mc.arm == arm].groupby("k").r2c.mean().reindex(KS)
            scm = mc[mc.arm == arm].groupby("k").r2c.median().reindex(KS)
            L.append(f"  {arm:9s} R2 mean " + " ".join(f"{k}:{v:+.3f}" for k, v in s.items()) + " | R2c mean " +
                     " ".join(f"{k}:{v:+.3f}" for k, v in sc.items()) + " | R2c median " + " ".join(f"{k}:{v:+.3f}" for k, v in scm.items()))
        L.append("  gain in R2 (with the level) of pooled_w over the best own-side model: " +
                 "; ".join(f"k {k} {score.fmt_diff(r.mean_d_r2, r.fam_lo, r.fam_hi)}" for k, r in h.iterrows()))
        L.append("")
    for a in ax.ravel():
        a.yaxis.set_major_locator(plt.MaxNLocator(4))
    h_, l_ = ax[0, 0].get_legend_handles_labels()
    fig.legend(h_, l_, frameon=False, loc="lower center", ncol=2, columnspacing=1.5, handlelength=1.8,
               bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=(0, 0.115, 1, 1), h_pad=1.2, w_pad=0.6)
    fig.supxlabel("compounds known on the target (k)", fontsize=st.FS_LABEL, y=0.098)
    st.save(fig, "n_transfer")
    (RESULTS / "n_transfer_numbers.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))

    # SI: per class
    for tag in ("base", "family"):
        word, words = WORD[tag]
        m, fam = T[tag], F[tag]
        order = fam.loc[fam.index.isin(m.alloy)].rows.sort_values(ascending=False).index
        # drawn at the printed width (st.WIDTH), three panels a row; placed in inches: per row the two-line
        # class title (TH) above the axes (AH); x tick labels only under the lowest panel of a column; with empty slots
        # in the last row the legend and the note sit there, otherwise the note on top and the legend below
        nc = 3
        nr = int(np.ceil(len(order) / nc))
        empty = nc * nr - len(order)
        AH = 0.71 if nr > 3 else 1.15
        TH, GAP, LEFT, RIGHT, WS = 0.35, 0.09, 0.58, 0.1, 0.44
        TOP = 0.42 if fam.loc[order].few_papers.astype(bool).any() else 0.27      # room for the note (two lines or one)
        BOT = 0.62 if empty >= 2 else 1.2
        FH = TOP + nr * (TH + AH) + (nr - 1) * GAP + BOT
        AW = (st.WIDTH - LEFT - RIGHT - (nc - 1) * WS) / nc
        fig = plt.figure(figsize=(st.WIDTH, FH))
        axes = np.empty((nr, nc), dtype=object)
        for i in range(nr):
            for j in range(nc):
                top = TOP + i * (TH + AH + GAP) + TH
                axes[i, j] = fig.add_axes([(LEFT + j * (AW + WS)) / st.WIDTH, 1 - (top + AH) / FH, AW / st.WIDTH, AH / FH],
                                          sharex=axes[0, 0] if (i or j) else None)
        for axx, a in zip(axes.ravel(), order):
            for arm, col, mk, fill, lab in CURVES:
                s = m[(m.alloy == a) & (m.arm == arm)].copy()
                if s.empty:
                    continue
                s["x"] = [KS.index(k) for k in s.k]
                s = s.sort_values("x")
                axx.errorbar(s.x, s.r2, yerr=s.sd.fillna(0), color=col, marker=mk, ms=2.4, lw=1.0, capsize=1.2, elinewidth=0.6,
                             mfc="white" if fill == "none" else col, mec=col, label=lab)
                if arm == "pooled_w" and s.r2c.notna().any():
                    axx.plot(s.x, s.r2c, color=col, ls=":", marker="s", ms=2.6, mfc="white", lw=0.9, label="R2 inside cells (all classes, weighted)")
            axx.axhline(0, color="0.6", lw=0.5)
            f = fam.loc[a]
            axx.set_title(f"{a}" + (" *" if bool(f.few_papers) else "") + f"\n{int(f.rows):,} values, {int(f.papers)} papers",
                          fontsize=st.FS, fontweight="normal", loc="left", pad=3, linespacing=1.15)
            axx.set_xticks(range(len(KS)), KS, rotation=45, ha="right", rotation_mode="anchor")
            axx.yaxis.set_major_locator(plt.MaxNLocator(3))
            lo = np.nanmin(m[m.alloy == a][["r2", "r2c"]].to_numpy())
            axx.set_ylim(max(-0.6, lo - 0.05), max(0.7, np.nanmax(m[m.alloy == a].r2) + 0.05))
        for k_, axx in enumerate(axes.ravel()):
            i, j = divmod(k_, nc)
            lowest = i == nr - 1 or (i + 1) * nc + j >= len(order)
            axx.tick_params(axis="x", labelbottom=lowest)
            if k_ >= len(order):
                axx.set_visible(False)
        fig.supxlabel(f"compounds known on the {word} (k)", fontsize=st.FS_LABEL, y=(BOT - 0.5) / FH, va="bottom")
        fig.supylabel("R2 on held-out scaffolds (IP scale)", fontsize=st.FS_LABEL, x=0.02 / st.WIDTH, ha="left")
        hh, ll = axes[0, 0].get_legend_handles_labels()
        note = "Axis cut at -0.6. R2 inside cells only where the test rows hold >= 30 rows in cells."
        if fam.loc[order].few_papers.astype(bool).any():
            note = "* fewer than 10 papers: not in the means over the classes.\n" + note
        if empty >= 2:      # legend in the empty slots of the last row
            p = axes[nr - 1, nc - empty].get_position()
            fig.legend(hh, ll, frameon=False, loc="upper left", bbox_to_anchor=(p.x0 - 0.1 / st.WIDTH, p.y1 + 0.05 / FH), ncol=1,
                       handlelength=1.8, borderaxespad=0, borderpad=0, labelspacing=0.3)
        else:
            fig.legend(hh, ll, frameon=False, loc="lower center", ncol=2, columnspacing=1.2, handlelength=1.8,
                       bbox_to_anchor=(0.5, 0.02 / FH))
        fig.text(0.02 / st.WIDTH, 1 - 0.04 / FH, note, va="top", linespacing=1.25)
        st.save(fig, f"n_fewshot_sar_{tag}")

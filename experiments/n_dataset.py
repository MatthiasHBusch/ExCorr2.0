"""What is in the dataset (overview figure). The rows of
data.load() (all rows of the experiments, test papers included: this describes the dataset, not a training set).
The efficiency is shown AS PRINTED (column IE); for the histogram values at or below 0 are counted in the first bin
and values above 100 do not occur. No model is involved.

    python n_dataset.py   -> figs/n_dataset.png/.pdf, results/n_dataset_numbers.txt
"""
import numpy as np
import pandas as pd

import data
import rankm
from data import RESULTS

if __name__ == "__main__":
    import matplotlib.pyplot as plt
    import n_style as st
    SOURCES = [("ExCorr 1.0", st.BLUE, "ExCorr 1.0, rechecked and completed"), ("CORDATA", st.ORANGE, "CORDATA, read against the papers"),
               ("mined", st.GREY, "mined from papers (Gong et al., search)")]
    d = data.load()
    ie = d.IE.to_numpy(float)
    src = d.source_block.astype(str).map({"excorr_v1": "ExCorr 1.0", "excorr_added": "ExCorr 1.0", "cordata": "CORDATA"}).fillna("mined")
    metal = d.BaseMaterial.astype(str)
    big = [m for m in metal.value_counts().index if (metal == m).sum() >= 1000 and m != "other"]
    metal = metal.where(metal.isin(big), "other")
    # drawn at the width it is set at (n_style.WIDTH), type of n_style; the legend of the sources in its own row below a)
    fig = plt.figure(figsize=(st.WIDTH, 6.9))
    gs = fig.add_gridspec(3, 2, height_ratios=(1, 0.2, 1), hspace=0.32, wspace=0.55, left=0.105, right=0.975, top=0.955, bottom=0.135)
    ax = np.array([[fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1])], [fig.add_subplot(gs[2, 0]), fig.add_subplot(gs[2, 1])]])
    lax = fig.add_subplot(gs[1, :])
    lax.axis("off")

    def grid(a):
        a.yaxis.grid(True, color="#E6E6E6", lw=0.6)
        a.set_axisbelow(True)
        a.tick_params(length=0)

    a = ax[0, 0]
    order = big + ["other"]
    t = pd.crosstab(metal, src).reindex(order)[[k for k, _, _ in SOURCES]]
    sh = t.div(t.sum(1), axis=0) * 100
    yy = np.arange(len(order))[::-1]
    left = np.zeros(len(order))
    for k, col, lab in SOURCES:
        a.barh(yy, sh[k], left=left, height=0.62, color=col, edgecolor="white", lw=1.2, label=lab)
        left += sh[k].to_numpy()
    for y0, n in zip(yy, t.sum(1)):
        a.text(101.5, y0, f"{n:,}", va="center")
    a.text(101.5, yy[0] + 0.62, "values", va="bottom", color=st.MUTED)
    a.set_yticks(yy, order)
    a.set_xlim(0, 100)
    a.set_xticks([0, 50, 100])
    a.set_xlabel("share of the values\nof the metal (%)")
    a.tick_params(length=0)
    a.spines["left"].set_visible(False)
    h, lab = a.get_legend_handles_labels()
    lax.legend(h, lab, frameon=False, loc="center left", bbox_to_anchor=(-0.09, 0.32), ncol=2, handlelength=1.2,
               columnspacing=1.5)
    a.set_title("a) Base metal and source", pad=14)

    b = ax[0, 1]
    shown = np.clip(ie, 0, 100)
    b.hist(shown, bins=np.arange(0, 101, 2.5), color=st.BLUE, edgecolor="white", lw=0.3)
    med = float(np.median(ie))
    b.axvline(med, color=st.INK, lw=0.8, ls=(0, (4, 3)))
    top = b.get_ylim()[1]
    b.text(med - 2, top * 0.97, f"median {med:.0f}", ha="right", va="top")
    n0 = int((ie <= 0).sum())
    b.annotate(f"{n0:,} values\nat or below 0\n(counted in\nthe first bin)", xy=(1.5, (shown < 2.5).sum()), xytext=(9, top * 0.5),
               arrowprops={"arrowstyle": "-", "lw": 0.6, "color": st.MUTED})
    b.set_xlabel("inhibition efficiency as printed (%)")
    b.set_ylabel("values")
    b.set_xlim(0, 100)
    b.set_title("b) Inhibition efficiency")
    grid(b)

    c = ax[1, 0]
    per = pd.Series(rankm.paper_key(d).to_numpy()).groupby(d.compound.to_numpy()).nunique().clip(upper=5)
    share = per.value_counts(normalize=True).reindex([1, 2, 3, 4, 5]).fillna(0) * 100
    c.bar(range(5), share, width=0.62, color=st.BLUE)
    for x, v in zip(range(5), share):
        c.text(x, v + 1.2, f"{v:.0f} %", ha="center", va="bottom")
    c.set_xticks(range(5), ["1", "2", "3", "4", "5 or\nmore"])
    c.set_xlabel("papers that report the compound")
    c.set_ylabel(f"share of the {len(per):,}\ncompounds (%)")
    c.set_ylim(0, 95)
    c.set_title("c) Most compounds come\nfrom one paper")
    grid(c)

    e = ax[1, 1]
    year = pd.to_numeric(d.Year, errors="coerce")
    y0 = 1995
    yrs = np.arange(y0, int(year.max()) + 1)
    t = pd.crosstab(year, src).reindex(yrs, fill_value=0)
    bottom = np.zeros(len(yrs))
    for k, col, _ in SOURCES:
        e.bar(yrs, t[k], bottom=bottom, width=0.85, color=col)
        bottom += t[k].to_numpy()
    e.set_xticks([2000, 2010, 2020])
    e.set_xlabel(f"year of the paper ({int((year < y0).sum()):,} values\nbefore {y0} and {int(year.isna().sum())} without a year\nare not shown)")
    e.set_ylabel("values")
    e.set_title("d) Year of the paper")
    grid(e)
    st.save(fig, "n_dataset")
    L = [f"DATASET (n_dataset.py; rows of data.load(), build {data.build_id()}): {len(d):,} values, {d.compound.nunique():,} compounds, "
         f"median IE as printed {med:.1f} %, {n0:,} at or below 0 ({int((ie < 0).sum()):,} negative), {int((ie > data.IE_CAP).sum())} above "
         f"{data.IE_CAP:g} %; share of compounds from one paper {share.iloc[0]:.1f} %; {int((year < y0).sum())} values before {y0}, "
         f"{int(year.isna().sum())} without a year; per metal "
         + ", ".join(f"{m} {int(n):,}" for m, n in pd.crosstab(metal, src).sum(1).reindex(order).items())]
    (RESULTS / "n_dataset_numbers.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))

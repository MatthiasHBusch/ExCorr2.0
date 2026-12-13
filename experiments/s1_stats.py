"""The overview figure and tables of the dataset.

    python s1_stats.py

Every count says which rows it is on (Table 1 of the paper):
    value_ok          a valid value of any application class (v_common.table(); a fallback is used in builds
                      without the column)
    default_filter    value_ok, one compound dissolved in the test medium, on bare metal
    experiments       the rows of data.load(): default_filter without the rows that repeat values of another paper,
                      and whatever else data.load() leaves out (see data.py)
A compound is compound_key (fallback inchikey_skeleton), a paper rankm.paper_key, a scaffold group the merged
scaffold of data.py. The figure and the tables by metal, alloy, medium and method are on the experiment rows.

Writes, in data.RESULTS: s1_stats.json ({"experiments": ..., "default_filter": ..., "value_ok": ...}, the same
numbers on each level), s1_levels_by_block.csv (rows, papers, compounds per block on each level), s1_by_metal.csv,
s1_by_alloy.csv (alloy_family, else BaseMaterial; the column name says which), s1_by_medium.csv, s1_by_method.csv,
s1_stats.txt; and figs/s1_overview.png/.pdf next to the results folder.
"""
# The statistics of the efficiency describe the values AS PRINTED (column IE, not capped,
# not clipped; accelerators negative), on every level: prep() sets y = IE, not the model target of data.load().
# The figure is written as figs/n_s1_overview.
import json

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import data  # noqa: E402
import rankm  # noqa: E402
import v_common  # noqa: E402
from data import RESULTS, load  # noqa: E402

FIGS = RESULTS.parent / "figs"
BLOCKS = {"excorr_v1": ("ExCorr 1.0 (rechecked)", "#4C72B0"), "excorr_added": ("added from the ExCorr 1.0 papers", "#64B5CD"),
          "cordata": ("CORDATA (rechecked)", "#55A868"), "mined": ("mined (Gong papers)", "#C44E52"),
          "mined_search": ("mined (literature search)", "#DD8452")}


def prep(f):
    f["block"] = f.source_block.astype(str)
    f["metal"] = f.BaseMaterial.astype(str)
    f["year"] = pd.to_numeric(f.Year.astype(str), errors="coerce")
    f["paper"] = rankm.paper_key(f)        # DOI, else the reference string, else one group per block
    f["y"] = pd.to_numeric(f.IE, errors="coerce")      # the efficiency as printed
    return f


d = prep(load())
ALLOY = v_common.alloy_col(d)
tab = v_common.table()
SC = {s: data.scaffolds(s) for s in tab.flat_SMILES.dropna().unique()}      # stereo-free scaffolds


def level(mask):
    f = prep(tab[mask].copy())
    f["compound"] = f.ckey
    f["scaffold_smiles"] = f.flat_SMILES.map(lambda s: SC.get(s, ("", ""))[0])
    f["scaffold"] = data.merge_groups(f.scaffold_smiles, f.compound)
    return f


LEVELS = {"experiments": d, "default_filter": level(tab.dflt), "value_ok": level(tab.vok)}


def describe(f):
    per_c = f.groupby("compound").agg(rows=("y", "size"), metals=("metal", "nunique"), papers=("paper", "nunique"))
    per_s = f.groupby("scaffold").agg(papers=("paper", "nunique"), compounds=("compound", "nunique"))
    return {
        "rows": len(f), "compounds": int(f.compound.nunique()), "structures_isomeric_smiles": int(f.isomeric_SMILES.nunique()),
        "structures_stereo_free": int(f.flat_SMILES.nunique()),
        "scaffolds": int(f.scaffold_smiles.nunique()), "scaffold_groups": int(f.scaffold.nunique()),
        "papers": int(f.paper.nunique()), "papers_with_doi": int(f.paper[~f.paper.str.startswith(("ref:", "noref:"))].nunique()),
        "rows_without_doi": int(f.paper.str.startswith(("ref:", "noref:")).sum()),
        "rows_by_block": f.block.value_counts().to_dict(), "papers_by_block": f.groupby("block").paper.nunique().to_dict(),
        "compounds_by_block": f.groupby("block").compound.nunique().to_dict(),
        "rows_by_metal": f.metal.value_counts().to_dict(),
        "application": f.application.astype(str).value_counts().to_dict() if "application" in f else {},
        "ie_median": float(f.y.median()), "ie_mean": float(f.y.mean()), "ie_sd": float(f.y.std()),
        "ie_share_above_90": float((f.y > 90).mean()), "ie_share_below_50": float((f.y < 50).mean()),
        "ie_negative_as_printed": int((f.IE < 0).sum()), "ie_below_minus_100": int((f.IE < -100).sum()),
        "share_rows_Fe": float((f.metal == "Fe").mean()),
        "share_rows_acid": float(f.medium_family.astype(str).isin(["HCl", "H2SO4", "HNO3", "H3PO4"]).mean()),
        "share_rows_HCl": float((f.medium_family.astype(str) == "HCl").mean()),
        "largest_paper_rows": int(f.paper.value_counts().iloc[0]), "rows_per_paper_median": float(f.paper.value_counts().median()),
        "year_min": int(f.year.min()), "year_max": int(f.year.max()), "year_median": float(f.year.median()),
        "rows_per_compound_median": float(per_c.rows.median()),
        "compounds_one_paper": float((per_c.papers == 1).mean()), "compounds_two_or_more_metals": int((per_c.metals >= 2).sum()),
        "scaffolds_one_paper": float((per_s.papers == 1).mean()), "scaffolds_one_compound": float((per_s.compounds == 1).mean()),
        "temperature_C_median": float(f.Temperatue_Celsius.median()),
        "temperature_share_20_30": float(f.Temperatue_Celsius.between(20, 30).mean()),
        "conc_mM_median": float(f.conc_mM.median()), "conc_mM_q05": float(f.conc_mM.quantile(0.05)),
        "conc_mM_q95": float(f.conc_mM.quantile(0.95)), "rows_without_mM": int(f.conc_mM.isna().sum()),
    }


stats = {"definitions": {"levels": tab.attrs["levels"], "experiments": "rows of data.load()", "alloy column of the tables": ALLOY,
                         "state": v_common.run_state()}}
for k, f in LEVELS.items():
    stats[k] = describe(f)
    if ALLOY in f:
        stats[k]["alloy_classes"] = int(f[ALLOY].nunique())
RESULTS.mkdir(parents=True, exist_ok=True)
FIGS.mkdir(parents=True, exist_ok=True)
(RESULTS / "s1_stats.json").write_text(json.dumps(stats, indent=1, default=str), encoding="utf-8")
lb = pd.concat({k: f.groupby("block").agg(rows=("y", "size"), papers=("paper", "nunique"), compounds=("compound", "nunique"),
                                          ie_median=("y", "median")) for k, f in LEVELS.items()}, axis=1)
lb.loc["all"] = [len(LEVELS[k]) if c == "rows" else (LEVELS[k][c[:-1] if c != "ie_median" else "y"].nunique() if c != "ie_median"
                 else LEVELS[k].y.median()) for k, c in lb.columns]
lb.to_csv(RESULTS / "s1_levels_by_block.csv")
print(lb.to_string())


def counts(col):
    g = d.groupby(col, observed=True)
    t = g.agg(rows=("y", "size"), compounds=("compound", "nunique"), scaffolds=("scaffold", "nunique"),
              papers=("paper", "nunique"), ie_median=("y", "median"), ie_q25=("y", lambda v: v.quantile(0.25)),
              ie_q75=("y", lambda v: v.quantile(0.75)))
    return t.sort_values("rows", ascending=False)


by_metal, by_alloy = counts("metal"), counts(d[ALLOY].astype(str).rename(ALLOY))
by_medium, by_method = counts(d.medium_family.astype(str)), counts(d.Method.astype(str))
for t, name in ((by_metal, "metal"), (by_alloy, "alloy"), (by_medium, "medium"), (by_method, "method")):
    t.round(1).to_csv(RESULTS / f"s1_by_{name}.csv")
lines = [f"levels: {tab.attrs['levels']}"]
for k in LEVELS:
    s = stats[k]
    lines.append(f"[{k}] {s['rows']} values, {s['papers']} papers ({s['papers_with_doi']} with a DOI), {s['compounds']} compounds, "
                 f"{s['structures_stereo_free']} structures counted without stereo marks ({s['structures_isomeric_smiles']} with the stereo forms apart), {s['scaffold_groups']} scaffold groups; IE median {s['ie_median']:.0f}; "
                 f"{100 * s['share_rows_Fe']:.0f} % on iron, {100 * s['share_rows_HCl']:.0f} % in HCl; negative IE as printed {s['ie_negative_as_printed']}")
v_common.write_text("s1_stats.txt", lines)

# ---------------------------------------------------------------- figure (experiment rows)
metals = [m for m in d.metal.value_counts().index if m != "other"] + (["other"] if (d.metal == "other").any() else [])
per_c = d.groupby("compound").agg(rows=("y", "size"), families=(ALLOY, "nunique"), metals=("metal", "nunique"),
                                  papers=("paper", "nunique"))
# Type sizes as in n_style.py (this script does not import n_style): FS 9.0 ticks and text in the plot,
# FS_LABEL 9.5 axis labels, FS_TITLE 10.0 panel titles, LEGEND 9.0 legends; drawn at the printed width (6.3 in,
# n_style.WIDTH), so pt as drawn are pt in print.
FS, FS_LABEL, FS_TITLE, LEGEND = 9.0, 9.5, 10.0, 9.0
plt.rcParams.update({"font.size": FS, "axes.labelsize": FS_LABEL, "xtick.labelsize": FS, "ytick.labelsize": FS,
                     "legend.fontsize": LEGEND, "legend.title_fontsize": LEGEND, "axes.titlesize": FS_TITLE,
                     "axes.titleweight": "bold", "axes.titlelocation": "left", "axes.spines.top": False,
                     "axes.spines.right": False, "pdf.fonttype": 42})
# the eight panels a-h in four rows, a b / c d / e f / g h, placed in inches (each panel keeps room for its own
# category labels; bar charts at one pitch per category); the legend of the sources (panels a and f) runs across the
# top; ax[i, j] keeps the panel order of before
from matplotlib.ticker import FixedLocator, NullFormatter  # noqa: E402
FW, PITCH, ROWGAP = 6.3, 0.127, 0.62     # ROWGAP: x tick labels, axis label and the next panel title
H1, H2, H3, H4 = 18 * PITCH, 14 * PITCH, 8 * PITCH, 1.12
R1 = 0.6                                 # top of the axes of each row (inches from the upper edge)
R2 = R1 + H1 + ROWGAP
R3 = R2 + H2 + ROWGAP
R4 = R3 + H3 + ROWGAP
FH = R4 + H4 + 0.42
# per panel: left, right, top, height (inches, top measured from the upper edge); BLOCK: left edge of the panel with
# its category labels (where the title starts)
POS = {"a": (0.47, 1.9, R1, H1), "b": (4.55, 5.9, R1, H1),
       "c": (0.68, 2.95, R2, H2), "d": (4.6, 6.15, R2, H2),
       "e": (2.66, 3.55, R3, H3), "f": (4.25, 6.2, R3, H3),
       "g": (0.68, 2.95, R4, H4), "h": (4.05, 6.2, R4, H4)}
BLOCK = {"a": 0.02, "b": 3.2, "c": 0.02, "d": 3.2, "e": 0.02, "f": 3.75, "g": 0.02, "h": 3.45}
fig = plt.figure(figsize=(FW, FH))
ax = np.empty((2, 4), dtype=object)
for n, k in enumerate("abcdefgh"):
    l_, r_, t_, h_ = POS[k]
    ax[n // 4, n % 4] = fig.add_axes([l_ / FW, 1 - (t_ + h_) / FH, (r_ - l_) / FW, h_ / FH])


def title(a, k, text):
    """Bold panel title, left-aligned with the left edge of the panel's block (category labels included)."""
    l_, r_ = POS[k][:2]
    a.set_title(f"{k}) {text}", x=(BLOCK[k] - l_) / (r_ - l_), pad=5)


def plain_log(a, ticks=(1e3, 1e4, 1e5)):
    """Log axis with plain labels (1,000, 10,000, ...) instead of powers of ten."""
    lo, hi = a.get_xlim()
    tk = [t for t in ticks if lo <= t <= hi]
    a.xaxis.set_major_locator(FixedLocator(tk))
    a.set_xticklabels([f"{int(t):,}" for t in tk])
    a.xaxis.set_minor_formatter(NullFormatter())


def bar_ylim(a, n, extra=0):
    """Categories at one pitch: the axis holds exactly n (+ extra) rows."""
    a.set_ylim(-0.5, n - 0.5 + extra)


blue = "#4C72B0"

# a: base metal: where the values come from (shares), with the counts as labels
a = ax[0, 0]
t = d.groupby(["metal", "block"]).size().unstack(fill_value=0).reindex(metals[::-1])
share = t.div(t.sum(1), axis=0) * 100
left = np.zeros(len(t))
for b, (lab, col) in BLOCKS.items():
    if b not in share:
        continue
    a.barh(t.index, share[b], left=left, color=col, label=lab, height=0.7)
    left += share[b].to_numpy()
for i, m in enumerate(t.index):
    a.text(103, i, f"{by_metal.rows[m]:,} / {by_metal.compounds[m]:,}", va="center")
a.text(103, len(t), "values / compounds", va="center", color="#444444")
bar_ylim(a, len(t), extra=1)
a.set_xlim(0, 100)
a.set_xticks([0, 50, 100])
a.spines["right"].set_visible(False)
a.set_xlabel("share of the values by source (%)", x=(1.45 - POS["a"][0]) / (POS["a"][1] - POS["a"][0]))
title(a, "a", "Base metal and source")
a.tick_params(axis="y", pad=2)
src_legend = a.get_legend_handles_labels()

# b: alloy classes
a = ax[0, 1]
t = by_alloy.head(18).iloc[::-1]
a.barh(t.index, t.rows, color=blue, height=0.7)
for i, (n, c) in enumerate(zip(t.rows, t.compounds)):
    a.text(n * 1.1, i, f"{c:,}", va="center")
a.set_xscale("log")
a.set_xlim(200, 1.2e5)
plain_log(a, ticks=(1e3, 1e4))
bar_ylim(a, len(t))
a.set_xlabel("values (log scale); label: compounds", x=(4.8 - POS["b"][0]) / (POS["b"][1] - POS["b"][0]))
title(a, "b", f"{ALLOY.replace('_', ' ')} (18 largest)")

# c: inhibition efficiency, all rows and per base metal
a = ax[0, 2]
a.hist(d.y, bins=np.arange(0, 101, 2.5), color="0.75", label="all")
a.set_xlabel("inhibition efficiency (%)")
a.set_ylabel("values")
a.set_ylim(0, a.get_ylim()[1] * 1.45)          # headroom: the inset stays above the bars
title(a, "c", "Inhibition efficiency")
a2 = a.inset_axes([0.15, 0.6, 0.5, 0.38])
big = [m for m in metals if by_metal.rows[m] >= 1000]
a2.boxplot([d.y[d.metal == m] for m in big], vert=False, widths=0.6, showfliers=False, medianprops={"color": "#C44E52"})
a2.set_yticks(range(1, len(big) + 1), big)
a2.set_xlim(0, 100)
a2.set_xticks([0, 50, 100])
a2.tick_params(pad=1.5)
a2.invert_yaxis()

# d: medium (the 13 largest families; the rest together)
a = ax[0, 3]
named = by_medium.drop(index=["other", "(none)"], errors="ignore")
rest = len(d) - named.rows.head(13).sum()
t = pd.concat([named.rows.head(13), pd.Series({f"other ({len(by_medium) - 13} more)": rest})]).iloc[::-1]
a.barh(t.index, t.to_numpy(), color=blue, height=0.7)
a.set_xscale("log")
plain_log(a)
bar_ylim(a, len(t))
a.set_xlabel("values (log scale)")
title(a, "d", "Corrosive medium")

# e: method (methods with fewer than 250 values go into "other")
a = ax[1, 0]
r = by_method.rows
small = r[(r < 250) | r.index.isin(["other", "(none)"])]
t = pd.concat([r.drop(small.index), pd.Series({"other": small.sum()})]).iloc[::-1]
a.barh(t.index, t.to_numpy(), color=blue, height=0.7)
a.set_xscale("log")
plain_log(a)
bar_ylim(a, len(t))
a.set_xlabel("values (log scale)")
title(a, "e", "Measurement method")

# f: year of the paper, by block
a = ax[1, 1]
yrs = np.arange(int(max(1975, d.year.min())), int(d.year.max()) + 1)
t = d.groupby(["year", "block"]).size().unstack(fill_value=0).reindex(yrs, fill_value=0)
bottom = np.zeros(len(t))
for b, (lab, col) in BLOCKS.items():
    if b not in t:
        continue
    a.bar(t.index, t[b], bottom=bottom, color=col, width=0.9)
    bottom += t[b].to_numpy()
a.set_xlabel("year of the paper")
a.set_ylabel("values")
a.set_xlim(yrs[0] - 1, yrs[-1] + 1)
a.text(0.02, 0.98, f"not shown: {int((d.year < yrs[0]).sum())} values\nbefore {yrs[0]}, {int(d.year.isna().sum())} without\na year",
       transform=a.transAxes, va="top", linespacing=1.2)
title(a, "f", "Publication year")

# g: inhibitor concentration and temperature
a = ax[1, 2]
a.hist(np.log10(d.conc_mM[d.conc_mM > 0]), bins=60, color=blue)
a.set_xlabel("inhibitor concentration, log10(mM)")
a.set_ylabel("values")
a.set_xlim(-4, 3)
a.set_ylim(0, a.get_ylim()[1] * 1.35)
title(a, "g", "Concentration and temperature")
a2 = a.inset_axes([0.05, 0.56, 0.3, 0.27])
a2.hist(d.Temperatue_Celsius.dropna().clip(0, 100), bins=np.arange(0, 101, 5), color="0.6")
a2.set_title("temperature (°C)", fontsize=FS, fontweight="normal", pad=2)
a2.set_xticks([0, 100])
a2.tick_params(pad=1.5)
a2.set_yticks([])

# h: how often is a compound measured elsewhere
a = ax[1, 3]
lab = ["1", "2", "3", "4", "5+"]
for k, (col, name, colr) in enumerate((("papers", "papers", blue), ("families", ALLOY.replace("_", " "), "#55A868"),
                                       ("metals", "base metals", "#C44E52"))):
    v = per_c[col].clip(upper=5).value_counts().reindex(range(1, 6), fill_value=0) / len(per_c) * 100
    a.bar(np.arange(5) + (k - 1) * 0.27, v, width=0.26, color=colr, label=name)
a.set_xticks(range(5), lab)
a.set_xlabel("a compound appears in ... of them")
a.set_ylabel("% of compounds")
title(a, "h", "Reuse of compounds")
a.legend(frameon=False, loc="upper right", borderaxespad=0.1, handlelength=1.0, labelspacing=0.25)

# the sources of panels a and f, across the top
fig.legend(*src_legend, frameon=False, loc="upper left", bbox_to_anchor=(0.02 / FW, 1 - 0.03 / FH), ncol=3,
           borderaxespad=0, borderpad=0, handlelength=1.2, labelspacing=0.25, columnspacing=1.2)

for ext in ("png", "pdf"):
    fig.savefig(FIGS / f"n_s1_overview.{ext}", dpi=300)
print(FIGS / "n_s1_overview.png")

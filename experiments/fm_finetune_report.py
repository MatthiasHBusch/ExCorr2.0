"""The alloy scenarios, tree arms and network arms on one fixed test set per alloy.

    python fm_finetune_report.py
    python fm_finetune_report.py --plot [DIR]   (figure only, from the CSVs below in DIR, default results/)

Reads cache/fm_fewshot_sar_family (fm_fewshot.py --model sar --by alloy_family: own, pooled, pooled_w) and cache/fm_finetune (fm_finetune.py: zero,
ft:<recipe>, joint per encoder). Rules that keep the numbers comparable:

- Test rows of an alloy: its rows of the held-out scaffold folds. A fold with fewer than k compounds left has no
  cell for that k; its "all" cell stands in (the model with at most k compounds).
- Only rows that every arm of every repetition predicts at every k are scored (`own` has no prediction where the
  support had fewer than 5 rows). So all arms, all k and all repetitions of an alloy share one test set; its size
  and its share of the alloy's rows are in the table.
- The fine-tuning recipe is chosen per encoder on the development alloys (six small families that are not among
  the 16 evaluated ones): the recipe with the best mean R2 over development alloys and k. The 16 evaluated alloys
  play no part in the choice.
- Averages over alloys give every alloy one vote ("macro"); the row-weighted mean is printed next to it, because
  mild steel alone has 45 % of the rows.

Writes results/fm_finetune_runs.csv (alloy, rep, k, arm), results/fm_finetune.csv (mean over repetitions),
results/fm_finetune_summary.csv (mean over the 16 alloys), results/fm_finetune_recipes.csv (development alloys)
and figs/n_finetune.png/.pdf.
"""
# Target IP (d.y), development rows (fm_fewshot / fm_finetune run on
# them; rows outside are not in the prediction files), tree arms read from cache/fm_fewshot_sar_family (the cells of
# --model sar --by alloy_family); R2 / MAE / Spearman on the IP scale.
import re
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from data import CACHE, RESULTS, load  # noqa: E402
from models import scores  # noqa: E402
from scen import LABELS  # noqa: E402

HERE = Path(__file__).resolve().parent
ALLOYS = ["mild steel", "carbon steel", "copper", "pipeline / OCTG steel", "aluminium", "steel (other)", "iron",
          "stainless steel", "zinc", "brass", "Al 1xxx", "Al 6xxx", "Al alloy (other)", "Al 2xxx", "magnesium", "Mg AZ31"]
DEV = ["Ni", "reinforcing steel", "Al 5xxx", "bronze", "Mg ZE41", "Mg AZ91"]
ENCS = ["dmpnn", "mlp", "mlp_sar"]
import reps as _reps  # noqa: E402
REPS = list(range(_reps.N_REPS_FT))       # 10 repetitions; the tree arms use the same reps 0-9
def draw(summ, ev, EVAL, best, names):
    """Figure (drawn at the printed width, 6.3 in; type of n_style): top, mean curves (left: R2, right: MAE)
    and the legend below them; then one panel per alloy family, three per row, for the network chosen on the
    development alloys. Positions in inches."""
    from matplotlib.ticker import FuncFormatter, MaxNLocator
    show = ["lgbm own", "lgbm pooled", "lgbm pooled_w", f"{best} zero", f"{best} fine-tuned", f"{best} joint"]
    col = {"lgbm own": "#b5651d", "lgbm pooled": "#1f77b4", "lgbm pooled_w": "#2ca02c", f"{best} zero": "0.4",
           f"{best} fine-tuned": "#d62728", f"{best} joint": "#9467bd"}
    net = {"mlp": "MLP (full description)", "mlp_sar": "MLP (compact description)", "dmpnn": "D-MPNN (graph)"}[best]
    names = dict(names)
    names.update({f"{best} zero": f"{net}, all other alloys (zero-shot)", f"{best} fine-tuned": f"{net}, pretrained + fine-tuned on support",
                  f"{best} joint": f"{net}, trained on all alloys + support"})
    # type sizes of n_style (not imported here): FS 9.0 ticks and text, FS_LABEL 9.5 axis labels, LEGEND 9.0
    FS, FS_LABEL, LEGEND = 9.0, 9.5, 9.0
    plt.rcParams.update({"font.size": FS, "axes.labelsize": FS_LABEL, "xtick.labelsize": FS, "ytick.labelsize": FS,
                         "legend.fontsize": LEGEND, "legend.title_fontsize": LEGEND, "axes.titlesize": FS,
                         "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
    plain = FuncFormatter(lambda v, _: f"{v:g}".replace("-", "−"))
    order = [a for a in EVAL if a in set(ev.alloy)]
    NC = 3                                                               # three family panels per row
    nrow = -(-len(order) // NC)
    # vertical layout (in, from the top): margin, mean panels, their ticks and x label, legend, family rows, bottom ticks
    W, TOP, H_MEAN, X_MEAN, H_LEG, H_TIT, H_FAM, BOT = 6.3, 0.06, 1.1, 0.48, 0.8, 0.39, 0.64, 0.45
    H = TOP + H_MEAN + X_MEAN + H_LEG + nrow * (H_TIT + H_FAM) + BOT
    fig = plt.figure(figsize=(W, H))

    def box(x, y_top, w, h):                                             # inches from the left / from the top
        return fig.add_axes([x / W, 1 - (y_top + h) / H, w / W, h / H])

    x_of = {k: i for i, k in enumerate(LABELS)}
    L0, R0, GAP = 1.0, 0.08, 1.0                                        # mean panels: left margin, right margin, gap
    wm = (W - L0 - R0 - GAP) / 2
    y = TOP
    for j, (colname, lab) in enumerate((("r2_macro", f"R², mean over\nthe {len(EVAL)} alloy\nfamilies"),
                                        ("mae_macro", f"MAE (IP), mean\nover the {len(EVAL)}\nfamilies"))):
        ax = box(L0 + j * (wm + GAP), y, wm, H_MEAN)
        for arm in show:
            s = summ[summ.arm == arm].sort_values("k")
            if arm.endswith("zero"):
                ax.axhline(s[colname].iloc[0], color=col[arm], lw=1, ls="--", label=names[arm])
            else:
                ax.plot([x_of[k] for k in s.k], s[colname], color=col[arm], marker="o", ms=3, lw=1.3, label=names[arm])
        ax.set_xticks(range(len(LABELS)), LABELS)
        ax.set_ylabel(lab)
        ax.yaxis.set_major_locator(MaxNLocator(4))
        ax.yaxis.set_major_formatter(plain)
        if colname == "r2_macro":
            ax.axhline(0, color="0.7", lw=0.6)
    fig.text(0.5 * (L0 + W - R0) / W, 1 - (y + H_MEAN + X_MEAN - 0.08) / H, "compounds measured on the target alloy (k)",
             ha="center", va="bottom", fontsize=FS_LABEL)
    y += H_MEAN + X_MEAN
    # legend: one block per model family (title = the model), the shared note above
    h, l = ax.get_legend_handles_labels()
    lab_of = dict(zip(l, h))
    fig.text(0.5, 1 - (y + 0.04) / H, "same test rows for every arm and k", ha="center", va="top", fontsize=LEGEND)
    for j, (title, arms) in enumerate((("LightGBM", show[:3]), (net, show[3:]))):
        lg = fig.legend([lab_of[names[a]] for a in arms], [names[a].split(", ", 1)[1] for a in arms], title=title,
                        loc="upper left", bbox_to_anchor=((0.55 + j * 3.05) / W, 1 - (y + 0.2) / H), frameon=False,
                        handlelength=2.0, borderaxespad=0, borderpad=0, labelspacing=0.25)
        lg._legend_box.align = "left"
    y += H_LEG
    # families
    LF, RF, GF = 0.62, 0.08, 0.5                                         # left margin (shared y label), right, gap
    wf = (W - LF - RF - (NC - 1) * GF) / NC
    for i, a in enumerate(order):
        r_, c_ = divmod(i, NC)
        ax = box(LF + c_ * (wf + GF), y + r_ * (H_TIT + H_FAM) + H_TIT, wf, H_FAM)
        t = ev[ev.alloy == a]
        for arm in show:
            s = t[t.arm == arm].sort_values("k")
            if arm.endswith("zero"):
                ax.axhline(s.r2.iloc[0], color=col[arm], lw=0.9, ls="--")
            else:
                ax.errorbar([x_of[k] for k in s.k], s.r2, yerr=s.sd.fillna(0), color=col[arm], marker="o", ms=1.8, lw=0.9,
                            capsize=1.0, elinewidth=0.6)
        ax.axhline(0, color="0.7", lw=0.6)
        ax.set_title(f"{a}\n(n test {int(t.n_test.iloc[0]):,})", fontsize=FS, loc="left", pad=3, linespacing=1.0)
        ax.set_xticks(range(len(LABELS)))
        last = i + NC >= len(order)                                      # tick labels only under the lowest panel of a column
        ax.set_xticklabels(LABELS if last else [], rotation=90)
        if not last:
            ax.tick_params(axis="x", length=2)                           # short marks: room for the title below
        ax.set_xlim(-0.5, len(LABELS) - 0.5)
        ax.set_ylim(max(-0.6, t.r2.min() - 0.05), max(0.7, t.r2.max() + 0.05))
        ax.yaxis.set_major_locator(MaxNLocator(nbins=3, steps=[2.5, 5, 10]))
        ax.yaxis.set_major_formatter(plain)
        if last:
            ax.set_xlabel("k", labelpad=1)
    y_mid = y + 0.5 * nrow * (H_TIT + H_FAM) + 0.5 * H_TIT
    fig.text(0.04 / W, 1 - y_mid / H, "R² on held-out scaffolds", rotation=90, ha="left", va="center", fontsize=FS_LABEL)
    for ext in ("png", "pdf"):
        (RESULTS.parent / "figs").mkdir(exist_ok=True)
        fig.savefig(RESULTS.parent / "figs" / f"n_finetune.{ext}", dpi=300)
    print("\nfigure: figs/n_finetune.png, network shown:", best)


def eval_arms(m, choice, EVAL):
    """The evaluated alloys and arms of the figure; the fine-tuned arm is the recipe chosen per encoder."""
    ev = m[m.alloy.isin(EVAL)].copy()
    arms = ["lgbm own", "lgbm pooled", "lgbm pooled_w"]
    for e in ENCS:
        if e in choice:
            ev.loc[ev.arm == f"{e} {choice[e]}", "arm"] = f"{e} fine-tuned"
            arms += [f"{e} zero", f"{e} fine-tuned", f"{e} joint"]
    return ev[ev.arm.isin(arms)], arms


NAMES0 = {"lgbm own": "LightGBM, this alloy only", "lgbm pooled": "LightGBM, all alloys + support",
          "lgbm pooled_w": "LightGBM, all alloys + support, weighted"}

if "--plot" in sys.argv:
    # redraw only: from the CSVs this script wrote, in the folder given (default results/); no cache read
    _src = Path(sys.argv[sys.argv.index("--plot") + 1]) if len(sys.argv) > sys.argv.index("--plot") + 1 else RESULTS
    m = pd.read_csv(_src / "fm_finetune.csv", dtype={"k": str})
    m["k"] = pd.Categorical(m.k, LABELS, ordered=True)
    rec = pd.read_csv(_src / "fm_finetune_recipes.csv")
    choice = {e: g.sort_values("r2").recipe.iloc[-1] for e, g in rec.groupby("enc")}
    devs = m[m.alloy.isin(DEV)].copy()
    _fam = pd.read_csv(_src / "fm_fewshot_sar_family_families.csv").set_index("alloy")
    EVAL = [a for a in ALLOYS if a in _fam.index and not bool(_fam.few_papers[a])]
    ev, arms = eval_arms(m, choice, EVAL)
    summ = pd.read_csv(_src / "fm_finetune_summary.csv", dtype={"k": str})
    summ["k"] = pd.Categorical(summ.k, LABELS, ordered=True)
    best = max((e for e in ENCS if e in choice), key=lambda e: devs[devs.arm == f"{e} {choice[e]}"].r2.mean())
    print(f"--plot from {_src}: recipes {choice}; network shown {best}; {len(EVAL)} evaluated families")
    draw(summ, ev, EVAL, best, NAMES0)
    raise SystemExit(0)


import split as _ts  # noqa: E402
_ff = CACHE / "fm_finetune"
if not (_ff.exists() and any(_ff.glob("*__rep*.parquet"))):
    raise SystemExit(f"fm_finetune_report.py: no files in {_ff}. They come from the cluster cells "
                     "cluster/cells_final_finetune_cpu.txt / _gpu.txt (after net_tune.py --pick); fetch them first.")
d = load()
d = d[_ts.masks(d)["dev"]].set_index("sample_id")         # fm_finetune.py / fm_fewshot.py run on the development rows
slug = lambda a: re.sub(r"[^A-Za-z0-9]+", "_", a)  # noqa: E731


def wide(f, prefix):
    """One file -> rows = test sample, columns = (k, arm); the "all" cell of a fold stands in for a missing k."""
    r = pd.read_parquet(f).drop_duplicates(["sample_id", "k", "arm"])
    full = r[r.k == "all"]
    parts = [r[r.k == "0"]]
    for k in LABELS[1:]:
        cur = r[r.k == k]
        if k != "all":
            have = set(zip(cur.fold, cur.arm))
            cur = pd.concat([cur, full[[(a, b) not in have for a, b in zip(full.fold, full.arm)]].assign(k=k)])
        parts.append(cur)
    r = pd.concat(parts)
    r["arm"] = prefix + r.arm.replace({"zero": "pooled" if prefix == "lgbm " else "zero"})
    return r.pivot(index="sample_id", columns=["k", "arm"], values="pred")


def collect(alloy):
    """{rep: wide frame over all sources} for the repetitions where every source is there, and the sources used."""
    out, used = {}, None
    for rep in REPS:
        parts, names = [], []
        f = CACHE / "fm_fewshot_sar_family" / f"{slug(alloy)}__rep{rep}.parquet"
        if f.exists():
            parts.append(wide(f, "lgbm "))
            names.append("lgbm")
        for e in ENCS:
            f = CACHE / "fm_finetune" / f"{slug(alloy)}__{e}__rep{rep}.parquet"
            if f.exists():
                parts.append(wide(f, e + " "))
                names.append(e)
        if parts and (used is None or names == used):
            out[rep], used = pd.concat(parts, axis=1), names
    return out, used


def score(alloy):
    """Rows of (alloy, rep, k, arm, n_test, r2, mae) on the alloy's fixed test set."""
    w, used = collect(alloy)
    if not w:          # every alloy of ALLOYS + DEV has cells in the final run
        raise SystemExit(f"fm_finetune_report: {alloy}: no repetition with the tree run and a network run")
    # no silent undercount: every repetition with the tree run and all three encoders
    if used != ["lgbm"] + ENCS:
        raise SystemExit(f"fm_finetune_report: {alloy}: sources {used}, expected {['lgbm'] + ENCS}")
    _reps.expect(w, len(REPS), f"fm_finetune_report: {alloy}")
    k0 = {rep: t.loc[:, t.columns.get_level_values(0) == "0"] for rep, t in w.items()}
    ks = {rep: t.loc[:, t.columns.get_level_values(0) != "0"] for rep, t in w.items()}
    keep = None
    for rep in w:                                        # rows covered by every arm at every k, in every repetition
        ok = set(ks[rep].dropna().index) & set(k0[rep].dropna().index)
        keep = ok if keep is None else keep & ok
    keep = sorted(keep)
    n_all = int((d.alloy_family.astype(str) == alloy).sum())
    y = d.y.loc[keep].to_numpy()
    rows = []
    for rep, t in w.items():
        t = t.loc[keep]
        for (k, arm) in t.columns:
            s = scores(y, t[(k, arm)].to_numpy())
            rows.append({"alloy": alloy, "rep": rep, "k": k, "arm": arm, "n_test": len(keep), "share_of_rows": len(keep) / n_all,
                         "r2": s["r2"], "mae": s["mae"]})
    return rows, used


runs, sources = [], {}
for a in ALLOYS + DEV:
    r, used = score(a)
    runs += r
    sources[a] = used
runs = pd.DataFrame(runs)
if runs.empty:
    raise SystemExit("fm_finetune_report.py: files found, but no alloy has the tree run and a network run for the same repetitions")
runs["k"] = pd.Categorical(runs.k, LABELS, ordered=True)
runs.to_csv(RESULTS / "fm_finetune_runs.csv", index=False)
m = runs.groupby(["alloy", "k", "arm"], observed=True).agg(r2=("r2", "mean"), sd=("r2", "std"), mae=("mae", "mean"), reps=("rep", "nunique"),
                                                         n_test=("n_test", "first"), share=("share_of_rows", "first")).reset_index()
m.to_csv(RESULTS / "fm_finetune.csv", index=False)
pd.set_option("display.width", 250)
print("test set per alloy (rows scored, share of the alloy's rows, sources):")
for a in ALLOYS + DEV:
    t = m[m.alloy == a]
    if len(t):
        print(f"  {a:24s} {int(t.n_test.iloc[0]):6d}  {t.share.iloc[0]:.3f}  reps {int(t.reps.max())}  {sources[a]}")

# ---- recipe choice on the development alloys
dev = m[m.alloy.isin(DEV) & m.arm.str.contains(" ft:")].copy()
choice = {}
if len(dev):
    dev["enc"], dev["recipe"] = dev.arm.str.split(" ").str[0], dev.arm.str.split(" ").str[1]
    rec = dev.groupby(["enc", "recipe"]).agg(r2=("r2", "mean"), mae=("mae", "mean"), cells=("r2", "size")).reset_index()
    rec.to_csv(RESULTS / "fm_finetune_recipes.csv", index=False)
    print("\nfine-tuning recipes on the development alloys (mean over alloys and k):")
    print(rec.pivot(index="recipe", columns="enc", values="r2").round(3).to_string())
    print(rec.pivot(index="recipe", columns="enc", values="mae").round(2).to_string())
    choice = {e: g.sort_values("r2").recipe.iloc[-1] for e, g in rec.groupby("enc")}
    print("chosen:", choice)
    devs = m[m.alloy.isin(DEV)].copy()
    devs["enc"] = devs.arm.str.split(" ").str[0]
    print("\ndevelopment alloys, mean R2 per k (zero / chosen recipe / joint):")
    for e, rcp in choice.items():
        t = devs[devs.arm.isin([f"{e} zero", f"{e} {rcp}", f"{e} joint"])]
        print(t.groupby(["k", "arm"], observed=True).r2.mean().unstack().round(3).to_string())

# ---- the evaluated alloys: the classes of the few-shot means (>= 10 papers; fm_fewshot_sar_family_families.csv)
_ff = RESULTS / "fm_fewshot_sar_family_families.csv"
if not _ff.exists():
    raise SystemExit("fm_finetune_report.py: run fm_fewshot_report.py --model sar --by alloy_family first (class list)")
_fam = pd.read_csv(_ff).set_index("alloy")
EVAL = [a for a in ALLOYS if a in _fam.index and not bool(_fam.few_papers[a])]
print("evaluated alloys (>= 10 papers, as the few-shot means): " + str(len(EVAL)) + "; left out: "
      + ", ".join(a for a in ALLOYS if a not in EVAL))
ev, arms = eval_arms(m, choice, EVAL)
names = dict(NAMES0)
if len(ev):
    full = ev.groupby("alloy").arm.nunique()
    done = [a for a in EVAL if a in full.index]
    w_rows = ev.groupby("alloy").n_test.first()
    summ = []
    for (k, arm), g in ev.groupby(["k", "arm"], observed=True):
        g = g.set_index("alloy")
        wt = w_rows.loc[g.index].to_numpy()
        summ.append({"k": k, "arm": arm, "alloys": len(g), "r2_macro": g.r2.mean(), "mae_macro": g.mae.mean(),
                     "r2_row_weighted": float(np.average(g.r2, weights=wt)), "mae_row_weighted": float(np.average(g.mae, weights=wt))})
    summ = pd.DataFrame(summ)
    summ["k"] = pd.Categorical(summ.k.astype(str), LABELS, ordered=True)
    summ.to_csv(RESULTS / "fm_finetune_summary.csv", index=False)
    for col in ("r2_macro", "r2_row_weighted", "mae_macro"):
        print(f"\n{col} over {len(done)} alloys:")
        print(summ.pivot(index="arm", columns="k", values=col).loc[[a for a in arms if a in set(summ.arm)]].round(3).to_string())
    print("\nalloys per (arm, k):", sorted(set(summ.alloys)))
    # in how many alloys is the fine-tuned network ahead of its zero-shot start, of joint training, of the trees
    piv = ev.pivot(index=["alloy", "k"], columns="arm", values="r2")
    for e in ENCS:
        if f"{e} fine-tuned" not in piv:
            continue
        print(f"\n{e}: alloys where fine-tuned is ahead of ... (of {piv.index.get_level_values(0).nunique()})")
        z = piv[f"{e} zero"].xs("0", level="k")
        for k in LABELS[1:]:
            p = piv.xs(k, level="k").dropna(subset=[f"{e} fine-tuned"])
            print(f"  k {k:>3}: zero-shot {(p[f'{e} fine-tuned'] > z.loc[p.index]).sum():2d}, joint {(p[f'{e} fine-tuned'] > p[f'{e} joint']).sum():2d}, "
                  f"lgbm pooled_w {(p[f'{e} fine-tuned'] > p['lgbm pooled_w']).sum():2d}, lgbm own {(p[f'{e} fine-tuned'] > p['lgbm own']).sum():2d}")

    # ---- figure: mean curves (left: R2, right: MAE), then one panel per alloy for the best network
    # the network shown is chosen on the development alloys, as the recipe is (not on the evaluated alloys)
    best = max((e for e in ENCS if e in choice), key=lambda e: devs[devs.arm == f"{e} {choice[e]}"].r2.mean())
    print(f"network shown (best fine-tuned mean R2 on the development alloys): {best}")
    draw(summ, ev, EVAL, best, names)

"""Appendix figures that replace six result tables. Draws only; reads the same result files and the same
values as the table blocks of ../manuscript/make_tables.py (n_s_validation, n_s_material, n_s_models, n_s_families,
n_s_alloys_base, n_s_alloys); nothing is scored again here.

    python n_s_figs.py   -> figs/n_s_inputs, figs/n_s_modelfam, figs/n_s_famcv, figs/n_s_gains (.png/.pdf)

n_s_inputs    results/n_models_validation.csv, val_desc.csv (repetitions), n_material.csv, n_material_diff.csv
n_s_modelfam  results/n_models_table.csv
n_s_famcv     results/t_cells.csv, t_cells_diff.csv, t_numbers.txt (papers and cells per family)
n_s_gains     results/fm_table_s3_sar_base.csv / _family.csv, fm_signif_sar_base.csv / _family.csv

Markers of a paired difference follow score.reading, the rule of the tables: filled = significant (the 95 % interval
excludes 0), half-filled = borderline significant (an end of the interval lies within 0.01 of 0), open = not
significant. Counts printed in the figures (seeds, papers, cells, n) are read from the files.
"""
import re
import textwrap

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.transforms import blended_transform_factory

import fam
import n_style as st
import score
from p_common import RES, check_main, need

INCH = 1.0
MS = 4.6            # marker size (pt)


# ---------------------------------------------------------------- data (the values of the tables)
def sig_class(lo, hi):
    """'sig', 'border' or 'ns' by score.reading (the rule of make_tables.ci); None without an interval."""
    r = score.reading(lo, hi)
    if r == "":
        return None
    return "border" if r == "touches 0" else "ns" if r == "includes 0" else "sig"


def load_validation():
    t = pd.read_csv(need(RES / "n_models_validation.csv", "val_desc.py, n_models.py"))
    v = pd.read_csv(need(RES / "val_desc.csv", "val_desc.py"))
    reps = sorted(set(v[v.scope == "development frame"].seeds.astype(int)))
    return t.rename(columns={"description": "label"}), reps


def load_material():
    m = pd.read_csv(need(RES / "n_material.csv", "n_material.py"))
    dm = pd.read_csv(need(RES / "n_material_diff.csv", "n_material.py")).set_index("variant")
    m = m.rename(columns={"variant": "label"})
    for c in ("d_r2c_steel", "d_r2c_steel_lo", "d_r2c_steel_hi"):
        m[c] = [dm[c][x] if x in dm.index else np.nan for x in m.label]
    return m, sorted(set(m.seeds.astype(int)))


def model_label(arm):
    """The row label of the table n_s_models (make_tables.py)."""
    lab = arm.replace(" (g_main)", "").replace(" (fm_run)", ", second run")
    return "compact model (LightGBM)" if lab.startswith("main model") else lab


def load_models():
    t = pd.read_csv(need(RES / "n_models_table.csv", "g_arms.py, n_models.py"))
    t["label"] = [model_label(a) for a in t.arm]
    t["is_main"] = t.arm.str.startswith("main model")
    return t


def load_families():
    """Rows of the table n_s_families: per family the papers and cells (t_numbers.txt) and both variants."""
    tc = pd.read_csv(need(RES / "t_cells.csv", "t_cells.py"))
    tc = tc[tc.scope == "nine families"].set_index("arm")
    td = pd.read_csv(need(RES / "t_cells_diff.csv", "t_cells.py")).dropna(subset=["d_r2c_steel"]).set_index(["arm", "ref"])
    txt = need(RES / "t_numbers.txt", "t_cells.py").read_text(encoding="utf-8")
    a, b = tc.loc["compact (lgbm_sar)"], tc.loc["compact [new paper and new compounds]"]
    d1, d2 = td.loc[("compact", "conditions only")], td.loc[("compact [new]", "compact [new paper]")]
    rows = []
    for k in fam.AGG + ["all"]:
        short = "all" if k == "all" else fam.SHORT[k]
        m = re.findall(r"^" + re.escape(short) + r"\s+(\d+) /\s*(\d+) /\s*(\d+) /\s*(\d+); R2c ([-0-9.]+) ", txt, re.M)
        assert len(m) == 1 and abs(float(m[0][4]) - a[f"r2c_{k}"]) < 6e-4, (k, m)
        rows.append({"key": k, "label": "nine families together" if k == "all" else fam.LABEL[k],
                     "papers": int(m[0][3]), "cells": int(m[0][1]),
                     "np": a[f"r2c_{k}"], "np_lo": a[f"r2c_{k}_lo"], "np_hi": a[f"r2c_{k}_hi"],
                     "d1": d1[f"d_r2c_{k}"], "d1_lo": d1[f"d_r2c_{k}_lo"], "d1_hi": d1[f"d_r2c_{k}_hi"],
                     "nc": b[f"r2c_{k}"], "nc_lo": b[f"r2c_{k}_lo"], "nc_hi": b[f"r2c_{k}_hi"],
                     "d2": d2[f"d_r2c_{k}"], "d2_lo": d2[f"d_r2c_{k}_lo"], "d2_hi": d2[f"d_r2c_{k}_hi"]})
    reps = sorted({int(a.seeds), int(b.seeds)})
    return pd.DataFrame(rows), reps


def load_gains(tag):
    """Rows of the tables n_s_alloys_base / n_s_alloys: classes with >= 10 papers, then the others, each by rows."""
    t3 = pd.read_csv(need(RES / f"fm_table_s3_sar_{tag}.csv", "fm_signif.py"))
    sg = pd.read_csv(need(RES / f"fm_signif_sar_{tag}.csv", "fm_signif.py"), dtype={"k": str})
    best = sg[(sg.k == "all") & (sg.arm == "pooled_w") & (sg.minus == "own_best_test")].set_index("alloy")
    out = []
    for few in (False, True):
        u = t3[t3.few_papers.astype(bool) == few].sort_values("rows", ascending=False)
        out += [r for _, r in u.iterrows() if r.alloy in best.index]
    reps = sorted(set(sg[(sg.arm == "pooled_w") & (sg.minus == "own_best_test")].reps.astype(int)))
    return pd.DataFrame(out).reset_index(drop=True), reps


# ---------------------------------------------------------------- drawing
def point(ax, v, y, lo, hi, color, marker="o", cls="sig", lw=1.0, ms=MS, clip=None):
    """A value with its interval. cls: 'sig' filled, 'border' half-filled, 'ns' open (None: filled, no difference).
    clip (x0, x1): an interval end beyond the axis is drawn to the edge and ends in a triangle."""
    if np.isfinite(lo):
        a, b = lo, hi
        if clip is not None:
            a, b = max(lo, clip[0]), min(hi, clip[1])
        ax.plot([a, b], [y, y], color=color, lw=lw, solid_capstyle="butt", zorder=2)
        if clip is not None:
            if lo < clip[0]:
                ax.plot([clip[0]], [y], marker="<", color=color, ms=3.6, zorder=2, clip_on=False)
            if hi > clip[1]:
                ax.plot([clip[1]], [y], marker=">", color=color, ms=3.6, zorder=2, clip_on=False)
    kw = dict(marker=marker, color=color, mec=color, ms=ms, mew=1.0, ls="none", zorder=3)
    if cls == "ns":
        kw.update(mfc="white")
    elif cls == "border":
        kw.update(mfc=color, fillstyle="left", markerfacecoloralt="white")
    else:
        kw.update(mfc=color)
    ax.plot([v], [y], **kw)


def sig_handles(color=st.DARK, marker="o"):
    kw = dict(marker=marker, color=color, mec=color, ms=MS, mew=1.0, ls="none")
    return ([Line2D([], [], mfc=color, **kw), Line2D([], [], mfc=color, fillstyle="left", markerfacecoloralt="white", **kw),
             Line2D([], [], mfc="white", **kw)],
            ["significant", "borderline significant", "not significant"])


def axes_in(fig, H, x, y, w, h):
    """Axes placed in inches from the upper left corner of a figure WIDTH x H."""
    return fig.add_axes([x / st.WIDTH, 1 - (y + h) / H, w / st.WIDTH, h / H])


def frame(ax, n, zero=None):
    ax.set_ylim(n - 0.5, -0.5)
    if zero is not None:
        ax.axvline(zero, color=st.MUTED, lw=0.6, ls=":", zorder=1)
    ax.xaxis.set_major_locator(plt.MaxNLocator(5))
    ax.tick_params(axis="y", length=0)


def wrap(s, width):
    """A long label on two lines, broken before a bracket where there is one."""
    if len(s) <= width:
        return s
    i = s.find(" (")
    if 0 < i and len(s[:i]) <= width and len(s[i + 1:]) <= width:
        return s[:i] + "\n" + s[i + 1:]
    return "\n".join(textwrap.wrap(s, width))


def legends(fig, H, left, right, y=0.02):
    """Two legends side by side at the bottom: the series (left) and the three classes of significance (right)."""
    kw = dict(frameon=False, handlelength=1.6, handletextpad=0.5, borderaxespad=0, borderpad=0, labelspacing=0.35)
    fig.add_artist(fig.legend(*left, loc="lower left", bbox_to_anchor=(0.08 / st.WIDTH, y / H), **kw))
    fig.legend(*right, loc="lower right", bbox_to_anchor=(1 - 0.1 / st.WIDTH, y / H), **kw)


def span(rows_lo_hi, pad=0.12):
    lo = min(x for x in rows_lo_hi if np.isfinite(x))
    hi = max(x for x in rows_lo_hi if np.isfinite(x))
    d = (hi - lo) * pad
    return lo - d, hi + d


# ---------------------------------------------------------------- figure 1: molecule and material inputs
def fig_inputs():
    V, reps_v = load_validation()
    M, reps_m = load_material()
    blocks = [(V, "compact", "a) Molecule description", "b) Difference to compact", "the compact description"),
              (M, "base+comp", "c) Material input", "d) Difference to base+comp", "base+comp")]
    ROW, TOP, MID, BOT = 0.27, 0.42, 0.95, 0.95
    LEFT, W1, GAP, W2, RIGHT = 1.78, 1.92, 0.25, 2.2, 0.15
    assert abs(LEFT + W1 + GAP + W2 + RIGHT - st.WIDTH) < 1e-9
    hs = [len(b[0]) * ROW for b in blocks]
    H = TOP + hs[0] + MID + hs[1] + BOT
    fig = plt.figure(figsize=(st.WIDTH, H))
    # one x range per column over both rows, so that the two blocks read on one scale
    xr = span(list(V.r2c_steel_lo) + list(V.r2c_steel_hi) + list(M.r2c_steel_lo) + list(M.r2c_steel_hi))
    xd = span([0.0] + list(V.d_r2c_steel_lo) + list(V.d_r2c_steel_hi) + list(M.d_r2c_steel_lo) + list(M.d_r2c_steel_hi))
    y0 = TOP
    for (T, ref, t1, t2, refname), h in zip(blocks, hs):
        a1 = axes_in(fig, H, LEFT, y0, W1, h)
        a2 = axes_in(fig, H, LEFT + W1 + GAP, y0, W2, h, )
        n = len(T)
        rv = float(T.loc[T.label == ref, "r2c_steel"].iloc[0])
        a1.axvline(rv, color=st.BLUE, lw=0.6, ls="--", zorder=1)
        for i, r in enumerate(T.itertuples()):
            col = st.BLUE if r.label == ref else st.DARK
            point(a1, r.r2c_steel, i, r.r2c_steel_lo, r.r2c_steel_hi, col, cls=None)
            if r.label == ref or not np.isfinite(r.d_r2c_steel):
                a2.text(0.02, i, "reference", transform=a2.get_yaxis_transform(), va="center", ha="left", color=st.BLUE)
                continue
            point(a2, r.d_r2c_steel, i, r.d_r2c_steel_lo, r.d_r2c_steel_hi, st.DARK, cls=sig_class(r.d_r2c_steel_lo, r.d_r2c_steel_hi))
        frame(a1, n)
        frame(a2, n, zero=0)
        a1.set_xlim(*xr)
        a2.set_xlim(*xd)
        a1.set_yticks(range(n), [wrap(s, 22) for s in T.label], linespacing=1.0)
        a2.set_yticks(range(n), [""] * n)
        a1.set_title(t1)
        a2.set_title(t2)
        a1.set_xlabel("R² inside cells, steel")
        a2.set_xlabel(f"paired difference in R² inside cells\n(minus {refname})", linespacing=1.15)
        y0 += h + MID
    hh, ll = sig_handles()
    hh = [Line2D([], [], marker="o", color=st.BLUE, ms=MS, ls="-", lw=1.0)] + hh
    ll = ["reference"] + ll
    fig.legend(hh, ll, frameon=False, loc="lower center", ncol=4, bbox_to_anchor=(0.5, 0.02 / H), columnspacing=1.4,
               handlelength=1.6, handletextpad=0.5)
    st.save(fig, "n_s_inputs")
    return f"n_s_inputs: {st.WIDTH} x {H:.2f} in; repetitions: molecule {reps_v}, material {reps_m}"


# ---------------------------------------------------------------- figure 2: model families
def group_of(label):
    return "LightGBM" if label.startswith("compact model") else label.split(",")[0]


def model_rows(T):
    """Row layout of the model table: (y, text, row or None). A group of several models whose labels all start with
    '<group>, ' gets a heading line, and its rows drop that prefix; groups are apart by a gap."""
    out, y = [], 0.0
    groups = list(dict.fromkeys(group_of(l) for l in T.label))
    for g in groups:
        u = T[[group_of(l) == g for l in T.label]]
        head = len(u) > 1 and all(r.is_main or r.label.startswith(g + ", ") for r in u.itertuples())
        if out:
            y += 0.4
        if head:
            out.append((y, g, None))
            y += 0.8
        for r in u.itertuples():
            name = ("compact model" if r.is_main else r.label[len(g) + 2:]) if head else r.label
            out.append((y, name, r))
            y += 1.0
    return out, y - 1.0


def fig_modelfam():
    T = load_models()
    SPL = (("headline", "paper split (test compounds removed)", st.BLUE, "o", -0.17),
           ("new_paper", "test compounds kept in training", st.ORANGE, "s", 0.17))
    rows, n_end = model_rows(T)
    ROW, TOP, BOT = 0.3, 0.42, 1.3
    LEFT, W1, GAP, W2, RIGHT = 2.0, 1.85, 0.25, 2.05, 0.15
    assert abs(LEFT + W1 + GAP + W2 + RIGHT - st.WIDTH) < 1e-9
    h = (n_end + 1) * ROW
    H = TOP + h + BOT
    fig = plt.figure(figsize=(st.WIDTH, H))
    a1 = axes_in(fig, H, LEFT, TOP, W1, h)
    a2 = axes_in(fig, H, LEFT + W1 + GAP, TOP, W2, h)
    ticks, labs = [], []
    head_tr = blended_transform_factory(fig.transFigure, a1.transData)
    for yy, name, r in rows:
        if r is None:
            a1.text(0.08 / st.WIDTH, yy, name, transform=head_tr, ha="left", va="center", fontweight="bold")
            continue
        seeds = [int(getattr(r, f"seeds_{t}")) for t, *_ in SPL if getattr(r, f"status_{t}") == "scored"]
        br = ("[pending]" if not seeds else f"[{seeds[0]}]" if len(set(seeds)) == 1
              else "[" + " / ".join(str(v) for v in seeds) + "]")      # paper split / test compounds kept
        ticks.append(yy)
        labs.append(wrap(name + " " + br, 24))
        same = True
        for tag, _, col, mk, off in SPL:
            if getattr(r, f"status_{tag}") != "scored":
                continue
            point(a1, getattr(r, f"r2c_{tag}"), yy + off, getattr(r, f"r2c_{tag}_lo"), getattr(r, f"r2c_{tag}_hi"), col, mk, cls=None)
            d, lo, hi = getattr(r, f"d_r2c_{tag}"), getattr(r, f"d_r2c_{tag}_lo"), getattr(r, f"d_r2c_{tag}_hi")
            if r.is_main or not np.isfinite(d):
                continue
            if lo == hi == d:            # the same predictions as the reference on matched seeds: nothing to draw
                continue
            same = False
            point(a2, d, yy + off, lo, hi, col, mk, cls=sig_class(lo, hi))
        if r.is_main:
            a2.text(0.03, yy, "reference", transform=a2.get_yaxis_transform(), va="center", ha="left", color=st.BLUE)
        elif same:
            a2.text(0.03, yy, "identical on matched seeds", transform=a2.get_yaxis_transform(), va="center", ha="left",
                    color=st.MUTED)
    for a in (a1, a2):
        a.set_ylim(n_end + 0.6, -0.6)
        a.tick_params(axis="y", length=0)
        a.xaxis.set_major_locator(plt.MaxNLocator(5))
        a.axvline(0, color=st.MUTED, lw=0.6, ls=":", zorder=1)
    a1.set_yticks(ticks, labs, linespacing=1.0)
    a2.set_yticks(ticks, [""] * len(ticks))
    a1.set_title("a) R² inside cells")
    a2.set_title("b) Difference to compact")
    a1.set_xlabel("R² inside cells,\nsteel test set", linespacing=1.15)
    a2.set_xlabel("paired difference in R² inside cells\n(minus the compact model)", linespacing=1.15)
    fig.text(0.08 / st.WIDTH, 1 - 0.1 / H, "In brackets: number of seeds", ha="left", va="top")
    h1 = [Line2D([], [], marker=mk, color=col, ms=MS, ls="-", lw=1.0) for _, _, col, mk, _ in SPL]
    l1 = [lab for _, lab, *_ in SPL]
    legends(fig, H, (h1, l1), sig_handles())
    st.save(fig, "n_s_modelfam")
    seeds = sorted(set(T.seeds_headline.dropna().astype(int)) | set(T.seeds_new_paper.dropna().astype(int)))
    return f"n_s_modelfam: {st.WIDTH} x {H:.2f} in; seeds {seeds}"


# ---------------------------------------------------------------- figure 3: families of metals
def fig_famcv():
    F, reps = load_families()
    ys, y = [], 0.0
    for k in F.key:
        if k == "all":
            y += 0.45
        ys.append(y)
        y += 1.0
    n_end = y - 1.0
    ROW, TOP, BOT = 0.36, 0.42, 1.2
    LEFT, W1, GAP, W2, RIGHT = 1.95, 1.95, 0.25, 2.0, 0.15
    assert abs(LEFT + W1 + GAP + W2 + RIGHT - st.WIDTH) < 1e-9
    h = (n_end + 1) * ROW
    H = TOP + h + BOT
    fig = plt.figure(figsize=(st.WIDTH, H))
    a1 = axes_in(fig, H, LEFT, TOP, W1, h)
    a2 = axes_in(fig, H, LEFT + W1 + GAP, TOP, W2, h)
    NP, NC = (st.ORANGE, "s", -0.17), (st.BLUE, "o", 0.17)        # order of the table: new paper first
    for yy, r in zip(ys, F.itertuples()):
        point(a1, r.np, yy + NP[2], r.np_lo, r.np_hi, NP[0], NP[1], cls=None)
        point(a1, r.nc, yy + NC[2], r.nc_lo, r.nc_hi, NC[0], NC[1], cls=None)
        point(a2, r.d1, yy + NP[2], r.d1_lo, r.d1_hi, NP[0], NP[1], cls=sig_class(r.d1_lo, r.d1_hi))
        point(a2, r.d2, yy + NC[2], r.d2_lo, r.d2_hi, NC[0], NC[1], cls=sig_class(r.d2_lo, r.d2_hi))
    labs = [f"{r.label}\n{r.papers:,} papers, {r.cells:,} cells" for r in F.itertuples()]
    for a in (a1, a2):
        a.set_ylim(n_end + 0.6, -0.6)
        a.tick_params(axis="y", length=0)
        a.xaxis.set_major_locator(plt.MaxNLocator(4))
        a.axvline(0, color=st.MUTED, lw=0.6, ls=":", zorder=1)
        a.axhline((ys[-1] + ys[-2]) / 2, color="#BBBBBB", lw=0.6)
    a1.set_yticks(ys, labs, linespacing=1.1)
    a2.set_yticks(ys, [""] * len(ys))
    a1.set_title("a) R² inside cells")
    a2.set_title("b) Paired differences")
    a1.set_xlabel("R² inside cells")
    a2.set_xlabel("difference in R² inside cells")
    h1 = [Line2D([], [], marker=NP[1], color=NP[0], ms=MS, ls="-", lw=1.0), Line2D([], [], marker=NC[1], color=NC[0], ms=MS, ls="-", lw=1.0)]
    l1 = ["new paper;\nin b) minus conditions only", "new paper and new compounds;\nin b) minus new paper"]
    legends(fig, H, (h1, l1), sig_handles())
    st.save(fig, "n_s_famcv")
    return f"n_s_famcv: {st.WIDTH} x {H:.2f} in; repetitions {reps}"


# ---------------------------------------------------------------- figure 4: gains per class
def fig_gains():
    G = {tag: load_gains(tag) for tag in ("base", "family")}
    KS = (("k5", "k = 5 known compounds", st.BLUE, "o", -0.17), ("kall", "k = all, all own data", st.DARK, "s", 0.17))

    def pos(T):
        ys, y, few0 = [], 0.0, None
        for i, few in enumerate(T.few_papers.astype(bool)):
            if few and few0 is None:
                few0 = i
                y += 1.0                      # a line for the heading of the classes with fewer than 10 papers
            ys.append(y)
            y += 1.0
        return ys, y - 1.0, few0

    ROW, TOP, MID, BOT = 0.27, 0.42, 0.55, 1.1
    LEFT, W, NCOL, RIGHT = 1.62, 3.3, 1.23, 0.15
    C_N, C_P = 0.68, 1.18                         # right edges of the columns n and papers, inches right of the axes
    assert abs(LEFT + W + NCOL + RIGHT - st.WIDTH) < 1e-9
    P = {tag: pos(T) for tag, (T, _) in G.items()}
    hs = {tag: (P[tag][1] + 1) * ROW for tag in G}
    H = TOP + hs["base"] + MID + hs["family"] + BOT
    # axis range: every point estimate, and the intervals of the classes with >= 10 papers (and 0); intervals of
    # the others can run past it (triangles)
    ends = [0.0]
    for T, _ in G.values():
        q = T[~T.few_papers.astype(bool)]
        for k, *_ in KS:
            ends += list(q[f"gain_vs_own_best_test_{k}_boot_lo"]) + list(q[f"gain_vs_own_best_test_{k}_boot_hi"])
            ends += list(T[f"gain_vs_own_best_test_{k}_d_r2"])
    xr = span(ends, pad=0.04)
    fig = plt.figure(figsize=(st.WIDTH, H))
    y0, cut = TOP, False
    for tag, title in (("base", "a) Base metals"), ("family", "b) Alloy families")):
        T, _ = G[tag]
        ys, n_end, few0 = P[tag]
        ax = axes_in(fig, H, LEFT, y0, W, hs[tag])
        tr = ax.get_yaxis_transform()
        for yy, r in zip(ys, T.itertuples()):
            for k, _, col, mk, off in KS:
                d, lo, hi = (getattr(r, f"gain_vs_own_best_test_{k}_d_r2"), getattr(r, f"gain_vs_own_best_test_{k}_boot_lo"),
                             getattr(r, f"gain_vs_own_best_test_{k}_boot_hi"))
                cut |= lo < xr[0] or hi > xr[1]
                point(ax, d, yy + off, lo, hi, col, mk, cls=sig_class(lo, hi), clip=xr)
            ax.text(1.0 + C_N / W, yy, f"{int(r.rows):,}", transform=tr, ha="right", va="center")
            ax.text(1.0 + C_P / W, yy, f"{int(r.papers):,}", transform=tr, ha="right", va="center")
        ax.text(1.0 + C_N / W, -0.6, "n", transform=tr, ha="right", va="bottom", style="italic")
        ax.text(1.0 + C_P / W, -0.6, "papers", transform=tr, ha="right", va="bottom")
        if few0 is not None:
            yh = ys[few0] - 1.0
            ax.axhline(yh - 0.5, color="#BBBBBB", lw=0.6)
            ax.text(-(LEFT - 0.08) / W, yh + 0.1, "fewer than 10 papers:",
                    transform=blended_transform_factory(ax.transAxes, ax.transData), ha="left", va="center",
                    style="italic", color=st.INK)
        ax.set_ylim(n_end + 0.6, -0.6)
        ax.set_xlim(*xr)
        ax.axvline(0, color=st.MUTED, lw=0.6, ls=":", zorder=1)
        ax.tick_params(axis="y", length=0)
        ax.xaxis.set_major_locator(plt.MaxNLocator(6))
        ax.set_yticks(ys, list(T.alloy))
        ax.set_title(title)
        if tag == "family":
            ax.set_xlabel("gain in R² (IP scale) of the weighted model over the best own-side model")
        y0 += hs[tag] + MID
    h1 = [Line2D([], [], marker=mk, color=col, ms=MS, ls="-", lw=1.0) for _, _, col, mk, _ in KS]
    l1 = [lab for _, lab, *_ in KS]
    if cut:
        h1.append(Line2D([], [], marker=">", color=st.DARK, ms=3.6, ls="-", lw=1.0))
        l1.append("interval runs past the axis")
    legends(fig, H, (h1, l1), sig_handles())
    st.save(fig, "n_s_gains")
    reps = sorted(set(G["base"][1]) | set(G["family"][1]))
    return f"n_s_gains: {st.WIDTH} x {H:.2f} in; repetitions {reps}; axis {xr[0]:.3f} to {xr[1]:.3f}"


if __name__ == "__main__":
    check_main()
    for f in (fig_inputs, fig_modelfam, fig_famcv, fig_gains):
        print(f())

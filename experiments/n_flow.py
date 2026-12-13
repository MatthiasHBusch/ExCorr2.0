"""How ExCorr 2.0 was compiled (flow figure). Counts from
the dataset file and the source folders only (no target, no model): data.DATA, AUDIT/cordata, AUDIT/recheck.

    python n_flow.py   -> figs/n_flow.png/.pdf
"""
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

import data
import n_style as st
from p_common import n_structures, need

plt = st.plt
AUDIT = data.HERE.parent / "data" / "earlier_collections"


def flow():
    d = pd.read_parquet(data.DATA)
    blk = d.source_block.value_counts()
    paper = d.DOI.where(d.DOI != "", "ref:" + d.References.fillna("").astype(str))
    npap = paper.groupby(d.source_block).nunique()
    v = d[d.source_block == "excorr_v1"].verdict.value_counts()
    cd_rows = len(pd.read_csv(need(AUDIT / "cordata" / "cordata_export_2026-10-27.tsv"), sep="\t", usecols=["cordata_no"]))
    cm = pd.read_csv(need(AUDIT / "cordata" / "cordata_measurements.csv"), usecols=["mid", "status"])
    md_rows = len(pd.read_parquet(need(AUDIT / "recheck" / "mendeley" / "source" / "mendeley.parquet"), columns=["Data_ID"]))
    md_papers = pd.read_csv(need(AUDIT / "recheck" / "release" / "v2_0" / "mendeley_rows_all.csv"), usecols=["DOI"]).DOI.nunique()
    df = d.default_filter.astype(bool)
    n_struct = n_structures(d.loc[df, data.STRUCT])  # without stereo marks
    n_doi = d.DOI[df & (d.DOI != "")].nunique()

    # Drawn at the width it is set at (n_style.WIDTH), coordinates in inches, type of n_style (FS in the boxes, FS_LABEL
    # for the sources, FS_TITLE for the result). The texts are wrapped for boxes of 1.5 in; the height follows the lines.
    shown = ("confirmed", "corrected", "duplicate", "not_in_source", "untested")
    other = int(v.sum() - sum(v.get(k, 0) for k in shown))           # excluded on recheck, suspicious
    rows_ = [  # (row, kind, [texts of the four columns; None = covered by the box to the left])
        ("src", "source", [f"ExCorr 1.0\n{blk['excorr_v1']:,} rows", f"CORDATA\n{cd_rows:,} rows",
                           f"Collection of\nGong et al.\n{md_rows:,} rows", f"Literature search\n{npap['mined_search']} sources"]),
        ("s1", "step", ["rows read against\ntheir source,\nwhere available",
                        f"replicates merged:\n{len(cm):,} measurements,\nmatched to\nExCorr 1.0",
                        f"{md_papers:,} papers read\nby a scripted\npipeline (PDF or\npublisher XML)",
                        "the same pipeline;\ntwo screening\ndatasets read\nby script"]),
        ("s2", "step", [f"{v['confirmed']:,} confirmed,\n{v['corrected']:,} corrected,\n{v['duplicate']} duplicates,\n{v['not_in_source']} not in the source,\n"
                        f"{v['untested']} not tested,\n{other} excluded or\nsuspicious",
                        f"{(cm.status == 'matched').sum():,} already in\nExCorr 1.0; the\nothers read against\ntheir paper",
                        "tables checked against the paper by\nagents under a written protocol;\nvalues shown only in a plot and\nbounds are not entered",
                        None]),
        ("out", "out", [f"{blk['excorr_v1']:,} rows,\nrechecked where\navailable,\n+ {blk['excorr_added']} values of the\nnamed method added",
                        f"{blk['cordata']:,} rows\nfrom {npap['cordata']} papers", f"{blk['mined']:,} values\nfrom {npap['mined']:,} papers",
                        f"{blk['mined_search']} values\nfrom {npap['mined_search']} sources"]),
    ]
    harm = ("Harmonisation: structures, alloy families, media, units and conditions;\ninferred fields flagged (CORDATA, mined); "
            "rows that were read carry\nthe locator of their value")
    end = f"ExCorr 2.0:  {len(d):,} rows\ndefault filter: {int(df.sum()):,} values, {n_struct:,} structures, {n_doi:,} DOIs"

    WD, M, GAP = st.WIDTH, 0.04, 0.08               # width, outer margin, gap between the columns (in)
    W = (WD - 2 * M - 3 * GAP) / 4                   # width of a column box
    XS = [M + W / 2 + i * (W + GAP) for i in range(4)]
    LH = {st.FS: st.FS * 1.25 / 72, st.FS_LABEL: st.FS_LABEL * 1.25 / 72, st.FS_TITLE: st.FS_TITLE * 1.25 / 72}   # line height (in)
    PADV, ARR = 0.085, 0.2                             # vertical padding in a box, length of an arrow (in)
    fsz = {"source": st.FS_LABEL, "step": st.FS, "out": st.FS, "end": st.FS_TITLE}

    def height(texts, fs):
        return max(t.count("\n") + 1 for t in texts if t) * LH[fs] + 2 * PADV

    hs = {r: height(t, fsz[k]) for r, k, t in rows_}
    hs["harm"] = height([harm], st.FS)
    hs["end"] = height([end], st.FS_TITLE)
    order = ["src", "s1", "s2", "out", "harm", "end"]
    HT = 2 * M + sum(hs.values()) + ARR * (len(order) - 1)
    ys, y = {}, HT - M
    for r in order:
        ys[r] = y - hs[r] / 2
        y -= hs[r] + ARR

    fig = plt.figure(figsize=(WD, HT))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, WD)
    ax.set_ylim(0, HT)
    ax.axis("off")
    placed = []

    def box(x, y, h, text, kind="step", w=W):
        fc, ec, tc, wt = {"source": ("#E3EAF5", st.BLUE, st.INK, "bold"), "step": ("#FFFFFF", "#9A9A9A", st.INK, "normal"),
                          "out": ("#F3F3F3", "#9A9A9A", st.INK, "normal"), "end": (st.BLUE, st.BLUE, "#FFFFFF", "bold")}[kind]
        p = ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0,rounding_size=0.07", fc=fc, ec=ec, lw=0.8))
        t = ax.text(x, y, text, ha="center", va="center", fontsize=fsz[kind], color=tc, fontweight=wt, linespacing=1.25)
        placed.append((t, p))

    def arrow(x0, y0, x1, y1):
        ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=8, lw=0.8, color="#777777", shrinkA=0, shrinkB=0))

    for r, kind, texts in rows_:
        for i, text in enumerate(texts):
            if text is None:
                continue
            span = 2 if i + 1 < 4 and texts[i + 1] is None else 1
            box(XS[i] + (span - 1) * (W + GAP) / 2, ys[r], hs[r], text, kind, w=span * W + (span - 1) * GAP)
    box(WD / 2, ys["harm"], hs["harm"], harm, "step", w=WD - 2 * M)
    box(WD / 2, ys["end"], hs["end"], end, "end", w=WD - 2 * M)

    for x in XS:
        for a, b in zip(order[:4], order[1:5]):
            arrow(x, ys[a] - hs[a] / 2, x, ys[b] + hs[b] / 2)
    arrow(WD / 2, ys["harm"] - hs["harm"] / 2, WD / 2, ys["end"] + hs["end"] / 2)
    fig.canvas.draw()                                # no text may leave its box
    rend = fig.canvas.get_renderer()
    for t, p in placed:
        tb, pb = t.get_window_extent(rend), p.get_window_extent(rend)
        if tb.x0 < pb.x0 + 2 or tb.x1 > pb.x1 - 2 or tb.y0 < pb.y0 + 1 or tb.y1 > pb.y1 - 1:
            print(f"  n_flow: text leaves its box: {t.get_text()[:40]!r}")
    st.save(fig, "n_flow")
    print(f"  rows {len(d):,}; default filter {int(df.sum()):,} values, {n_struct:,} structures, {n_doi:,} DOIs; blocks "
          + ", ".join(f"{k} {n:,}" for k, n in blk.items()))


if __name__ == "__main__":
    flow()

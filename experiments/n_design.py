"""Design of the study in one schematic: a figure that shows which data, model and test sets stand behind the Results
(data and experiments in one panel, boxes with titles, no sketch of the score). No fitted numbers: every count is read
from the data (data.load, split.masks) and checked against the expected values; the model inputs are counted from the
feature functions.

    a) Model                 three input blocks -> compact model (LightGBM) -> target IP
    b) Data and experiments  the values of the experiments -> the dataset comparison (paper split) and
                             transfer learning (scaffold split), each as training data -> test set -> score

Writes figs/n_design.png / .pdf (n_style).
"""
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

import data
import n_style as st
import rankm
import sar
import split
from p_common import check_main

FS = 9.0            # body type of the figure (pt); the smallest type in it
FT = 9.5            # titles of the boxes
FP = 10.5           # titles of the panels
PALE = "#E8EEF7"    # fill of the training data and of the model
GREYF = "#EFEFEF"   # fill of the test sets
LANE = "#FAFAFA"    # background of an experiment


def counts():
    d = data.load()
    m = split.masks(d)
    paper = rankm.paper_key(d).astype(str)
    comp = d.compound.astype(str).to_numpy()
    c = {"values": len(d), "papers": paper.nunique(), "compounds": int(pd.Series(comp).nunique()),
         "test_values": int(m["test"].sum()),
         "test_papers": int(pd.Series(paper[m["test"]]).nunique()), "test_compounds": int(pd.Series(comp[m["test"]]).nunique()),
         "blocked": int(m["blocked"].sum()), "pool": int(m["dev"].sum()), "newcomp_removed": int((m["dev"] & ~m["dev_newcomp"]).sum()),
         "main": int(m["dev_newcomp"].sum())}
    expected = {"values": 56767, "papers": 2597, "compounds": 4221, "test_values": 684, "test_papers": 10, "test_compounds": 78,
                "blocked": 703, "pool": 56064, "newcomp_removed": 442, "main": 55622}
    assert c == expected, f"n_design: counts differ from the present standard: {c}"
    assert c["values"] - c["blocked"] - c["newcomp_removed"] == c["main"]
    t = sar.table(sorted(d.isomeric_SMILES.unique())[:1])
    c["n_desc"] = sum(1 for k in t.columns if not k.startswith("g: "))
    c["n_groups"] = sum(1 for k in t.columns if k.startswith("g: "))
    mat = data.material(d.head(5))
    c["n_elements"] = sum(1 for k in mat.columns if k.startswith("in_"))
    assert (c["n_desc"], c["n_groups"], c["n_elements"]) == (13, 33, 25), c
    assert data.MATERIAL_DEFAULT == "base+comp"
    return c


def box(ax, x, y, w, h, title, text, fc="white", ec=st.DARK, lw=0.8):
    """A box with a bold title in its first line and the text centred in the rest."""
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.4", fc=fc, ec=ec, lw=lw))
    ax.text(x + w / 2, y + h - 1.6, title, ha="center", va="top", fontsize=FT, fontweight="bold")
    ax.text(x + w / 2, y + (h - 5.0) / 2, text, ha="center", va="center", fontsize=FS, linespacing=1.3)


def arrow(ax, p0, p1, color=st.DARK):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=9, lw=1.0, color=color, shrinkA=0, shrinkB=0))


def thou(v):
    return f"{v:,}"


if __name__ == "__main__":
    check_main()
    import matplotlib.pyplot as plt
    c = counts()
    fig = plt.figure(figsize=(7.2, 5.5))
    ax = fig.add_axes((0, 0, 1, 1))
    ax.set_xlim(0, 200)
    ax.set_ylim(0, 135)
    ax.axis("off")
    panel = dict(fontsize=FP, fontweight="bold", ha="left", va="top")

    # ---- a) model: inputs -> compact model -> target; the model at the height of the middle input
    ax.text(2, 134, "a) Model", **panel)
    ins = [("Molecule", f"{c['n_desc']} descriptors and\n{c['n_groups']} functional groups"),
           ("Test conditions", "concentration, temperature,\ntime, pH, medium, method"),
           ("Material", f"base metal and composition\nof the alloy ({c['n_elements']} elements)")]
    H, X0, W0 = 14.5, 2, 66
    ys = [112.5, 96.5, 80.5]
    ymid = ys[1] + H / 2
    for (tt, tx), y in zip(ins, ys):
        box(ax, X0, y, W0, H, tt, tx)
    for y in ys:
        arrow(ax, (X0 + W0, y + H / 2), (84, ymid + (y - ys[1]) * 0.22))
    box(ax, 84, ys[1], 44, H, "Compact model", "gradient-boosted trees\n(LightGBM)", fc=PALE, ec=st.BLUE, lw=1.1)
    arrow(ax, (128, ymid), (140, ymid))
    box(ax, 140, ys[1] - 3, 58, H + 6, "Target: inhibition power", "IP = −log$_{10}$(1 − IE/100)\nIE 90 % → IP 1,  99 % → IP 2")

    # ---- b) data -> two experiments, each: training data -> test set -> score
    ax.text(2, 75.5, "b) Data and experiments", **panel)
    box(ax, 2, 14, 37, 44, "Data", f"ExCorr 2.0,\nvalues of the\nexperiments:\n{thou(c['values'])} values\n"
        f"{thou(c['compounds'])} compounds\n{thou(c['papers'])} papers", fc=PALE, ec=st.BLUE, lw=1.1)
    XL, XR = 46, 198.5
    lanes = [(37.5, "Dataset comparison on a paper split (Sec. 3.2)",
              ("Training data", "ExCorr 1.0, CORDATA,\nGong et al. or ExCorr 2.0\n(all or 5–100 % of papers)"),
              ("Test set", f"{c['test_papers']} steel papers with\n{c['test_compounds']} compounds, both\nnever in training"),
              ("Score", "R$^2$ inside cells,\ncompounds of one paper\nat the same conditions")),
             (1.5, "Transfer learning on a scaffold split (Sec. 3.3)",
              ("Training data", "k = 5 … all compounds of\nthe target metal, alone or\nwith all other metals"),
              ("Test set", "held-out scaffolds\nof the target metal\n(five folds)"),
              ("Score", "R$^2$ with the level,\nand R$^2$ inside cells"))]
    xs = ((XL + 3, 51.5), (XL + 58.5, 41.5), (XL + 104, 45.5))          # training data, test set, score: x and width
    for y0, head, tr, te, sc in lanes:
        ax.add_patch(FancyBboxPatch((XL, y0), XR - XL, 33.5, boxstyle="round,pad=0,rounding_size=1.6", fc=LANE, ec="#B5B5B5", lw=0.7))
        ax.text(XL + 3, y0 + 31.3, head, ha="left", va="top", fontsize=FT, fontweight="bold", color=st.BLUE)
        yb, hb = y0 + 2.5, 23
        for (x, w), (tt, tx), fc, ec in zip(xs, (tr, te, sc), (PALE, GREYF, "white"), (st.BLUE, st.DARK, st.DARK)):
            box(ax, x, yb, w, hb, tt, tx, fc=fc, ec=ec)
        for (xa, wa), (xb, _) in zip(xs[:-1], xs[1:]):
            arrow(ax, (xa + wa, yb + hb / 2), (xb, yb + hb / 2))
        arrow(ax, (39, 36 + (1 if y0 > 20 else -1) * 6), (xs[0][0], yb + hb / 2))
    st.save(fig, "n_design")
    print("counts:", c)

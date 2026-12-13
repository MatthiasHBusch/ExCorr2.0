"""Results 1, value of the dataset, on the steel test set. Reads the outputs of
g_compare.py, g_curve.py and g_main.py; no model is fitted.

    python n_results1.py   -> figs/n_results1.png/.pdf, results/n_results1_table.csv, results/n_results1_numbers.txt

Figure (headline training variant, "new paper and new compounds"): a) R2 inside cells of a model trained on each
earlier collection against the same model trained on ExCorr 2.0 (ExCorr 1, CORDATA, Gong et al.; four bars per
collection: the collection's published values of the measurements ExCorr 2.0 also holds, the same
measurements corrected, ExCorr 2.0, the whole collection as published), 95 % intervals; the conditions-only model of
g_main.py as a reference line; b) pairs right, the same arms; c) learning curve: R2 inside cells against the share of
the development paper groups (the draws of g_curve.py per share), both variants.
Table: both training variants, every arm of the figure, and the PAIRED difference ExCorr 2.0 minus the arm (g_compare_diff.csv).
Wording rule: the spread of interval ends over bootstrap seeds is up to about 0.01, so an interval end within NOISE
of 0 is described as "touching 0", not as above or below 0.
"""
import numpy as np
import pandas as pd

import data
from data import RESULTS

NEW, OLD = "new paper and new compounds", "new paper"
SETS = (("ExCorr 1", ("released: kept", "v1", "v2", "released")),
        ("CORDATA", ("pairs: as published", "pairs: corrected", "v2", "cordata, all")),
        ("Gong et al.", ("pairs: as published", "pairs: corrected", "v2", "mendeley, all papers")))
BAR_LABELS = ("published values of the measurements ExCorr 2.0 also holds", "the same measurements, corrected",
              "ExCorr 2.0 (without the test papers and their compounds)", "the whole collection as published")


from score import NOISE, reading  # noqa: E402  (the one rule, score.reading)


if __name__ == "__main__":
    data.no_archive()
    C = pd.read_csv(RESULTS / "g_compare.csv").set_index("arm")
    D = pd.read_csv(RESULTS / "g_compare_diff.csv")
    K = pd.read_csv(RESULTS / "g_curve.csv")
    M = pd.read_csv(RESULTS / "g_main.csv").set_index("arm")
    rows = []
    for name, arms in SETS:
        for a in arms:
            r = {"collection": name, "arm": a}
            for var in (NEW, OLD):
                s = C.loc[f"{name}: {a} [{var}]"]
                tag = "headline" if var == NEW else "new_paper"
                for m in ("r2c", "pairs"):
                    r[f"{m}_{tag}"], r[f"{m}_{tag}_lo"], r[f"{m}_{tag}_hi"] = s[f"{m}_all"], s[f"{m}_all_lo"], s[f"{m}_all_hi"]
                if a != "v2":
                    x = D[(D.arm == f"{name}: v2 [{var}]") & (D.ref == f"{name}: {a} [{var}]")]
                    if len(x):
                        x = x.iloc[0]
                        for m in ("r2c", "pairs"):
                            r[f"d_{m}_{tag}"], r[f"d_{m}_{tag}_lo"], r[f"d_{m}_{tag}_hi"] = (x[f"d_{m}_all"], x[f"d_{m}_all_lo"], x[f"d_{m}_all_hi"])
                            r[f"d_{m}_{tag}_reading"] = reading(x[f"d_{m}_all_lo"], x[f"d_{m}_all_hi"])
            rows.append(r)
    T = pd.DataFrame(rows)
    T.to_csv(RESULTS / "n_results1_table.csv", index=False, float_format="%.4g")
    cond = {v: M.loc[f"conditions only [{v}]"] for v in (NEW, OLD)}
    main = {v: M.loc[f"compact [{v}]"] for v in (NEW, OLD)}

    def iv(v, lo, hi, sign=False):
        f = "+.3f" if sign else ".3f"
        return f"{v:{f}} [{lo:{f}}, {hi:{f}}]"

    L = [f"RESULTS 1, value of the dataset, steel test set (10 papers; n_results1.py from g_compare.csv, g_compare_diff.csv, "
         f"g_curve.csv, g_main.csv; target {data.TARGET}, build {data.build_id()}). 95 % bootstrap of papers and seeds; "
         f"differences ExCorr 2.0 minus arm paired. Reading: an interval end within {NOISE} of 0 'touches 0' (the spread of an "
         "interval end over bootstrap seeds). Headline = new paper and new compounds.", "",
         f"References: main model (ExCorr 2.0, compact) R2c headline {iv(main[NEW].r2c_all, main[NEW].r2c_all_lo, main[NEW].r2c_all_hi)}, "
         f"pairs {main[NEW].pairs_all:.3f}; new paper {iv(main[OLD].r2c_all, main[OLD].r2c_all_lo, main[OLD].r2c_all_hi)}, pairs "
         f"{main[OLD].pairs_all:.3f}. Conditions only: headline R2c {cond[NEW].r2c_all:.3f}, pairs {cond[NEW].pairs_all:.3f}; new "
         f"paper {cond[OLD].r2c_all:.3f}, {cond[OLD].pairs_all:.3f}.", ""]
    for name, arms in SETS:
        L.append(name)
        for _, r in T[T.collection == name].iterrows():
            line = f"  {r.arm:24s} headline R2c {iv(r.r2c_headline, r.r2c_headline_lo, r.r2c_headline_hi)}, pairs {r.pairs_headline:.3f}"
            line += f" | new paper R2c {iv(r.r2c_new_paper, r.r2c_new_paper_lo, r.r2c_new_paper_hi)}, pairs {r.pairs_new_paper:.3f}"
            L.append(line)
            if r.arm != "v2" and np.isfinite(r.get("d_r2c_headline", np.nan)):
                L.append(f"    ExCorr 2.0 - this: headline R2c {iv(r.d_r2c_headline, r.d_r2c_headline_lo, r.d_r2c_headline_hi, True)} "
                         f"({r.d_r2c_headline_reading}), pairs {iv(r.d_pairs_headline, r.d_pairs_headline_lo, r.d_pairs_headline_hi, True)} "
                         f"({r.d_pairs_headline_reading}) | new paper R2c {iv(r.d_r2c_new_paper, r.d_r2c_new_paper_lo, r.d_r2c_new_paper_hi, True)} "
                         f"({r.d_r2c_new_paper_reading}), pairs {iv(r.d_pairs_new_paper, r.d_pairs_new_paper_lo, r.d_pairs_new_paper_hi, True)} "
                         f"({r.d_pairs_new_paper_reading})")
        L.append("")
    assert K.seeds.nunique() == 1, "g_curve.csv: the shares differ in their number of draws"
    n_groups = int(K.paper_groups.max())          # the count of g_curve.py (it was typed here before: 2,559 against 2,558)
    L.append(f"Learning curve (D4; share of the {n_groups:,} development paper groups, {int(K.seeds.iloc[0])} nested draws; R2c [95 %], pairs):")
    for var in (NEW, OLD):
        k = K[K.variant == var].sort_values("share")
        L.append(f"  {var}: " + "; ".join(f"{s:g}: {v:.3f} [{lo:.3f}, {hi:.3f}] / {p:.3f}" for s, v, lo, hi, p in
                                            zip(k.share, k.r2c_all, k.r2c_all_lo, k.r2c_all_hi, k.pairs_all)))
    L.append("  The course over the size is the result; steps between shares are not tested (headline minus new paper at each "
             "share: g_numbers.txt D4, every interval includes 0).")
    (RESULTS / "n_results1_numbers.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))

    import matplotlib.pyplot as plt
    import n_style as st
    cols = (st.LIGHT, st.GREY, st.BLUE, st.DARK)
    # two panels only (R2 inside cells per collection, learning curve)
    labels = list(BAR_LABELS)
    # drawn at the width it is set at (n_style.WIDTH), type of n_style; the legend below the panels in one column
    fig, (axa, axc) = plt.subplots(1, 2, figsize=(st.WIDTH, 4.55), gridspec_kw={"width_ratios": (1.25, 1)})
    w = 0.2
    tops = []
    for i, (name, arms) in enumerate(SETS):
        for j, a in enumerate(arms):
            r = T[(T.collection == name) & (T.arm == a)].iloc[0]
            v, lo, hi = r["r2c_headline"], r["r2c_headline_lo"], r["r2c_headline_hi"]
            x = i + (j - 1.5) * w
            axa.bar(x, v, w * 0.92, color=cols[j], label=labels[j] if i == 0 else None)
            axa.errorbar(x, v, [[v - lo], [hi - v]], color=st.INK, lw=0.7, capsize=1.5)
            tops.append(hi)
            axa.text(x, hi + 0.012, f"{v:.2f}", ha="center", va="bottom", rotation=90)
    axa.axhline(0, color=st.MUTED, lw=0.6)
    axa.set_xticks(range(3), [n.replace("ExCorr 1", "ExCorr 1.0") for n, _ in SETS])   # printed name of the first release
    axa.tick_params(axis="x", length=0)
    axa.set_ylim(top=max(tops) + 0.1)  # room for the value labels above the intervals
    axa.set_title("a) Paper split: R2 inside cells\nper collection")
    axa.set_ylabel("R2 inside cells")
    # the paper split only (the curve that keeps the test compounds is not shown)
    k = K[K.variant == NEW].sort_values("share")
    axc.errorbar(k.share, k.r2c_all, [k.r2c_all - k.r2c_all_lo, k.r2c_all_hi - k.r2c_all], fmt="-o", color=st.BLUE,
                 ms=3, lw=1, capsize=1.5)
    axc.axhline(0, color=st.MUTED, lw=0.6)
    axc.set_xscale("log")
    axc.set_xticks([0.05, 0.1, 0.2, 0.5, 1], ["0.05", "0.1", "0.2", "0.5", "1"])
    axc.set_xticks([0.3, 0.7], minor=True)
    axc.xaxis.set_minor_formatter(plt.NullFormatter())
    axc.set_xlabel("share of the ExCorr 2.0 papers\nused for training\n(test papers excluded)")
    axc.set_ylabel("R2 inside cells")
    axc.set_title("b) Paper split:\nlearning curve (ExCorr 2.0)")
    h, lab = axa.get_legend_handles_labels()
    fig.legend(h, lab, frameon=False, loc="lower left", bbox_to_anchor=(0.02, 0.0), ncol=1,
               title="training set (test: the 10 steel test papers)", alignment="left", handlelength=1.6)
    fig.subplots_adjust(left=0.11, right=0.985, top=0.875, bottom=0.375, wspace=0.34)
    st.save(fig, "n_results1")

"""Appendix tables: model families and descriptions on the steel test set, and the validation of the molecule
description. Reads g_arms.py and val_desc.py outputs; no model is fitted.

    python n_models.py   -> results/n_models_table.csv, n_models_validation.csv, n_models_numbers.txt

Model table: one row per arm of g_arms.ARMS plus the main model, both training variants, R2 inside cells and pairs
right with 95 % intervals (papers and seeds), and the paired difference to the main model of the same variant. Arms
whose predictions are not yet in the cache (cluster cells) are listed as "pending"; run g_arms.py and then this
script again after the files are fetched.
Validation table: paper CV over the development rows (5 folds over paper groups; repetitions as in val_desc.csv),
steel family and the nine families; differences to the compact description paired; the decision rule of val_desc.py.
"""
import numpy as np
import pandas as pd

import data
from data import RESULTS

NEW, OLD = "new paper and new compounds", "new paper"


def iv(v, lo, hi, sign=False):
    if not np.isfinite(v):
        return "n/a"
    f = "+.3f" if sign else ".3f"
    return f"{v:{f}} [{lo:{f}}, {hi:{f}}]" if np.isfinite(lo) else f"{v:{f}}"


if __name__ == "__main__":
    data.no_archive()
    import score
    import g_arms
    A = pd.read_csv(RESULTS / "g_arms.csv")
    D = pd.read_csv(RESULTS / "g_arms_diff.csv")
    names = ["main model: LightGBM, compact (g_main)"] + list(g_arms.ARMS)
    rows = []
    for nm in names:
        r = {"arm": nm}
        for var, tag in ((NEW, "headline"), (OLD, "new_paper")):
            a = A[A.arm == f"{nm} [{var}]"]
            if not len(a):
                r[f"status_{tag}"] = "pending (cluster cells)"
                continue
            a = a.iloc[0]
            r[f"status_{tag}"] = "scored"
            r[f"seeds_{tag}"] = int(a.seeds)
            for m in ("r2c", "pairs"):
                r[f"{m}_{tag}"], r[f"{m}_{tag}_lo"], r[f"{m}_{tag}_hi"] = a[f"{m}_all"], a[f"{m}_all_lo"], a[f"{m}_all_hi"]
            if nm.startswith("main model"):       # one interval per quantity: g_main's (score.canonical)
                v, lo, hi = score.canonical("main_headline" if var == NEW else "main_new_paper")
                assert abs(v - r[f"r2c_{tag}"]) < 1e-6, "n_models: the main model differs from g_main"
                r[f"r2c_{tag}_lo"], r[f"r2c_{tag}_hi"] = lo, hi
            x = D[D.arm == f"{nm} [{var}]"]
            if len(x):
                x = x.iloc[0]
                for m in ("r2c", "pairs"):
                    r[f"d_{m}_{tag}"], r[f"d_{m}_{tag}_lo"], r[f"d_{m}_{tag}_hi"] = x[f"d_{m}_all"], x[f"d_{m}_all_lo"], x[f"d_{m}_all_hi"]
        rows.append(r)
    T = pd.DataFrame(rows)
    T.to_csv(RESULTS / "n_models_table.csv", index=False, float_format="%.6g")
    L = [f"MODEL FAMILIES AND DESCRIPTIONS on the 10 steel test papers (n_models.py from g_arms.csv / g_arms_diff.csv; target "
         f"{data.TARGET}, build {data.build_id()}). 95 % bootstrap of papers and seeds; differences to the main model of the "
         "same training variant, paired; an interval end within 0.01 of 0 'touches 0'. The main model's interval is the one of "
         "g_main (D1).", ""]
    for _, r in T.iterrows():
        parts = []
        for tag, lab in (("headline", "new paper and new compounds"), ("new_paper", "new paper")):
            if r.get(f"status_{tag}") != "scored":
                parts.append(f"{lab}: pending (cluster cells)")
                continue
            p = f"{lab} ({int(r[f'seeds_{tag}'])} seeds): R2c {iv(r[f'r2c_{tag}'], r[f'r2c_{tag}_lo'], r[f'r2c_{tag}_hi'])}, pairs {r[f'pairs_{tag}']:.3f}"
            if np.isfinite(r.get(f"d_r2c_{tag}", np.nan)) and not r.arm.startswith("main model"):
                p += (f"; minus main R2c {score.fmt_diff(r[f'd_r2c_{tag}'], r[f'd_r2c_{tag}_lo'], r[f'd_r2c_{tag}_hi'])}, pairs "
                      f"{score.fmt_diff(r[f'd_pairs_{tag}'], r[f'd_pairs_{tag}_lo'], r[f'd_pairs_{tag}_hi'])}")
            parts.append(p)
        L.append(f"{r.arm}\n    " + "\n    ".join(parts))
    L.append("")

    V = pd.read_csv(RESULTS / "val_desc.csv")
    VD = pd.read_csv(RESULTS / "val_desc_diff.csv")
    vrows = []
    for arm in V.arm.unique():
        v = V[(V.arm == arm) & (V.scope == "development frame")].iloc[0]
        r = {"description": arm, "r2c_steel": v.r2c_steel, "r2c_steel_lo": v.r2c_steel_lo, "r2c_steel_hi": v.r2c_steel_hi,
             "pairs_steel": v.pairs_steel, "r2c_nine": v.r2c_all, "pairs_nine": v.pairs_all}
        if arm == "compact":                   # one interval per quantity: t_cells' (score.canonical)
            cv, clo, chi = score.canonical("cv_steel_compact")
            assert abs(cv - r["r2c_steel"]) < 1e-6, "n_models: compact steel differs from t_cells"
            r["r2c_steel_lo"], r["r2c_steel_hi"] = clo, chi
        x = VD[(VD.arm == arm) & (VD.scope == "development frame")]
        if len(x):
            x = x.iloc[0]
            r.update({"d_r2c_steel": x.d_r2c_steel, "d_r2c_steel_lo": x.d_r2c_steel_lo, "d_r2c_steel_hi": x.d_r2c_steel_hi,
                      "d_pairs_steel": x.d_pairs_steel, "d_pairs_steel_lo": x.d_pairs_steel_lo, "d_pairs_steel_hi": x.d_pairs_steel_hi})
        vrows.append(r)
    VT = pd.DataFrame(vrows)
    VT.to_csv(RESULTS / "n_models_validation.csv", index=False, float_format="%.6g")
    L.append("VALIDATION OF THE MOLECULE DESCRIPTION (val_desc.py; paper CV over the development rows, 5 folds over paper groups, "
             f"{'/'.join(str(int(x)) for x in sorted(set(V.seeds)))} repetitions; scored inside cells; 95 % bootstrap of papers and repetitions; differences to the compact "
             "description paired). Rule fixed before the runs: the compact description stays unless an alternative is ahead "
             "on steel with a 95 % interval of the paired difference that excludes 0.")
    for r in VT.itertuples():
        line = (f"  {r.description:40s} steel R2c {iv(r.r2c_steel, r.r2c_steel_lo, r.r2c_steel_hi)}, pairs {r.pairs_steel:.3f}; "
                f"nine families R2c {r.r2c_nine:.3f}")
        if np.isfinite(getattr(r, "d_r2c_steel", np.nan)):
            line += f"; minus compact R2c {score.fmt_diff(r.d_r2c_steel, r.d_r2c_steel_lo, r.d_r2c_steel_hi)}"
        L.append(line)
    ahead = VT[(VT.get("d_r2c_steel_lo", pd.Series(dtype=float)) > 0)] if "d_r2c_steel_lo" in VT else VT.iloc[:0]
    L.append(f"  Decision: {'the compact description stays (no alternative ahead with an interval above 0)' if not len(ahead) else 'an alternative is ahead: ' + ', '.join(ahead.description)}")
    (RESULTS / "n_models_numbers.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))

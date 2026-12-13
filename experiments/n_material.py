"""Choice of the material description (SI): the compact model with each
material variant of data.MATERIALS in the paper CV over the development rows (fm_run.py --split study, the folds of
t_cells.py and val_desc.py; target IP with the cap, accelerators kept, no clipping), scored inside cells.

    python n_material.py --cells   -> cluster/cells_final_material_cpu.txt (every cell)
    python n_material.py           -> results/n_material.csv, n_material_diff.csv, n_material_numbers.txt

Variants: base+comp (the default; files study__lgbm_sar__rep<R>) and family, base, base+comp_stated, base+comp_rounded,
family+comp, none (no material input) and base+block (control: the source block as an input) as lgbm_sar@<variant>.
reps.N_REPS (20) repetitions; the reader stops if one is missing. Scores: score.CellScorer on the development rows, group = analysis family; R2 inside cells and pairs
right for steel and the nine families, R2 with the level; 95 % bootstrap of papers (inside each family) and
repetitions; differences to base+comp paired (matched repetitions).
"""
import sys

import numpy as np
import pandas as pd

import data
import fam
import score
import split as tsplit
from data import CACHE, RESULTS, load

VARIANTS = ["base+comp", "family", "base", "base+comp_stated", "base+comp_rounded", "family+comp", "none", "base+block"]
import reps  # noqa: E402

REPS = range(reps.N_REPS)
FM = CACHE / "fm_pred"


def label(v):
    return "lgbm_sar" if v == data.MATERIAL_DEFAULT else f"lgbm_sar@{v}"


if __name__ == "__main__":
    assert data.MATERIAL_DEFAULT == "base+comp"
    data.no_archive()
    if "--cells" in sys.argv:
        # every cell; base+comp = study__lgbm_sar is in the hold-out cells
        lines = [f"fm_run.py --split study --arm {label(v)} --rep {r}" for v in VARIANTS[1:] for r in REPS]
        head = (f"# Material description, final run (n_material.py --cells, 2026-12-09): {len(lines)} cells, {len(REPS)} "
                "repetitions, 7 variants (base+comp = study__lgbm_sar comes from cluster/cells_final_holdouts_cpu.txt). Comment "
                "lines are skipped by cluster/array_cpu_chunk.sbatch. Writes cache/fm_pred/study__lgbm_sar@<variant>__rep<R>.parquet; "
                "read by n_material.py.")
        f = data.HERE / "cluster" / "cells_final_material_cpu.txt"
        f.write_text("\n".join([head] + lines) + "\n", encoding="utf-8", newline="\n")
        print(f"{f}: {len(lines)} cells")
        sys.exit(0)
    d = load()
    d = d[tsplit.masks(d)["dev"]].reset_index(drop=True)
    G = fam.family_of(d)
    P = {}
    for v in VARIANTS:
        reps.expect([r for r in REPS if (FM / f"study__{label(v)}__rep{r}.parquet").exists()], len(REPS),
                    f"n_material: {label(v)}")                     # no silent undercount
        for r in REPS:
            f = FM / f"study__{label(v)}__rep{r}.parquet"
            if f.exists():
                t = pd.read_parquet(f)
                if "material" in t and set(t.material.astype(str)) != {v}:
                    raise SystemExit(f"{f.name}: material {set(t.material)} is not {v}")
                P.setdefault(v, {})[r] = t[t.fold >= 0].set_index("sample_id").pred.reindex(d.sample_id).to_numpy(float)
    missing = [v for v in VARIANTS if v not in P]
    if "base+comp" not in P or len(P) < 2:
        raise SystemExit(f"n_material.py: predictions missing for {missing}; fetch the cells of cluster/cells_final_material_cpu.txt")
    rows9 = np.isin(G, fam.AGG)
    S = score.CellScorer(d, rows9, group=G)
    out, diffs = [], []
    for v, p in P.items():
        out.append({"variant": v, **S.summary(p, v)})
        if v != "base+comp":
            diffs.append({"variant": v, **S.compare(p, P["base+comp"], v, "base+comp", metrics=("r2c", "pairs", "r2"))})
    O, D = pd.DataFrame(out), pd.DataFrame(diffs)
    v_, lo_, hi_ = score.canonical("cv_steel_compact")        # one interval per quantity (t_cells.py)
    m_ = O.variant == "base+comp"
    assert abs(v_ - float(O.loc[m_, "r2c_steel"].iloc[0])) < 1e-5, "n_material: base+comp differs from t_cells"  # t_cells.csv holds 5 significant digits
    O.loc[m_, "r2c_steel_lo"], O.loc[m_, "r2c_steel_hi"] = lo_, hi_
    O.to_csv(RESULTS / "n_material.csv", index=False, float_format="%.5g")
    D.to_csv(RESULTS / "n_material_diff.csv", index=False, float_format="%.5g")
    L = [f"MATERIAL DESCRIPTION (n_material.py; paper CV over the development rows, 5 folds over paper groups, "
         f"{len(REPS)} repetitions; target {data.TARGET}, build {data.build_id()}; 95 % bootstrap of papers and repetitions; "
         "differences to base+comp paired; an interval end within 0.01 of 0 'touches 0'; the base+comp steel interval is the "
         "one of t_cells.py, the same predictions). A cell holds one alloy, so the material input changes R2 inside cells only "
         "through its interactions with the molecule. Not run yet: " + (", ".join(missing) or "none"), ""]
    for r in O.itertuples():
        r = r._asdict()
        L.append(f"  {r['variant']:18s} steel R2c {score.fmt(r, 'r2c', 'steel')}, pairs {r['pairs_steel']:.3f}, R2 {r['r2_steel']:.3f} | "
                 f"nine families R2c {score.fmt(r, 'r2c', 'all')}, pairs {r['pairs_all']:.3f}")
    for x in D.itertuples():
        x = x._asdict()
        L.append(f"  {x['variant']:18s} - base+comp: steel R2c {score.fmt_diff(x['d_r2c_steel'], x['d_r2c_steel_lo'], x['d_r2c_steel_hi'])}, "
                 f"pairs {score.fmt_diff(x['d_pairs_steel'], x['d_pairs_steel_lo'], x['d_pairs_steel_hi'])}; nine families R2c "
                 f"{score.fmt_diff(x['d_r2c_all'], x['d_r2c_all_lo'], x['d_r2c_all_hi'])}, R2 "
                 f"{score.fmt_diff(x['d_r2_all'], x['d_r2_all_lo'], x['d_r2_all_hi'])}")
    (RESULTS / "n_material_numbers.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))

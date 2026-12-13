"""Model families and molecule descriptions as arms, scored on the steel test set.

    python g_arms.py --cells       write the cell lists: cluster/cells_g_arms_final_cpu.txt and
                                   cluster/cells_g_arms_final_gpu.txt (reps.N_REPS seeds; a record only, not submitted:
                                   the final run uses cluster/make_cells_final.py and run_workstation.py)
    python g_arms.py               score every arm; every arm must have exactly seeds 0..N-1
                                   (reps.N_REPS = 20; the reader stops otherwise)

Every arm: one fit per seed on all development rows (split.masks), predictions of the 684 test rows; every tuning,
early stopping and inner validation on development rows only (fm_run.py --split final; m_run.py --final;
m_chemeleon_ft.py --final). Nothing is chosen on the test rows; the molecule description of the main model was chosen
on the development frame by val_desc.py. Reference: the main model of g_main.py (compact, 20 seeds; an arm is compared with it on the seeds they share).

Arms (label: source of the predictions)
    LightGBM, compact (fm_run)        fm_pred/final__lgbm_sar__rep<R>      (check: equals g_main's main model)
    LightGBM, full description        fm_pred/final__lgbm__rep<R>          RDKit descriptors + Morgan counts
    LightGBM, compact, tuned          fm_pred/final__lgbm_sar_tuned__rep<R> 20 settings, 3 inner folds over the
                                      development paper groups (models.lgbm_inner_tuned)
    LightGBM, compact + CheMeleon PCA32    m_m2/pred/test_ip__reg__sar+chem32__seed<R>   (runner-up in the choice of the description)
    LightGBM, Mordred                 m_m2/pred/test_ip__reg__mordred__seed<R>
    MLP (full / compact), tuned       fm_pred/final__mlp[_sar][_tuned]__rep<R>         (gnn.py)
    D-MPNN, D-MPNN tuned              fm_pred/final__dmpnn[_tuned]__rep<R>             (GPU)
    TabPFN (full / compact)           fm_pred/final__tabpfn[_sar]__rep<R>              (GPU)
    CheMeleon fine-tuned              m_m2/pred/test_ip__ft__chemeleon__seed<R>        (GPU)
Writes results/g_arms.csv, g_arms_diff.csv (arm - main model, paired paper bootstrap), section D5 of g_numbers.txt.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import g_common as gc
import reps
from data import CACHE

HERE = Path(__file__).resolve().parent
FM, M2 = CACHE / "fm_pred", CACHE / "m_m2" / "pred"
ARMS = {
    "LightGBM, compact (fm_run)": (FM, "final__lgbm_sar__rep{}"),
    "LightGBM, full description": (FM, "final__lgbm__rep{}"),
    "LightGBM, compact, tuned": (FM, "final__lgbm_sar_tuned__rep{}"),
    "LightGBM, compact + CheMeleon PCA32": (M2, "test_ip__reg__sar+chem32__seed{}"),
    "LightGBM, Mordred": (M2, "test_ip__reg__mordred__seed{}"),
    "MLP, full": (FM, "final__mlp__rep{}"),
    "MLP, compact": (FM, "final__mlp_sar__rep{}"),
    "MLP, full, tuned": (FM, "final__mlp_tuned__rep{}"),
    "MLP, compact, tuned": (FM, "final__mlp_sar_tuned__rep{}"),
    "D-MPNN": (FM, "final__dmpnn__rep{}"),
    "D-MPNN, tuned": (FM, "final__dmpnn_tuned__rep{}"),
    "TabPFN, full": (FM, "final__tabpfn__rep{}"),
    "TabPFN, compact": (FM, "final__tabpfn_sar__rep{}"),
    "CheMeleon fine-tuned": (M2, "test_ip__ft__chemeleon__seed{}"),
}
CPU = ["fm_run.py --split final --arm lgbm_sar --rep {r}", "fm_run.py --split final --arm lgbm --rep {r}",
       "fm_run.py --split final --arm lgbm_sar_tuned --rep {r}",
       "m_run.py --arm reg:sar+chem32 --final --reps {r}", "m_run.py --arm reg:mordred --final --reps {r}"]
GPU = ["fm_run.py --split final --arm mlp_tuned --rep {r}", "fm_run.py --split final --arm mlp_sar_tuned --rep {r}",
       "fm_run.py --split final --arm dmpnn_tuned --rep {r} --settings 8", "fm_run.py --split final --arm tabpfn --rep {r}",
       "fm_run.py --split final --arm tabpfn_sar --rep {r}",
       "m_chemeleon_ft.py --final --rep {r} --epochs 3 --minutes 240"]

VARIANTS = {"new paper and new compounds": ("-newcomp", "_newcomp", "main__newcomp__compact"),   # headline first
            "new paper": ("", "", "main__compact")}


def path_of(folder, pat, r, var):
    """fm_run labels get the suffix -newcomp, m_run / m_chemeleon_ft tags the suffix _newcomp."""
    fm_suf, m2_suf, _ = VARIANTS[var]
    name = pat.format(r)
    if folder == FM:
        a, b = name.rsplit("__rep", 1)
        name = f"{a}{fm_suf}__rep{b}"
    else:
        name = name.replace("test_ip__", f"test_ip{m2_suf}__", 1)
    return folder / (name + ".parquet")


if __name__ == "__main__":
    if "--cells" in sys.argv:
        # reps.N_REPS for every arm. The lists of the final run itself come from cluster/make_cells_final.py (CPU part
        # on the workstation: run_workstation.py).
        for name, cmds in (("cpu", CPU), ("gpu", GPU)):
            lines = [c.format(r=r) + nc for nc in (" --newcomp", "") for c in cmds for r in range(reps.N_REPS)]
            (HERE / "cluster" / f"cells_g_arms_final_{name}.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
            print(f"cluster/cells_g_arms_final_{name}.txt: {len(lines)} cells")
        sys.exit(0)
    d, m, S = gc.ctx()
    rows, diffs, txt = [], [], []
    for var, (_, _, refname) in VARIANTS.items():
        for s in range(reps.N_REPS):         # the reference must have every seed (gc.cached would fit a missing one)
            if not (gc.PRED / f"{refname}__seed{s}.parquet").exists():
                raise SystemExit(f"g_arms: g_main seed {s} of {refname} missing; run g_main.py --seeds {reps.N_REPS} first")
        ref = {s: gc.cached(d, f"{refname}__seed{s}", None) for s in range(reps.N_REPS)}
        print(f"g_arms: reference {refname}: {len(ref)} seeds used", flush=True)
        rows.append({**S.summary(ref, f"main model: LightGBM, compact (g_main) [{var}]"), "variant": var})
        for a, (folder, pat) in ARMS.items():
            P = {}
            # every arm with exactly seeds 0..N-1
            reps.expect([r for r in range(reps.N_REPS + 30) if path_of(folder, pat, r, var).exists()], reps.N_REPS,
                        f"g_arms: {a} [{var}]")
            for r in range(reps.N_REPS):
                f = path_of(folder, pat, r, var)
                if f.exists():
                    t = pd.read_parquet(f)
                    want = "newcomp" if var.endswith("compounds") else "dev"
                    if "train_variant" in t and set(t.train_variant.astype(str)) != {want}:     # guard: the files must come from the expected training variant
                        raise SystemExit(f"{f.name}: trained on {set(t.train_variant)}, expected {want} for [{var}]")
                    t = t.set_index("sample_id").pred
                    p = t.reindex(d.sample_id).to_numpy(float)
                    if not np.isfinite(p[m["test"]]).all():
                        raise SystemExit(f"g_arms: {f.name} lacks predictions of test rows")
                    P[r] = p
            if not P:
                txt.append(f"{a} [{var}]: no predictions (not run)")
                continue
            rows.append({**S.summary(P, f"{a} [{var}]"), "variant": var})
            diffs.append({**S.compare(P, ref, f"{a} [{var}]", f"main model [{var}]"), "variant": var})
            if a == "LightGBM, compact (fm_run)":
                common = [r for r in P if r in ref]
                mx = max(float(np.nanmax(np.abs(P[r] - ref[r]))) for r in common) if common else np.nan
                txt.append(f"check [{var}]: fm_run.py --split final lgbm_sar against g_main's main model, max |difference| {mx:.2e} over seeds {common}")
    gc.write(rows, "g_arms.csv")
    gc.write(diffs, "g_arms_diff.csv")
    txt.insert(0, "MODEL FAMILIES AND DESCRIPTIONS on the steel test set (fits on the development rows; HEADLINE [new paper and new "
                  "compounds], comparison [new paper]). Difference to the main model of the same variant on matched seeds, 95 % "
                  "bootstrap of papers and seeds.")
    for r in rows:
        dd = next((x for x in diffs if x["arm"] == r["arm"]), None)
        line = (f"{r['arm']} ({r['seeds']} seeds): R2c {r['r2c_all']:.3f} "
                f"[{r['r2c_all_lo']:.3f}, {r['r2c_all_hi']:.3f}]; pairs {r['pairs_all']:.3f} [{r['pairs_all_lo']:.3f}, {r['pairs_all_hi']:.3f}]")
        if dd:
            line += (f"; minus main (matched seeds {dd['seeds_matched']}): R2c {dd['d_r2c_all']:+.3f} [{dd['d_r2c_all_lo']:+.3f}, {dd['d_r2c_all_hi']:+.3f}], "
                     f"pairs {dd['d_pairs_all']:+.3f} [{dd['d_pairs_all_lo']:+.3f}, {dd['d_pairs_all_hi']:+.3f}]")
        txt.append(line)
    gc.append_numbers("D5 model families and descriptions (g_arms.py)", "\n".join(txt))
    print("\n".join(txt))

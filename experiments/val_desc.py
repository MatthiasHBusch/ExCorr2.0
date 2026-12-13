"""Choice of the molecule description on validation data.

    python m_run.py --arm A --val --reps 0,1,...,19     (A in ARMS; the fits; reps.N_REPS = 20)
    python val_desc.py                                  (this report and the decision)

Frame: the development rows (split.masks dev; the paper groups of the 10 test papers removed, every other paper
included). Paper CV, 5 folds over the development paper groups, reps.N_REPS repetitions (the reader stops if one is
missing)
(m_run.py --val = the folds of fm_run.py --split study). PCA of CheMeleon and the Mordred filter fitted on the parent
structures of the development rows (no labels). Scored with score.CellScorer inside cells, groups = analysis families;
steel decides.

DECISION RULE (fixed before the runs): the compact description stays unless an
alternative is ahead of it in R2 inside cells on steel on the development frame with a 95 % interval of the
paired difference (papers AND seeds resampled, matched seeds) that excludes 0; if several pass, the one with the
largest difference. Test-set scores play no part.
Writes results/val_desc.csv, val_desc_diff.csv, val_numbers.txt.
"""
import numpy as np
import pandas as pd

import fam
import score
import split as tsplit
import reps
from data import CACHE, RESULTS, load

PRED = CACHE / "m_m2" / "pred"
REF = "reg:sar"
ARMS = {"reg:sar": "compact", "reg:sar+chem32": "compact + CheMeleon PCA32", "reg:chem32": "CheMeleon PCA32",
        "reg:mordred": "Mordred", "reg:sar+mordred": "compact + Mordred", "reg:full": "full description (RDKit + Morgan)",
        "cellcx:sar": "cell-centred target, compact + context"}

if __name__ == "__main__":
    d = load()
    d = d[tsplit.masks(d)["dev"]].reset_index(drop=True)
    G = fam.family_of(d)
    P = {}
    for arm in ARMS:
        reps.expect([r for r in range(reps.N_REPS) if (PRED / f"dev_ip__{arm.replace(':', '__')}__rep{r}.parquet").exists()],
                    reps.N_REPS, f"val_desc: {arm}")             # no silent undercount
        for r in range(reps.N_REPS):
            f = PRED / f"dev_ip__{arm.replace(':', '__')}__rep{r}.parquet"
            if f.exists():
                P.setdefault(arm, {})[r] = pd.read_parquet(f).set_index("sample_id").pred.reindex(d.sample_id).to_numpy(float)
    assert REF in P, "no predictions of the compact arm"
    rows = np.isin(G, fam.AGG)
    S = score.CellScorer(d, rows, group=G)
    out, diffs = [], []
    for arm, p in P.items():
        out.append({**S.summary(p, ARMS[arm]), "arm_code": arm, "scope": "development frame"})
        if arm != REF:
            diffs.append({**S.compare(p, P[REF], ARMS[arm], ARMS[REF], metrics=("r2c", "pairs")), "arm_code": arm, "scope": "development frame"})
    pd.DataFrame(out).to_csv(RESULTS / "val_desc.csv", index=False, float_format="%.5g")
    pd.DataFrame(diffs).to_csv(RESULTS / "val_desc_diff.csv", index=False, float_format="%.5g")
    cnt = S.counts()
    L = ["Intervals: 95 %, 2,000 bootstrap draws; papers and seeds (draws, repetitions) resampled. Differences are PAIRED: matched seeds, the same paper weights and the same seed indices for both arms in every draw; a deterministic baseline is used as is.",
         f"VALIDATION of the molecule description: paper CV on the development rows, reps per arm "
         f"{ {ARMS[a]: len(p) for a, p in P.items()} }; steel: {cnt['steel']}", "",
         "arm: steel R2c [CI], pairs | minus compact (matched reps; papers and reps resampled): R2c [CI], pairs [CI] | "
         "other families R2c (copper, Al pooled over 3, Mg, all nine)"]
    get = {(r["scope"], r["arm_code"]): r for r in out}
    dd = {(r["scope"], r["arm_code"]): r for r in diffs}
    passing = []
    for arm in P:
        a = get[("development frame", arm)]
        line = f"{ARMS[arm]:40s} R2c {score.fmt(a, 'r2c', 'steel')}, pairs {a['pairs_steel']:.3f}"
        if arm != REF:
            x = dd[("development frame", arm)]
            line += (f" | d R2c {x['d_r2c_steel']:+.3f} [{x['d_r2c_steel_lo']:+.3f}, {x['d_r2c_steel_hi']:+.3f}], "
                     f"d pairs {x['d_pairs_steel']:+.3f} [{x['d_pairs_steel_lo']:+.3f}, {x['d_pairs_steel_hi']:+.3f}]")
            if x["d_r2c_steel_lo"] > 0:
                passing.append((x["d_r2c_steel"], arm))
        line += (f" | copper {a['r2c_copper']:.3f}, Mg {a['r2c_mg']:.3f}, Al unalloyed {a['r2c_al_unalloyed']:.3f}, nine {a['r2c_all']:.3f}")
        L.append(line)
    L.append("")
    if passing:
        best = max(passing)[1]
        L.append(f"DECISION by the fixed rule: {ARMS[best]} is ahead of the compact description on steel with an interval excluding 0 "
                 f"(passing: {[ARMS[a] for _, a in passing]}). The description would change: REPORT, do not rerun.")
    else:
        L.append("DECISION by the fixed rule: no alternative is ahead of the compact description on steel with an interval excluding 0; "
                 "the compact description stays the main model.")
    (RESULTS / "val_numbers.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))

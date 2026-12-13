"""Cell lists of the cluster part of the computations of the paper. Writes, next to this file:

    cells_final_smoke_cpu.txt          smoke, CPU (--quick cells; one bundle of 3 per task tests the wrapper)
    cells_final_smoke_gpu.txt          smoke, GPU
    cells_final_holdouts_cpu.txt       hold-outs on the development rows, study cells included  (n_holdouts.py --cells)
    cells_final_holdouts_test_cpu.txt  hold-outs scored on the 10 test papers, --frame all      (n_holdouts_test.py --cells)
    cells_final_material_cpu.txt       material variants                                        (n_material.py --cells)
    cells_final_tuned_cpu.txt          tuned LightGBM on the test set, both training variants
    cells_final_transfer_base_cpu.txt  scenarios per base metal
    cells_final_transfer_family_cpu.txt  scenarios per alloy family + reference families of fm_finetune.py
    cells_final_nets_gpu.txt           MLP / MLP compact / D-MPNN tuned (each also writes the untuned arm), CheMeleon ft
    cells_final_tabpfn_gpu.txt         TabPFN full and compact
    cells_final_finetune_cpu.txt       stage 2: fm_finetune mlp / mlp_sar
    cells_final_finetune_gpu.txt       stage 2: fm_finetune dmpnn

    python cluster/make_cells_final.py          (from the experiments folder, on the workstation)

Counts from reps.py: N_REPS (20) everywhere, N_REPS_FT (10) for the fine-tuning and the reference families.
Repetition r uses seed r. No cell is left out because a file exists (the cache is empty when the cells start). Not on
the cluster (run_workstation.py): fm_run final lgbm_sar / lgbm, m_run final reg:sar+chem32 / reg:mordred, m_run --val,
g_main, c_compare, g_curve. Not in these lists: net_tune (results/net_config.json and net_tune_*.csv, the settings of
the network arms, are inputs; README.md). Header lines start with '#'; the bundling wrappers array_*_chunk.sbatch skip
them.
"""
import ast
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
import data  # noqa: E402
import reps  # noqa: E402
import split as tsplit  # noqa: E402

MIN_ROWS = 300
R20, R10 = range(reps.N_REPS), range(reps.N_REPS_FT)
VARS = (" --newcomp", "")                    # headline first


def report_lists():
    """ALLOYS and DEV of fm_finetune_report.py, read from its source (the report decides which alloys it scores)."""
    t = ast.parse((EXP / "fm_finetune_report.py").read_text(encoding="utf-8"))
    out = {}
    for node in t.body:
        if isinstance(node, ast.Assign) and len(node.targets) == 1 and getattr(node.targets[0], "id", "") in ("ALLOYS", "DEV"):
            out[node.targets[0].id] = ast.literal_eval(node.value)
    return out["ALLOYS"], out["DEV"]


def write(name, cells, what):
    head = f"# {what} (cluster/make_cells_final.py, final run 2026-12-09): {len(cells)} cells. Comment lines are skipped."
    (HERE / f"cells_final_{name}.txt").write_text("\n".join([head] + cells) + "\n", encoding="utf-8", newline="\n")
    print(f"cells_final_{name}.txt: {len(cells)} cells")


if __name__ == "__main__":
    for script in ("n_holdouts.py", "n_holdouts_test.py", "n_material.py"):        # their own --cells writers
        subprocess.run([sys.executable, "-X", "utf8", "-W", "ignore", script, "--cells"], cwd=EXP, check=True)

    d = data.load()
    d = d[tsplit.masks(d)["dev"]].reset_index(drop=True)
    L = {}
    # tuned LightGBM on the test papers (g_arms.py); the untuned final arms and the m_run arms run on the PC
    L["tuned_cpu"] = [f"fm_run.py --split final --arm lgbm_sar_tuned --rep {r}{nc}" for nc in VARS for r in R20]
    # scaffold-split scenarios, tree arms, compact description (rule: classes with >= 300 rows;
    # an alloy family equal to its base metal is left out of the family cells, except where fm_finetune.py needs it)
    fam_list = {}
    for by, tag in (("BaseMaterial", "base"), ("alloy_family", "family")):
        n = d.groupby(d[by].astype(str)).size()
        keep = n[n >= MIN_ROWS].sort_values(ascending=False)
        if by == "alloy_family":
            base_rows = d.groupby(d.BaseMaterial.astype(str)).size()
            fam_base = d.assign(c=d[by].astype(str)).groupby("c").BaseMaterial.agg(lambda s: s.astype(str).mode()[0])
            keep = keep[[base_rows.get(fam_base[f], -1) != keep[f] for f in keep.index]]
        fam_list[tag] = list(keep.index)
        print(f"few-shot classes by {by} (development rows, >= {MIN_ROWS}): " + ", ".join(f"{a} {keep[a]}" for a in keep.index))
        L[f"transfer_{tag}_cpu"] = [f'fm_fewshot.py --alloy "{a}" --by {by} --rep {r} --model sar' for r in R20 for a in keep.index]
    ALLOYS, DEV = report_lists()
    known = set(d.alloy_family.astype(str))
    absent = [a for a in ALLOYS + DEV if a not in known]
    if absent:
        raise SystemExit(f"alloys of fm_finetune_report.py without development rows: {absent}")
    extra = [a for a in ALLOYS + DEV if a not in fam_list["family"]]
    print(f"reference families for fm_finetune (reps 0-{reps.N_REPS_FT - 1}): {extra}")
    t = ast.parse((EXP / "fm_fewshot_report.py").read_text(encoding="utf-8"))          # one explicit set
    ref_set = next(ast.literal_eval(n.value) for n in t.body if isinstance(n, ast.Assign)
                   and getattr(n.targets[0], "id", "") == "REFERENCE_FAMILIES")
    if set(ref_set) != set(extra):
        raise SystemExit(f"fm_fewshot_report.REFERENCE_FAMILIES {ref_set} differs from the extra families {extra}")
    L["transfer_family_cpu"] += [f'fm_fewshot.py --alloy "{a}" --by alloy_family --rep {r} --model sar' for r in R10 for a in extra]
    # test-set networks and CheMeleon fine-tuned (GPU); TabPFN (GPU, offline weights)
    L["nets_gpu"], L["tabpfn_gpu"] = [], []
    for nc in VARS:
        for r in R20:
            L["nets_gpu"] += [f"fm_run.py --split final --arm mlp_tuned --rep {r}{nc}",
                              f"fm_run.py --split final --arm mlp_sar_tuned --rep {r}{nc}",
                              f"fm_run.py --split final --arm dmpnn_tuned --rep {r} --settings 8{nc}",
                              f"m_chemeleon_ft.py --final --rep {r} --epochs 3 --minutes 240{nc}"]
            L["tabpfn_gpu"] += [f"fm_run.py --split final --arm {a} --rep {r}{nc}" for a in ("tabpfn", "tabpfn_sar")]
    # stage 2 (after the family scenarios: fm_finetune.py stops without fm_fewshot_sar_family/<alloy>__rep<R>)
    L["finetune_cpu"] = [f'fm_finetune.py --alloy "{a}" --enc {e} --rep {r}' for r in R10 for a in DEV + ALLOYS for e in ("mlp", "mlp_sar")]
    L["finetune_gpu"] = [f'fm_finetune.py --alloy "{a}" --enc dmpnn --rep {r}' for r in R10 for a in DEV + ALLOYS]
    # smoke: --quick cells (outputs carry __quick and are not fetched)
    L["smoke_cpu"] = ["fm_run.py --split final --arm lgbm_sar_tuned --quick --newcomp",
                      'fm_fewshot.py --alloy "copper" --by alloy_family --rep 0 --model sar --quick',
                      "fm_run.py --split cluster --arm lgbm_sar --rep 0 --quick",
                      "fm_run.py --split study --arm lgbm_sar@family --rep 0 --quick",
                      "fm_run.py --split time --arm lgbm_cond --rep 0 --quick",
                      "fm_run.py --split study_newtest --arm lgbm_sar --rep 0 --quick --frame all",
                      "fm_run.py --split compound --arm lgbm_cond --rep 0 --quick --frame all",
                      "fm_run.py --split metal --arm lgbm_sar --rep 0 --quick --frame all",
                      "fm_finetune.py --alloy copper --enc mlp --quick"]
    L["smoke_gpu"] = ["fm_run.py --split final --arm mlp_sar_tuned --quick",
                      "fm_run.py --split final --arm dmpnn_tuned --quick --newcomp",
                      "fm_run.py --split final --arm tabpfn_sar --quick",
                      "m_chemeleon_ft.py --final --quick",
                      "fm_finetune.py --alloy copper --enc dmpnn --quick",
                      "fm_run.py --split final --arm tabpfn --quick --newcomp"]
    what = {"tuned_cpu": "tuned LightGBM, final", "transfer_base_cpu": "scenarios per base metal",
            "transfer_family_cpu": "scenarios per alloy family + reference families", "nets_gpu": "test-set networks + CheMeleon ft",
            "tabpfn_gpu": "TabPFN, final", "finetune_cpu": "fine-tuning mlp / mlp_sar", "finetune_gpu": "fine-tuning dmpnn",
            "smoke_cpu": "smoke, CPU, --quick", "smoke_gpu": "smoke, GPU, --quick"}
    for name, cells in L.items():
        write(name, cells, what[name])

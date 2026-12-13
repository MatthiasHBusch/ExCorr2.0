"""Workstation part of the computations of the paper (the cluster part is in cluster/).

    python run_workstation.py --only prep|main|post     (one phase; nothing else is accepted)
    python run_workstation.py --list [--only P]         (print the steps)

Interpreters: EXCORR2_PY (default: the Python that runs this script) for every step, EXCORR2_PY_CHEMPROP (default:
"python") for the two steps that need chemprop (m_chemeleon_embed.py, m_chemeleon_graphs.py).

Phases, in this order (the cluster chain runs in parallel from the end of "prep" on):
  prep  structure lists, molecule features, Mordred, CheMeleon embeddings and graphs (the cluster needs their outputs)
  main  computations that need no cluster output: g_main (20 seeds), c_compare x 3 sets x 2 variants (reps 0-19),
        g_compare, g_curve (20 draws), fm_run --split final lgbm_sar / lgbm reps 0-19 in both training variants (on the PC
        like g_main, so that g_arms' check fm_run = g_main stays exact), m_run --final reg:sar+chem32 / reg:mordred
        reps 0-19 in both variants
  post  after the cluster outputs are fetched and merged (the study files are needed): m_run --val for the 7 arms of
        val_desc.py (reps 0-19; the fold check against fm_pred/study__lgbm_sar__rep<R>), then the readers in order
Counts from reps.py (N_REPS = 20). Stops at the first failing step; a restart skips every step with a .done marker in
the log folder (default cache/final_driver/). Keeps the machine awake while it runs (SetThreadExecutionState; no change
of the power settings; Windows only). EXCORR2_DATA / EXCORR2_WORK / EXCORR2_MATERIAL must be unset (checked).
"""
import ctypes
import os
import subprocess
import sys
import time
from pathlib import Path

import reps

HERE = Path(__file__).resolve().parent
TFM = [os.environ.get("EXCORR2_PY", sys.executable), "-X", "utf8", "-W", "ignore"]
BASE = [os.environ.get("EXCORR2_PY_CHEMPROP", "python"), "-X", "utf8", "-W", "ignore"]
VAL_ARMS = ["reg:sar", "reg:sar+chem32", "reg:chem32", "cellcx:sar", "reg:mordred", "reg:sar+mordred", "reg:full"]
N = reps.N_REPS
RLIST = ",".join(str(r) for r in range(N))


def tag(s):
    return s.replace(":", "_").replace("+", "_").replace(" --", "_")


def steps():
    s = [("prep", "h_prepare", TFM, "h_prepare.py --graphs", HERE),
         ("prep", "c_prepare", TFM, "c_prepare.py", HERE),
         ("prep", "m_smiles", TFM, "m_smiles.py", HERE),
         ("prep", "m_mordred", TFM, "m_mordred.py", HERE),
         ("prep", "m_chemeleon_embed", BASE, "m_chemeleon_embed.py", HERE),
         ("prep", "m_chemeleon_graphs", BASE, "m_chemeleon_graphs.py", HERE),
         ("main", "g_main", TFM, f"g_main.py --seeds {N}", HERE)]
    for st in ("excorr1", "cordata", "mendeley"):
        for nc in (" --newcomp", ""):
            s.append(("main", f"c_compare_{st}{tag(nc)}", TFM, f"c_compare.py --set {st} --split steeltest{nc} --reps 0-{N - 1} --models sar", HERE))
    s += [("main", "g_compare", TFM, "g_compare.py", HERE), ("main", "g_curve", TFM, f"g_curve.py --draws {N}", HERE)]
    for nc in (" --newcomp", ""):
        for r in range(N):
            for arm in ("lgbm_sar", "lgbm"):
                s.append(("main", f"fm_final_{arm}_r{r}{tag(nc)}", TFM, f"fm_run.py --split final --arm {arm} --rep {r}{nc}", HERE))
        for arm in ("reg:sar+chem32", "reg:mordred"):
            s.append(("main", f"m_final_{tag(arm)}{tag(nc)}", TFM, f"m_run.py --arm {arm} --final --reps {RLIST}{nc}", HERE))
    for arm in VAL_ARMS:
        s.append(("post", f"m_val_{tag(arm)}", TFM, f"m_run.py --arm {arm} --val --reps {RLIST}", HERE))
    # readers (t_cells before n_models, whose validation row reads t_cells.csv through score.canonical; n_why_large
    # before n_noise, which reads n_why_large_papers_cv.csv)
    R = ["fm_fewshot_report.py --model sar --by BaseMaterial", "fm_fewshot_report.py --model sar --by alloy_family",
         "fm_signif.py --model sar --by BaseMaterial", "fm_signif.py --model sar --by alloy_family", "n_transfer.py",
         "fm_finetune_report.py", "g_arms.py", "val_desc.py", "t_cells.py", "n_models.py", "n_holdouts.py",
         "n_holdouts_test.py", "n_material.py", "n_cellrule.py", "n_results1.py", "n_why_large.py", "n_noise.py",
         "s1_stats.py", "p_tables.py", "n_dataset.py", "n_flow.py", "n_design.py",
         "n_s_figs.py", "text_numbers.py"]       # n_mining.py and v_source_counts.py are not distributed (README.md)
    for cmd in R:
        name = cmd.split(".py")[0] + ("_" + cmd.split()[-1] if "--by" in cmd else "")
        s.append(("post", f"read_{name}", TFM, cmd, HERE))
    s.append(("post", "read_make_tables", TFM, "make_tables.py", HERE / "manuscript"))
    return s


USAGE = "usage: python run_workstation.py --list [--only prep|main|post]  |  python run_workstation.py --only prep|main|post"
LOGS = HERE / "cache" / "final_driver"


def parse(argv):
    """Only '--list', '--list --only P' or '--only P': no argument, --help or anything else runs nothing."""
    a = list(argv)
    lst = "--list" in a
    if lst:
        a.remove("--list")
    only = None
    if a[:1] == ["--only"] and len(a) == 2 and a[1] in ("prep", "main", "post"):
        only, a = a[1], []
    if a or (only is None and not lst):
        return None
    return lst, only


def count(folder, pattern):
    return len([f for f in folder.glob(pattern) if "quick" not in f.name])


def ready(phase):
    """Stop before a phase whose inputs are not as expected. prep: the cache must be fresh (predictions of an earlier
    run moved away). main: the prep steps are done. post: every cluster output is fetched and merged, so that m_run --val
    makes its fold check against the study files and no reader meets a half-fetched folder."""
    C = HERE / "cache"
    if phase == "prep":
        old = [n for n in ("fm_pred", "g_pred", "c_pred", "fm_finetune", "m_m2/pred") if (C / n).exists()]
        return [f"cache/{n} exists: move the predictions of an earlier run away first" for n in old]
    if phase == "main":
        return [] if len(list(LOGS.glob("prep_*.done"))) == 6 else ["the 6 prep steps are not all done"]
    bad = []
    for arm in ("lgbm_sar", "lgbm_cond"):
        miss = [r for r in range(N) if not (C / "fm_pred" / f"study__{arm}__rep{r}.parquet").exists()]
        if miss:
            bad.append(f"cache/fm_pred/study__{arm}__rep<R>: missing reps {miss} (fetch from the cluster)")
    want = {("fm_pred", "*.parquet"): 1164, ("fm_pred_tp", "*.parquet"): 400, ("fm_fewshot_sar_base", "*.parquet"): 120,
            ("fm_fewshot_sar_family", "*.parquet"): 390, ("fm_finetune", "*.parquet"): 660,
            ("m_m2/pred", "test_ip*__ft__chemeleon__seed*.parquet"): 2 * N}
    for (f, pat), n in want.items():
        got = count(C / f, pat)
        if got != n:
            bad.append(f"cache/{f}/{pat}: {got} files, expected {n} (fetch and merge every cluster output first)")
    if not (HERE / "results" / "net_config.json").exists():
        bad.append("results/net_config.json missing")
    return bad


def main():
    args = parse(sys.argv[1:])
    if args is None:
        print(USAGE, flush=True)
        return 2
    lst, only = args
    logs = LOGS
    # step numbers over the whole list, so that the .done markers do not depend on --only
    todo = [(i, *x) for i, x in enumerate(steps(), 1) if only is None or x[0] == only]
    if lst:
        for i, ph, name, py, cmd, cwd in todo:
            print(f"{i:3d} {ph:5s} {name:44s} {cmd}" + ("" if cwd == HERE else f"   (in {cwd.name}/)"))
        print(f"{len(todo)} steps")
        return 0
    bad = ready(only)
    if bad:
        print(f"phase {only} not started:", *bad, sep="\n  ", flush=True)
        return 2
    for v in ("EXCORR2_DATA", "EXCORR2_WORK", "EXCORR2_MATERIAL"):
        if os.environ.get(v):
            print(f"{v} is set; the real run needs it unset", flush=True)
            return 2
    logs.mkdir(parents=True, exist_ok=True)
    summary = logs / "summary.txt"
    ES_CONTINUOUS, ES_SYSTEM_REQUIRED = 0x80000000, 0x00000001
    ctypes.windll.kernel32.SetThreadExecutionState(ES_CONTINUOUS | ES_SYSTEM_REQUIRED)
    env = dict(os.environ, PYTHONUNBUFFERED="1")
    env.setdefault("PYTHONPYCACHEPREFIX", str(HERE / "cache" / "pycache"))
    rc = 0
    try:
        with open(summary, "a", encoding="utf-8") as sm:
            sm.write(f"=== driver start {time.strftime('%Y-%m-%d %H:%M:%S')} pid {os.getpid()} ({len(todo)} steps, only {only})\n")
            sm.flush()
            for i, ph, name, py, cmd, cwd in todo:
                t = f"{ph}_{i:03d}_{name}"
                if (logs / f"{t}.done").exists():
                    continue
                t0 = time.time()
                sm.write(f"{time.strftime('%H:%M:%S')} start {t}: {cmd}\n")
                sm.flush()
                with open(logs / f"{t}.log", "w", encoding="utf-8") as lf:
                    rc = subprocess.call(py + cmd.split(), cwd=cwd, stdout=lf, stderr=subprocess.STDOUT, env=env)
                sm.write(f"{time.strftime('%H:%M:%S')} end   {t}: exit {rc}, {time.time() - t0:.0f} s\n")
                sm.flush()
                if rc != 0:
                    sm.write(f"=== STOPPED at {t} (exit {rc}); fix and start the driver again: done steps are skipped\n")
                    break
                (logs / f"{t}.done").write_text(time.strftime("%Y-%m-%d %H:%M:%S\n"), encoding="utf-8")
            else:
                sm.write(f"=== driver finished {time.strftime('%Y-%m-%d %H:%M:%S')}\n")
    finally:
        ctypes.windll.kernel32.SetThreadExecutionState(ES_CONTINUOUS)
    return rc


if __name__ == "__main__":
    sys.exit(main())

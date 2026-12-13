"""Shared checks of the scripts that turn result files into the figures, tables and numbers of the paper
(p_tables.py, text_numbers.py, manuscript/make_tables.py).

Rules: the paper is the main model (data.MATERIAL_DEFAULT, folders data.CACHE / data.RESULTS); every file read must
exist, belong to the dataset build of data.DATA and to the folder's material variant, and not be older than the
folder's BUILD.txt. Nothing falls back to older files: a failed check stops the script with a message.
"""
import json
import os
from pathlib import Path

import pandas as pd

import data

EXP = Path(__file__).resolve().parent
RES, CACHE, FIGS = data.RESULTS, data.CACHE, data.WORK / "figs"
_BUILD = None


def build():
    global _BUILD
    if _BUILD is None:
        for v in ("EXCORR2_DATA", "EXCORR2_WORK", "EXCORR2_MATERIAL"):
            if os.environ.get(v):
                raise SystemExit(f"{v} is set: the figures and tables of the paper are drawn for the main model only "
                                 f"(unset EXCORR2_DATA, EXCORR2_WORK and EXCORR2_MATERIAL)")
        _BUILD = data.build_id()
    return _BUILD


def check_folder(folder, variant=None):
    """Stop unless folder/BUILD.txt names the build of data.DATA and folder/MATERIAL.txt the material variant."""
    variant = variant or data.MATERIAL_DEFAULT
    data.no_archive(folder)            # no folder of an earlier state feeds the paper
    for name, want in (("BUILD.txt", build()), ("MATERIAL.txt", variant)):
        f = Path(folder) / name
        if not f.exists():
            raise SystemExit(f"{f} is missing: the folder holds no results of a checked build (data.check_build)")
        got = f.read_text(encoding="utf-8").strip()
        if got != want:
            raise SystemExit(f"{f} says {got}, expected {want}: the folder belongs to another build or material variant")
    return Path(folder)


# files that name their material variant per arm (the material pilot), so they may predate the folder's MATERIAL.txt
VARIANT_FREE = ("h_material_",)


def n_structures(smiles):
    """Number of distinct structures in a column of SMILES, counted without stereo marks:
    the distinct stereo-free canonical SMILES (data.stereo_free), empty values not counted. So the count does not
    depend on which papers state a configuration or where the build assumed one."""
    u = {data.stereo_free(s) for s in pd.unique(pd.Series(smiles).fillna("").astype(str))}
    u.discard("")
    return len(u)


def need(path, by="", inputs=()):
    """Path of a result file that must exist, be newer than its folder's BUILD.txt and MATERIAL.txt (the later of
    the two), and, for a derived file, newer than every file in `inputs` it is made from."""
    p = Path(path)
    if not p.exists():
        raise SystemExit(f"missing {p}" + (f" (written by {by})" if by else "") + ": run the script that writes it first (README.md, run order)")
    guards = [p.parent / "BUILD.txt"] + ([] if p.name.startswith(VARIANT_FREE) else [p.parent / "MATERIAL.txt"])
    for g in guards:
        if g.exists() and p.stat().st_mtime < g.stat().st_mtime - 1:
            raise SystemExit(f"{p} is older than {g}: a file of an earlier build or material variant in this folder")
    for i in inputs:
        i = Path(i)
        if not i.exists():
            raise SystemExit(f"missing {i}, an input of {p}")
        if p.stat().st_mtime < i.stat().st_mtime - 1:
            raise SystemExit(f"{p} is older than its input {i}: run " + (by or "the script that writes it") + " again")
    return p


def csv(name, by="", folder=None, inputs=(), **kw):
    folder = Path(folder) if folder is not None else RES
    return pd.read_csv(need(folder / name, by, inputs), **kw)


# inputs of the derived files: a derived file older than one of them stops the reader
P_TABLE_INPUTS = {"p_table1.csv": [RES / "s1_levels_by_block.csv", data.DATA]}


def js(name, by="", folder=None):
    folder = Path(folder) if folder is not None else RES
    return json.loads(need(folder / name, by).read_text(encoding="utf-8"))


def pick(t, **eq):
    """The one row of t whose columns equal eq; stops if there is none or more than one."""
    m = pd.Series(True, index=t.index)
    for k, v in eq.items():
        m &= t[k] == v
    if m.sum() != 1:
        raise SystemExit(f"expected one row with {eq}, found {int(m.sum())}")
    return t[m].iloc[0]


def class_means(t):
    """Mean R2 per k over the main classes (few_papers == False) of fm_fewshot_sar_<tag>.csv, the rule of
    fm_fewshot_report.py, which prints these means ("over the N families with >= 10 papers") but does not write
    them to a file."""
    arms = [a for a in ("own", "own_mean", "own_mean_med", "own_reg", "own_cv", "pooled", "pooled_w", "same_metal",
                        "same_metal_w", "other_metal", "other_metal_w", "zero_offset") if a in t.columns]
    main = t[~t.few_papers.astype(bool)]
    return main.groupby("k")[arms].mean(), int(main.alloy.nunique())


def check_main():
    """The main folders: results/ and cache/ of the main model on the build of data.DATA."""
    check_folder(RES)
    check_folder(CACHE)

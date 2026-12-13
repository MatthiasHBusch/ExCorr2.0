"""The alloy scenarios, defined once for the tree arms (fm_fewshot.py) and the network arms (fm_finetune.py), so that
every arm of every run is scored on the same test rows and has seen the same support rows.

Target class T of the column `by`, repetition R. The class is an
option: `BaseMaterial` (the base metal) or `alloy_family`. For one value of `by` and R:

    folds      scaffold folds over the whole dataset, group_folds(d.scaffold, 5, R): the folds of the scaffold split
               of fm_run.py. Over the five folds every row of T is a test row exactly once.
    test       T's rows of the held-out fold
    others     the rows of all other classes outside the held-out fold (never a held-out scaffold)
    pool       T's rows outside the held-out fold
    support    all rows of the first k compounds of a seeded order of the pool's compounds: the support of a
               smaller k is contained in that of a larger k. k = 0 is zero-shot on the class, "all" the whole pool.

Only the training rows change between scenarios (how many compounds of T are known), never the test rows. The folds
and therefore the test rows do not depend on `by` (the test rows of a base metal are the union of the test rows of
its families); the support order does, since it permutes the class's own pool compounds.
"""
import numpy as np
import pandas as pd

from models import group_folds

KS = [0, 5, 10, 20, 50, 100, 200, 10**9]          # 10**9 = all compounds of the alloy outside the test fold
LABELS = ["0", "5", "10", "20", "50", "100", "200", "all"]
BY = ("BaseMaterial", "alloy_family")


def scenarios(d, alloy, rep, only_folds=None, by="alloy_family"):
    """Yield (fold, test rows, other-class rows, [(k label, support rows), ...]) with row positions in d.
    by: the class column (BY); the default is alloy_family (as fm_finetune.py uses it)."""
    assert by in BY, by
    sel = (d[by].astype(str) == alloy).to_numpy()
    folds = group_folds(d.scaffold, 5, rep)
    comp = d.compound.to_numpy()
    for j in (range(5) if only_folds is None else only_folds):
        te = np.flatnonzero(sel & (folds == j))
        pool = np.flatnonzero(sel & (folds != j))
        others = np.flatnonzero(~sel & (folds != j))
        if len(te) == 0:
            continue
        cps = np.random.default_rng(rep * 10 + j).permutation(pd.unique(comp[pool]))
        sups, done_all = [], False
        for k in KS:
            if k >= len(cps):
                if done_all:
                    continue
                done_all = True
            sups.append(("all" if k >= len(cps) else k, pool[np.isin(comp[pool], cps[:k])]))
        yield j, te, others, sups

"""The steel test set and the development rows.

    test_papers()   the 10 test papers: results/fs_steel_papers.csv, rows with test == True; column paper
                    (rankm.paper_key)
    masks(d)        for the rows of data.load():
                      test     the rows of the 10 test papers in the steel family (fam.family_of == "steel"): the rows
                               that are scored (684 rows)
                      blocked  every row of the paper groups (d.paper_group) of any row of the 10 test papers, in any
                               family: held out of every training set, cross-validation, tuning and selection
                      dev      the development rows = not blocked
                      paper    rankm.paper_key per row
                      dev_newcomp  development rows without any row of a test compound (the training
                               variant of the paper split): rows whose compound key (d.compound) or InChIKey
                               skeleton equals that of any test row are removed (442 rows of 67 papers)
                      seen     test rows whose compound (key or skeleton) also occurs in the development rows (171 rows,
                               12 of the 78 test compounds)
    test_compound_rows(compound, skeleton, d, m)
                    mask of the rows of another frame (e.g. c_compare's merged frame) that hold a test compound
    dev_folds(d, k, seed, groups=None)
                    fold per row for a cross-validation on the development rows only (models.group_folds over the
                    paper groups of the development rows, or over `groups`); -2 for the blocked rows

Nothing is chosen on the test rows: they are scored with final models only (fits on all development rows).
"""
import numpy as np
import pandas as pd

import fam
import rankm
from data import RESULTS
from models import group_folds

TEST_FILE = RESULTS / "fs_steel_papers.csv"
N_TEST_PAPERS = 10            # the ten steel test papers
N_TEST_ROWS = 684             # they hold 684 rows, 603 of them in cells with >= 2 compounds


def test_papers():
    t = pd.read_csv(TEST_FILE)
    t = t[t.test.astype(str).str.lower() == "true"]
    assert len(t) == N_TEST_PAPERS, "fs_steel_papers.csv: expected the 10 test papers"
    return t[["paper"]].astype(str).reset_index(drop=True)


def masks(d, check=True):
    tp = test_papers()
    paper = rankm.paper_key(d).astype(str).to_numpy()
    G = fam.family_of(d)
    is_tp = np.isin(paper, tp.paper.to_numpy())
    test = is_tp & (G == "steel")
    pg = d.paper_group.astype(str).to_numpy()
    blocked = np.isin(pg, np.unique(pg[is_tp]))
    if check:
        assert test.sum() == N_TEST_ROWS, f"split.masks: {test.sum()} test rows, expected {N_TEST_ROWS}"
        assert len(np.unique(paper[test])) == N_TEST_PAPERS
    out = {"test": test, "blocked": blocked, "dev": ~blocked, "paper": paper, "family": G}
    tc = test_compound_rows(d.compound, d.inchikey_skeleton, d, out)
    out["dev_newcomp"] = out["dev"] & ~tc
    c, k = d.compound.astype(str).to_numpy(), d.inchikey_skeleton.astype(str).to_numpy()
    dv = out["dev"]
    out["seen"] = test & (np.isin(c, np.unique(c[dv])) | np.isin(k, np.unique(k[dv])))
    return out


def test_compound_rows(compound, skeleton, d, m):
    """Rows (of any frame, given its compound keys and InChIKey skeletons) that hold a compound of the test rows of d:
    same compound key or same skeleton (a salt and its parent count as one compound)."""
    c, k = d.compound.astype(str).to_numpy(), d.inchikey_skeleton.astype(str).to_numpy()
    tc, tk = set(c[m["test"]]) - {"", "nan"}, set(k[m["test"]]) - {"", "nan"}
    return (np.isin(np.asarray(compound).astype(str), list(tc)) | np.isin(np.asarray(skeleton).astype(str), list(tk)))


def dev_folds(d, k=5, seed=0, groups=None, dev=None):
    dev = masks(d)["dev"] if dev is None else dev
    g = d.paper_group.astype(str).to_numpy() if groups is None else np.asarray(groups).astype(str)
    f = np.full(len(d), -2)
    f[dev] = group_folds(g[dev], k, seed)
    return f


if __name__ == "__main__":
    from data import load
    d = load()
    m = masks(d)
    print(f"{len(d)} rows; test rows {m['test'].sum()}; "
          f"blocked rows {m['blocked'].sum()} (outside the test rows {(m['blocked'] & ~m['test']).sum()}); "
          f"development rows {m['dev'].sum()}, papers {len(np.unique(m['paper'][m['dev']]))}; without the test compounds "
          f"{m['dev_newcomp'].sum()} rows ({(m['dev'] & ~m['dev_newcomp']).sum()} removed); test rows of compounds seen in "
          f"development {m['seen'].sum()}")

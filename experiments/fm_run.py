"""FM: one corrosion model over all data ("foundation model"), several architectures, several ways to hold data out.

    python fm_run.py --split S --arm A [--rep R] [--ctx N] [--out DIR] [--without X] [--settings N] [--epochs N]
                     [--quick] [--force]

One call = one cell (split, arm, repetition); it writes out-of-fold predictions of every test row to
<data.CACHE>/fm_pred/<split>__<label>__rep<R>.parquet (--out: <data.CACHE>/<DIR>/ instead) and skips the cell if that
file exists. The reader scripts score the cells.

Splits (what the model has never seen when it predicts a row). Folds: models.group_folds (random),
5 folds, seed = repetition:

    random     nothing: rows at random                                       (comparability with the literature)
    compound   the inhibitor (data.load: compound_key, the metal of a salt kept). A salt and its organic parent count as
               two compounds although their molecule inputs are the same (about 5 % of the test rows have their parent
               in training): the split is partly a "new cation" hold-out
    compound_parent  the inhibitor with every compound of the same parent structure (data.load: compound_parent)
    scaffold   the inhibitor's Bemis-Murcko scaffold (merged over shared compound_key and InChIKey skeleton)
    cluster    a Butina cluster of Morgan fingerprints, Tanimoto distance 0.6 (h_splits.cluster_groups)
    study      the paper; papers linked by `repeats_values_of` count as one (data.load: paper_group)
    author     the group of authors: papers sharing >= 2 authors, connected (h_splits.author_groups).
               author<n>: >= n shared authors. Papers without authors (ExCorr 1, CORDATA, added rows) are their own group.
               With >= 2 one component holds a quarter of the rows (chaining through prolific groups and common
               surnames): it is always about one fold, and repetitions vary little; author3 is the
               balanced variant (largest group 8 %)
    alloy      the alloy family: every family with >= 300 rows is one fold, the small ones share three folds
               (group_folds, seed = repetition): 95 % of the test rows sit in fixed folds
    metal      the base metal: Fe, Al, Cu, Mg, Zn one fold each, the other metals together
    time       rolling origin: the rows of 2016-17, 2018-19, 2020-21 and 2022 on are each predicted by a model
               trained on the papers published before 2016, 2018, 2020, 2022 (h_splits.ORIGINS); the year of a row is the
               latest year of its paper; rows before 2016 are training rows only, rows without a year are not used.
    time2020   one cut: train on papers before 2020, predict the papers from 2020 on

The folds of metal, time and time2020 (and of the large families of alloy) are the same in every repetition; only the
model seed changes (FIXED_FOLDS; no SD-based interval is reported for them).

Rows the build marks as repeating the values of another paper (`repeats_values_of`) are not in data.load(), and the
papers they link form one group of the paper and author hold-outs, so marked duplicate publications stay on one side.
Unmarked repeats are not caught.

Arms: <model> or <model>@<material variant>. Material variants (data.MATERIALS): family, base, base+comp,
base+comp_stated, family+comp, none. Without "@" the arm uses data.MATERIAL_DEFAULT; the label then has no "@"
(e.g. "lgbm_sar"), but the material variant is written into the prediction file (column `material`) and a cell whose
file holds another variant is computed again instead of being skipped. base+block is a control
(source block as input).

    mean               training mean
    lgbm_cond          LightGBM, conditions + material, no molecule block; the concentration in mM, which for the
                       31 % of rows printed in mass units carries the molar mass
    lgbm_cond_printed  LightGBM, conditions + material, the concentration as printed (log10 in its unit class + the
                       class: molar / mass / percent / none; data.PRINTED_COND): no molar mass in the inputs.
                       The conditions a lab chooses still correlate with the size of its inhibitor.
    lgbm               LightGBM, RDKit descriptors + Morgan counts + active_metal + conditions + material
    lgbm_sar           LightGBM, the compact molecule description (sar.py: 13 numbers + 33 groups) + active_metal
    lgbm_tuned, lgbm_sar_tuned
                       the same, settings chosen per outer fold by an inner group cross-validation on the training
                       rows only (3 inner folds over the groups of the split, --settings random settings, default 20;
                       models.lgbm_inner_tuned). The chosen settings go to <label>__rep<R>__settings.csv
    mlp, mlp_sar, dmpnn
                       networks (gnn.py), fixed setting of the first FM suite, untuned
    mlp_tuned, mlp_sar_tuned, dmpnn_tuned
                       the networks with the setting chosen per outer fold among --settings (default 12) settings by
                       the validation RMSE on 10 % of the training groups (gnn.fit_predict_tuned). Setting 0 is the
                       untuned one, so such a cell also writes the cell of the untuned arm if it does not exist.
    tabpfn             TabPFN v3.5 on descriptors + Morgan counts + conditions + material; context = seeded sample of
                       --ctx training rows (default 10,000; another value goes into the label, e.g. tabpfn50k)
    tabpfn_sar         TabPFN v3.5 on the inputs of lgbm_sar

--without computed|figure (sensitivity runs): the training rows leave out the efficiencies computed by us
(`ie_computed`, else `inferred_fields` containing "ie_percent": the 107 Delft rows) or the values read from figures
(`value_from_figure`); the test rows stay the same, so the cell is comparable with the arm without it. Label suffix
"-wo_<X>".

--noion: the arms lgbm, lgbm_sar, tabpfn, tabpfn_sar without active_metal (label suffix "-noion"), to measure what the
metal of a salt adds. Refused for other arms.
Target d.y = IP with accelerators kept (data.TARGET); NO prediction is clipped. Every split works on the
development rows only (split.masks): the rows of the paper groups of the 10 steel test papers are in no training set
and no test fold. Split "final": one fit on all development rows (tuning, early stopping and inner validation on
them only), predictions of the 684 test rows (fold 0); this is the split of the model-family arms of g_arms.py.
--newcomp (with --split final; the paper split: test papers, linked papers and test compounds removed from training): the development
rows of every test compound (split.masks dev_newcomp: same compound key or InChIKey skeleton) are not trained on;
label suffix "-newcomp".
--frame all (the hold-out variant scored on the 10 steel test papers, n_holdouts_test.py):
the folds are drawn over ALL rows of data.load() (development rows AND the rows of the test papers' paper groups),
nothing is blocked, and the rows of the test papers are predicted out of fold like any other row. The test papers are
then in training folds: an analysis only; no model choice, tuning, description or setting may read these files.
Default output folder cache/fm_pred_tp/ (the folder cache/fm_pred is refused), and the files carry a column
`frame` = "all". Without --frame (= dev) nothing changes.
Split study_newcomp: the folds of study, and every training row whose compound key or InChIKey skeleton
occurs in the held-out fold removed (the mechanism of t_cells.newcomp_cv: "new paper and new compounds").
Split study_newtest (--frame all only): the folds of study, and every training row whose compound key or
InChIKey skeleton occurs in the held-out TEST rows (split.masks test) of the fold removed (the rule of g_main's
"new paper and new compounds", per fold).
--quick: first test fold only (tuned arms: 3 settings unless --settings is given), file name gets a __quick suffix.
--epochs: epochs of the network arms (default 30; for smoke tests).
"""
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

import rankm
from data import CACHE, MATERIAL_DEFAULT, MATERIALS, design, load
from h_splits import flagged
from models import fit_predict, group_folds, lgbm_inner_tuned, scores

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
QUICK = "--quick" in sys.argv
NETS = ("dmpnn", "mlp", "mlp_sar")
BIG_METALS = ["Fe", "Al", "Cu", "Mg", "Zn"]
FIXED_FOLDS = ("metal", "time", "time2020", "alloy")      # folds (mostly) the same in every repetition


def arg(name, default):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


SPLIT, ARM, REP, CTX = arg("--split", "scaffold"), arg("--arm", "lgbm"), int(arg("--rep", 0)), int(arg("--ctx", 10_000))
WITHOUT = arg("--without", "")
NOION = "--noion" in sys.argv
NEWCOMP = "--newcomp" in sys.argv    # split final only; every development row of a test compound out of training
FRAME = arg("--frame", "dev")        # "all" = folds over all rows, test papers included (n_holdouts_test.py)
assert FRAME in ("dev", "all"), f"unknown --frame {FRAME}"
MODEL, MAT = (ARM.split("@") + [None])[:2]
TUNED = MODEL.endswith("_tuned")
BASE = MODEL[:-6] if TUNED else MODEL
N_SET = int(arg("--settings", 3 if QUICK else (20 if BASE.startswith("lgbm") else 12)))
EPOCHS = int(arg("--epochs", 30))
NET_KW = {k: float(arg(f"--{k}", v)) for k, v in (("lr", 2e-4), ("drop", 0.2), ("wd", 1e-3))}   # untuned network arms
KNOWN = {"mean", "lgbm_cond", "lgbm_cond_printed", "lgbm", "lgbm_sar", "tabpfn", "tabpfn_sar", *NETS}
assert BASE in KNOWN and (not TUNED or BASE in ("lgbm", "lgbm_sar", *NETS)), f"unknown arm {ARM}"
assert MAT is None or MAT in MATERIALS, f"unknown material variant {MAT}"
assert WITHOUT in ("", "computed", "figure"), f"unknown --without {WITHOUT}"
assert not NOION or BASE in ("lgbm", "lgbm_sar", "tabpfn", "tabpfn_sar"), "--noion only for lgbm, lgbm_sar, tabpfn*"
t0 = time.time()


def log(msg):
    print(f"{msg} ({time.time() - t0:.0f} s)", flush=True)


def make_folds(d, split, rep):
    """(fold per row, groups for early stopping / inner validation, training mask per test fold).
    Folds >= 0 are test folds; -1: training rows that are never tested; -2: rows that are not used."""
    def complement(folds):
        return {j: (folds != j) & (folds >= -1) for j in np.unique(folds[folds >= 0])}

    # every split works on the development rows only (split.masks dev); the rows
    # of the paper groups of the 10 steel test papers are -2 (not used). Split "final": the test rows are fold 0, the
    # development rows train (-1), the other blocked rows are not used.
    import split as tsplit
    mk = tsplit.masks(d)
    dev = mk["dev"] if FRAME == "dev" else np.ones(len(d), bool)     # --frame all: every row

    def dev_only(g):
        f = np.full(len(d), -2)
        f[dev] = group_folds(np.asarray(g)[dev], 5, rep)
        return f

    paper = d.paper_group.astype(str).to_numpy() if "paper_group" in d else rankm.paper_key(d).astype(str).to_numpy()
    if split == "final":
        f = np.where(mk["test"], 0, np.where(dev, -1, -2))
        return f, paper, complement(f)
    if split == "random":
        f = dev_only(d.sample_id.astype(str).to_numpy())
        return f, d.sample_id.to_numpy(), complement(f)
    if split in ("compound", "compound_parent", "scaffold"):
        g = d[split].astype(str).to_numpy()
        f = dev_only(g)
        return f, g, complement(f)
    if split == "study":
        f = dev_only(paper)
        return f, paper, complement(f)
    if split in ("study_newcomp", "study_newtest"):
        # folds of study; study_newcomp: training rows of a compound of the held-out fold removed (t_cells);
        # study_newtest (--frame all only): training rows of a compound of the held-out TEST rows removed (the rule of
        # split.masks dev_newcomp / g_main, applied per fold)
        f = dev_only(paper)
        c, k = d.compound.astype(str).to_numpy(), d.inchikey_skeleton.astype(str).to_numpy()
        if split == "study_newtest" and FRAME != "all":
            raise SystemExit("--split study_newtest needs --frame all (no test rows are held out in the development frame)")
        src = {j: (f == j) & (mk["test"] if split == "study_newtest" else True) for j in np.unique(f[f >= 0])}
        tr = {j: t & ~(np.isin(c, np.unique(c[src[j]])) | np.isin(k, np.unique(k[src[j]])))
              for j, t in complement(f).items()}
        return f, paper, tr
    if split == "cluster":
        import h_splits
        g = h_splits.cluster_groups(d)
        f = dev_only(g)
        return f, g, complement(f)
    if split.startswith("author"):
        import h_splits
        g = h_splits.author_groups(d, int(split[6:] or 2))
        f = dev_only(g)
        return f, g, complement(f)
    if split == "alloy":
        if "alloy_family" not in d.columns:
            raise SystemExit("--split alloy needs the column alloy_family, which this build does not have")
        fam = d.alloy_family.astype(str)
        n = fam.value_counts()
        big = sorted(n[n >= 300].index)
        small = group_folds(fam[~fam.isin(big)], 3, rep)
        f = np.array(fam.map({a: i for i, a in enumerate(big)}), dtype=float)
        f[~fam.isin(big).to_numpy()] = len(big) + small
        f = f.astype(int)
        return f, d.scaffold.astype(str).to_numpy(), complement(f)
    if split == "metal":
        base = d.BaseMaterial.astype(str)
        f = base.map({m: i for i, m in enumerate(BIG_METALS)}).fillna(len(BIG_METALS)).astype(int).to_numpy()
        return f, d.scaffold.astype(str).to_numpy(), complement(f)
    if split in ("time", "time2020"):
        import h_splits
        origins = h_splits.ORIGINS if split == "time" else [h_splits.TIME_CUT]
        f, year = h_splits.time_periods(d, origins)
        return f, paper, {j: (year < origins[j]) for j in range(len(origins)) if (f == j).any()}
    raise ValueError(split)


def fold_names(d, split, folds):
    test = [j for j in np.unique(folds) if j >= 0]
    if split == "alloy":
        fam = d.alloy_family.astype(str)
        return {j: (fam[folds == j].iloc[0] if fam[folds == j].nunique() == 1 else "small families") for j in test}
    if split == "metal":
        return {j: (BIG_METALS[j] if j < len(BIG_METALS) else "other metals") for j in test}
    if split in ("time", "time2020"):
        import h_splits
        o = h_splits.ORIGINS if split == "time" else [h_splits.TIME_CUT]
        return {j: f"{o[j]}-{o[j + 1] - 1}" if j + 1 < len(o) else f"{o[j]} on" for j in test}
    return {j: f"fold {j}" for j in test}


def load_env():
    """KEY=VALUE lines of the repository's git-ignored .env into os.environ (the TabPFN token); never printed."""
    f = ROOT / ".env"
    if f.exists():
        for line in f.read_text(encoding="utf-8").splitlines():
            if "=" in line and not line.lstrip().startswith("#"):
                k, v = line.split("=", 1)
                os.environ.setdefault(k.strip(), v.strip().strip('"'))


def tabpfn_fit_predict(Xtr, ytr, Xte, seed):
    load_env()
    import torch
    from tabpfn import TabPFNRegressor
    from tabpfn.constants import ModelVersion
    X = pd.concat([Xtr, Xte], ignore_index=True)
    cats = [c for c in X.columns if str(X[c].dtype) == "category"]
    for c in cats:
        X[c] = X[c].cat.codes.astype(np.float32).where(X[c].notna())
    A = np.clip(X.to_numpy(np.float32), -1e6, 1e6)
    m = TabPFNRegressor.create_default_for_version(ModelVersion.V3_5, random_state=seed,
                                                   device="cuda" if torch.cuda.is_available() else "cpu",
                                                   categorical_features_indices=[X.columns.get_loc(c) for c in cats],
                                                   ignore_pretraining_limits=True)
    m.fit(A[:len(Xtr)], ytr)
    Ate = A[len(Xtr):]
    return np.concatenate([m.predict(Ate[s:s + 2048]) for s in range(0, len(Ate), 2048)])


def features(d, base, mat, ion=True):
    mat_blocks = ("mat",) if mat is None else (f"mat:{mat}",)
    if base == "lgbm_cond":
        return design(d, ("cond",) + mat_blocks)
    if base == "lgbm_cond_printed":
        return design(d, ("cond_printed",) + mat_blocks)
    if base in ("lgbm", "tabpfn"):
        X = design(d, ("mol", "cond") + mat_blocks)
        return X if ion else X.drop(columns="active_metal")
    if base in ("lgbm_sar", "tabpfn_sar"):
        import sar
        X = pd.concat([sar.features(d), design(d, (("ion",) if ion else ()) + ("cond",) + mat_blocks)], axis=1)
        return X.set_axis([f"f{i}" for i in range(X.shape[1])], axis=1)   # LightGBM refuses ":" and "/" in names
    return None


if __name__ == "__main__":
    out = CACHE / arg("--out", "fm_pred" if FRAME == "dev" else "fm_pred_tp")
    if FRAME == "all" and out.name == "fm_pred":
        raise SystemExit("--frame all writes outside cache/fm_pred (default cache/fm_pred_tp)")
    if FRAME == "all" and SPLIT == "final":
        raise SystemExit("--frame all is for the cross-validation splits, not for --split final")
    out.mkdir(parents=True, exist_ok=True)
    LABEL = ARM if not MODEL.startswith("tabpfn") or CTX == 10_000 else ARM.replace(MODEL, f"{MODEL}{CTX // 1000}k", 1)
    LABEL += (f"-wo_{WITHOUT}" if WITHOUT else "") + ("-noion" if NOION else "") + ("-newcomp" if NEWCOMP else "")
    if NEWCOMP and SPLIT != "final":
        raise SystemExit("--newcomp only with --split final")
    tail = f"__rep{REP}{'__quick' if QUICK else ''}"
    target = out / f"{SPLIT}__{LABEL}{tail}.parquet"
    MAT_USED = MAT or MATERIAL_DEFAULT
    if target.exists() and "--force" not in sys.argv:
        old = pd.read_parquet(target, columns=None)
        if "material" in old and old.material.iloc[0] == MAT_USED:
            print(f"{target.name} exists, nothing to do")
            sys.exit(0)
        print(f"{target.name} exists with material {old.material.iloc[0] if 'material' in old else '(unknown)'}, "
              f"computed again with {MAT_USED}")

    d = load()
    y = d.y.to_numpy()
    folds, val_groups, train_of = make_folds(d, SPLIT, REP)
    import split as tsplit
    _mk = tsplit.masks(d)
    if FRAME == "all":              # every row in the frame, the test papers included (analysis only)
        train_of = {j: t & (folds >= -1) for j, t in train_of.items() if (folds == j).any()}
    else:
        if SPLIT != "final":            # alloy / metal / time: the blocked rows are neither tested nor trained on
            folds = np.where(_mk["blocked"], -2, folds)
        train_of = {j: t & _mk["dev_newcomp" if NEWCOMP else "dev"] for j, t in train_of.items() if (folds == j).any()}
        assert all(not (t & _mk["blocked"]).any() for t in train_of.values()), "a training set holds rows of the steel test papers' groups"
    names = fold_names(d, SPLIT, folds)
    drop = flagged(d, WITHOUT)
    log(f"{len(d)} rows, split {SPLIT} ({len(names)} test folds, {int((folds >= 0).sum())} test rows), arm {LABEL}, "
        f"material {MAT_USED}, rep {REP}" + (f", {int(drop.sum())} flagged rows left out of training" if WITHOUT else ""))
    gs = pd.Series(np.asarray(val_groups)).value_counts()
    sz = np.bincount(folds[folds >= 0])
    log(f"largest group {gs.iloc[0]} rows ({gs.iloc[0] / len(d):.1%}); test fold sizes {sz.min()}-{sz.max()}"
        + ("; folds fixed, repetitions change only the seed" if SPLIT in FIXED_FOLDS else ""))
    X = features(d, BASE, MAT, ion=not NOION)
    if BASE in NETS:
        import gnn
        mols = gnn.Molecules(d, graphs=BASE == "dmpnn")
        num, hot = gnn.cond_matrix(d, MAT)
        log(f"{len(mols.smiles)} parent structures, {num.shape[1]} numeric and {hot.shape[1]} one-hot inputs, device {gnn.DEV}")

    pred = np.full(len(y), np.nan)
    pred0 = np.full(len(y), np.nan)               # tuned networks: setting 0 = the untuned arm
    chosen = []
    for j in (list(names)[:1] if QUICK else names):
        te, tr = folds == j, train_of[j] & ~drop
        assert not (te & tr).any()
        if BASE == "mean":
            pred[te] = y[tr].mean()
        elif BASE in NETS and TUNED:
            pred[te], pred0[te], tab = gnn.fit_predict_tuned(mols, num, hot, y, tr, te, val_groups, encoder=BASE, seed=REP,
                                                             n_settings=N_SET, epochs=EPOCHS, log=log)
            chosen.append(tab.assign(fold=j, chosen=tab.val_rmse == tab.val_rmse.min()))
        elif BASE in NETS:
            pred[te] = gnn.fit_predict(mols, num, hot, y, tr, te, val_groups, encoder=BASE, seed=REP, epochs=EPOCHS,
                                       log=log if QUICK else None, **NET_KW)
        elif BASE.startswith("tabpfn"):
            tri = np.flatnonzero(tr)
            if len(tri) > CTX:
                tri = np.random.default_rng(REP * 100 + int(j)).choice(tri, CTX, replace=False)
            pred[te] = tabpfn_fit_predict(X.iloc[tri], y[tri], X[te], seed=REP)     # no clipping (IP target)
        elif TUNED:
            p_te, best, tab = lgbm_inner_tuned(X[tr], y[tr], np.asarray(val_groups)[tr], X[te], seed=REP,
                                               n_settings=N_SET, log=log)
            pred[te] = p_te
            chosen.append(tab.assign(fold=j, chosen=tab.inner_rmse == tab.inner_rmse.min()))
            log(f"  fold {j}: chosen {best}")
        else:
            pred[te] = fit_predict(X[tr], y[tr], X[te], "lgbm", seed=REP)
        s = scores(y[te], pred[te])
        log(f"  {names[j]}: n {s['n']}, R2 {s['r2']:.3f}, MAE {s['mae']:.3f} IP (trained on {int(tr.sum())} rows)")
    s = scores(y, pred)
    log(f"{SPLIT} {LABEL} rep {REP}: R2 {s['r2']:.3f}, MAE {s['mae']:.3f} IP, rho {s['rho']:.2f} on {s['n']} rows")
    keep = ~np.isnan(pred)
    VARIANT = "newcomp" if NEWCOMP else "dev"           # training variant written with the predictions (guard of the readers)
    res = pd.DataFrame({"sample_id": d.sample_id[keep], "fold": folds[keep], "pred": pred[keep],
                        "material": MAT_USED, "train_variant": VARIANT})
    if FRAME == "all":                                   # the dev-frame files keep their columns
        res["frame"] = "all"
    res.to_parquet(target, index=False)
    if chosen:
        pd.concat(chosen).to_csv(out / f"{SPLIT}__{LABEL}{tail}__settings.csv", index=False)
    if BASE in NETS and TUNED:
        # the untuned "setting 0" file carries the same suffixes as the tuned cell (-newcomp included)
        t0_label = ARM.replace(MODEL, BASE, 1) + (f"-wo_{WITHOUT}" if WITHOUT else "") + ("-newcomp" if NEWCOMP else "")
        t0_file = out / f"{SPLIT}__{t0_label}{tail}.parquet"
        if not t0_file.exists():
            pd.DataFrame({"sample_id": d.sample_id[keep], "fold": folds[keep], "pred": pred0[keep],
                          "material": MAT_USED, "train_variant": VARIANT}).to_parquet(t0_file, index=False)
            log(f"untuned setting 0 written as {t0_file.name}")

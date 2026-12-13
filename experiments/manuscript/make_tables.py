"""Figures and tables of the manuscript, and its references when a manuscript.tex sits next to this script (not
distributed), from the files of ../ (the experiments folder). Run before LaTeX:

    python make_tables.py

Figures are the n_* figures of ../figs (copied under their own names); tables are written as tables/n_*.tex from the
n_* / g_* / fm_* result files. A figure or table whose inputs are not there yet (hold-outs, material description,
fine-tuning) is listed as waiting and skipped. No archive folder is read (p_common.check_folder -> data.no_archive).

references.bib   the cited entries of the bibliography file REFS (not distributed) plus the entries in EXTRA below
figs/n_*.pdf     copies of the figures in FIGURES, each newer than results/BUILD.txt and MATERIAL.txt
tables/n_*.tex   n_t1_blocks, n_s_testpapers, n_s_models, n_s_validation, n_s_holdouts, n_s_material, n_s_families,
                 n_s_alloys, n_s_alloys_base
"""
import re
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EXP = HERE.parent
sys.path.insert(0, str(EXP))
from p_common import FIGS, RES, check_main, need  # noqa: E402
import score  # noqa: E402

REFS = HERE.parents[2] / "docs" / "papers" / "refs_p2.bib"
(HERE / "tables").mkdir(exist_ok=True)
(HERE / "figs").mkdir(exist_ok=True)

EXTRA = r"""
@misc{Gong2026dataset,
  title = {Corrosion inhibitor dataset from 5,597 literature},
  author = {Gong, Haiyan and Zhang, Dawei and Ma, Lingwei},
  year = {2026},
  howpublished = {Mendeley Data, version 2},
  note = {doi: 10.17632/wm65mb6p29.2}
}

@article{Busch2026different,
  title = {Different alloy, Different story? Impact of transfer learning on predictive models for in silico screening of {Mg} dissolution modulators},
  author = {Busch, Matthias and Tacke, Marius and Lamaka, Sviatlana V. and Zheludkevich, Mikhail L. and Cyron, Christian J. and Aydin, Roland C. and Feiler, Christian},
  year = {2026},
  journal = {Corrosion Science},
  volume = {273},
  pages = {114276},
  doi = {10.1016/j.corsci.2026.114276}
}

@misc{Ozkan2025dataset,
  title = {Dataset for {PhD} Dissertation: Corrosion Inhibition of Aerospace Alloys Through Organic Molecules},
  author = {{\"O}zkan, Can},
  year = {2025},
  howpublished = {4TU.ResearchData},
  note = {doi: 10.4121/4de7f57f-b694-4cf1-b8a5-69c10e865568.v1}
}

@inproceedings{Ke2017lightgbm,
  title = {{LightGBM}: A Highly Efficient Gradient Boosting Decision Tree},
  author = {Ke, Guolin and Meng, Qi and Finley, Thomas and Wang, Taifeng and Chen, Wei and Ma, Weidong and Ye, Qiwei and Liu, Tie-Yan},
  booktitle = {Advances in Neural Information Processing Systems},
  volume = {30},
  year = {2017}
}

@inproceedings{Lundberg2017unified,
  title = {A Unified Approach to Interpreting Model Predictions},
  author = {Lundberg, Scott M. and Lee, Su-In},
  booktitle = {Advances in Neural Information Processing Systems},
  volume = {30},
  year = {2017}
}

@article{Lundberg2020local,
  title = {From local explanations to global understanding with explainable {AI} for trees},
  author = {Lundberg, Scott M. and Erion, Gabriel and Chen, Hugh and DeGrave, Alex and Prutkin, Jordan M. and Nair, Bala and Katz, Ronit and Himmelfarb, Jonathan and Bansal, Nisha and Lee, Su-In},
  journal = {Nature Machine Intelligence},
  volume = {2},
  number = {1},
  pages = {56--67},
  year = {2020},
  doi = {10.1038/s42256-019-0138-9}
}

@misc{RDKit,
  author = {Landrum, Greg},
  title = {{RDKit}: Open-source cheminformatics},
  year = {2026},
  url = {https://www.rdkit.org},
  note = {Release DOIs under 10.5281/zenodo.591637}
}
"""


def references():
    tex = (HERE / "manuscript.tex").read_text(encoding="utf-8")
    keys = set()
    for m in re.finditer(r"\\cite[pt]?\{([^}]*)\}", tex):
        keys |= {k.strip() for k in m.group(1).split(",")}
    bib = REFS.read_text(encoding="utf-8")
    entries = {m.group(1): m.group(0) for m in re.finditer(r"@\w+\{([^,]+),.*?\n\}", bib, re.S)}
    # refs_checked.bib: the entries verified against the sources; they win
    checked = {m.group(1): m.group(0) for m in re.finditer(r"@\w+\{([^,]+),.*?\n\}", (HERE / "refs_checked.bib").read_text(encoding="utf-8"), re.S)}
    entries.update(checked)
    extra_keys = {m.group(1) for m in re.finditer(r"@\w+\{([^,]+),", EXTRA)}
    missing = sorted(k for k in keys if k not in entries and k not in extra_keys)
    assert not missing, f"cited but not in a bib file: {missing}"
    extra = {m.group(1): m.group(0) for m in re.finditer(r"@\w+\{([^,]+),.*?\n\}", EXTRA, re.S)}
    out = [entries[k] if k in entries else extra[k] for k in sorted(keys)]
    # plainnat lower-cases titles: keep them as written
    out = [re.sub(r"(\n\s*title\s*=\s*)\{(.*?)\}(,?\n)", lambda q: q.group(1) + ("{" + q.group(2) + "}" if q.group(2).startswith("{") and q.group(2).endswith("}") else "{{" + q.group(2) + "}}") + q.group(3),
                  e, flags=re.S) for e in out]
    import unicodedata
    (HERE / "references.bib").write_text(unicodedata.normalize("NFC", "\n\n".join(out)) + "\n", encoding="utf-8")
    print(f"references.bib: {len(keys)} cited keys")


# ---------------------------------------------------------------- figures
# The figures of the paper, drawn by the n_ scripts of ../ (n_style.py). Each must exist in figs/ and be newer than
# results/BUILD.txt and MATERIAL.txt; a figure whose inputs are not there yet is listed as waiting and not copied.
FIGURES = {"n_flow": "n_flow.py", "n_dataset": "n_dataset.py", "n_s1_overview": "s1_stats.py",
           "n_results1": "n_results1.py", "n_transfer": "n_transfer.py", "n_fewshot_sar_base": "n_transfer.py",
           "n_fewshot_sar_family": "n_transfer.py", "n_design": "n_design.py",
           "n_holdouts": "n_holdouts.py (waits for the hold-out cells until they are fetched)",
           "n_holdouts_test": "n_holdouts_test.py",
           "n_noise": "n_noise.py", "n_scatter": "n_noise.py", "n_finetune": "fm_finetune_report.py (waits for stage 2)",
           "n_mining": "n_mining.py",
           # appendix figures that replace the tables n_s_validation + n_s_material, n_s_models, n_s_families and
           # n_s_alloys_base + n_s_alloys; drawn from the same result files
           "n_s_inputs": "n_s_figs.py", "n_s_modelfam": "n_s_figs.py", "n_s_famcv": "n_s_figs.py",
           "n_s_gains": "n_s_figs.py"}


def figures():
    copied, waiting = [], []
    for n, by in FIGURES.items():
        f = FIGS / f"{n}.pdf"
        if not f.exists():
            waiting.append(f"{n} ({by})")
            continue
        for g in (RES / "BUILD.txt", RES / "MATERIAL.txt"):
            if f.stat().st_mtime < g.stat().st_mtime - 1:
                raise SystemExit(f"{f} is older than {g}: draw it again ({by})")
        shutil.copy2(f, HERE / "figs" / f.name)
        copied.append(n)
    print("figs copied:", ", ".join(copied))
    if waiting:
        print("figs waiting:", "; ".join(waiting))
    return copied


def stale_includes(copied):
    """Every \\includegraphics of manuscript.tex that this run did not write (reported, nothing changed)."""
    tex = (HERE / "manuscript.tex").read_text(encoding="utf-8")
    tex = re.sub(r"(?<!\\)%[^\n]*", "", tex)
    inc = [m.group(1).strip() for m in re.finditer(r"\\includegraphics\s*(?:\[[^\]]*\])?\s*\{([^}]*)\}", tex)]
    want = {f"{n}.pdf" for n in copied}
    return [f for f in inc if (f if f.endswith(".pdf") else f + ".pdf") not in want]


def release_names(s):
    """The first release is printed as ExCorr 1.0; keys of result files keep their spelling."""
    return re.sub(r"ExCorr([~ ])1(?![\d.])", r"ExCorr\g<1>1.0", s)


def visible(s):
    return len(re.sub(r"\\[a-zA-Z]+|[${}^_\\,]", "", s))


def wrap_head(h, align, width):
    """A header cell on several lines (makecell), broken at spaces, so that a long label does not set the column width."""
    if not h or r"\multicolumn" in h or r"\makecell" in h or visible(h) <= width:
        return h
    out, cur = [], ""
    for w in h.split(" "):
        if cur and visible(cur + " " + w) > width:
            out.append(cur)
            cur = w
        else:
            cur = (cur + " " + w).strip()
    out.append(cur)
    return r"\makecell[b" + align + "]{" + (r"\\" + "{}").join(out) + "}"      # {}: a line may start with [ or *


def write(name, spec, header, rows, note=None, hw=12, long=False):
    """tables/<name>.tex holds the tabular; the note goes to tables/<name>_note.tex, which the caption of the table
    reads (no small print under a table). hw: longest line of a header cell in characters."""
    cols = re.findall(r"p\{[^}]*\}|[lcr]", re.sub(r">\{[^}]*\}", "", spec))
    al = ["l" if c[0] in "lp" else c for c in cols]
    heads = header if isinstance(header[0], list) else [header]
    hl = [r"\toprule"]
    for hrow in heads:
        full = len(hrow) == len(cols)                # a row with \multicolumn cells has fewer cells than columns
        hl += [" & ".join(wrap_head(h, al[i] if full else "c", hw) for i, h in enumerate(hrow)) + r" \\"]
    hl += [r"\midrule"]
    body = [(" & ".join(str(c) for c in r) + r" \\") if r != "mid" else r"\midrule" for r in rows]
    if long:        # a table over several pages; the manuscript defines \tablecaption (caption and label) before the input
        lines = ([r"\begin{longtable}{" + spec + "}", r"\tablecaption\\"] + hl + [r"\endfirsthead"] + hl + [r"\endhead"]
                 + [r"\bottomrule", r"\endfoot"] + body + [r"\end{longtable}"])
    else:
        lines = [r"\begin{tabular}{" + spec + "}"] + hl + body + [r"\bottomrule", r"\end{tabular}"]
    (HERE / "tables" / f"{name}.tex").write_text(release_names("\n".join(lines)) + "\n", encoding="utf-8")
    pn = HERE / "tables" / f"{name}_note.tex"
    if note:
        pn.write_text(release_names(note.strip()) + "%\n", encoding="utf-8")
    elif pn.exists():
        pn.unlink()


def esc(s):
    return str(s).replace("%", r"\%").replace("&", r"\&").replace("_", r"\_")


def num(v, d=3, plus=False):
    if v is None or pd.isna(v):
        return "--"
    s = f"{v:+.{d}f}" if plus else f"{v:.{d}f}"
    return "$" + s + "$"


def thou(v):
    return f"{int(round(v)):,}".replace(",", "{,}")


TOUCH = r"$^{\circ}$"
TOUCH_NOTE = r" $^{\circ}$: borderline significant (an end of the interval lies within 0.01 of 0)."


def ci(v, lo, hi, d=3, plus=False, stack=False, first=""):
    """value (lo to hi); for a difference (plus=True) the mark TOUCH when score.reading says 'touches 0' (one rule).
    stack: the interval in a second line of the cell (narrow tables); first: text after the value in the first line."""
    if pd.isna(v):
        return "--"
    if pd.isna(lo):
        return num(v, d, plus) + first
    mark = TOUCH if plus and score.reading(lo, hi) == "touches 0" else ""
    if stack:
        return r"\makecell[t]{" + num(v, d, plus) + mark + first + r"\\(" + f"{num(lo, d, plus)}, {num(hi, d, plus)})" + "}"
    return f"{num(v, d, plus)} ({num(lo, d, plus)} to {num(hi, d, plus)})" + mark + first


def multi(n, text):
    return r"\multicolumn{" + str(n) + r"}{l}{\textit{" + text + "}}"


OWN_NAMES = {"own": "default", "own_reg": "small", "own_mid": "medium", "own_mean": "mean of own rows",
             "own_mean_med": "mean per medium", "own_cv": "chosen by inner CV"}
COMPARE = (("ExCorr 1", (("released", "whole release as published"), ("released: kept", "shared measurements, published values"),
                         ("v1", "the same, corrected"), ("v2", "ExCorr 2.0"))),
           ("CORDATA", (("cordata, all", "whole collection as published"), ("pairs: as published", "shared measurements, published values"),
                        ("pairs: corrected", "the same, corrected"), ("v2", "ExCorr 2.0"))),
           ("Gong et al.", (("mendeley, all papers", "whole collection as published"), ("pairs: as published", "shared measurements, published values"),
                            ("pairs: corrected", "the same, corrected"), ("v2", "ExCorr 2.0"))))
HOLDOUTS = [("random", "random rows"), ("compound", "compound"), ("compound_parent", "compound with its parent structure"),
            ("scaffold", "scaffold"), ("cluster", "Butina cluster"), ("study", "paper"), ("author3", "author group ($\\geq 3$ shared)"),
            ("alloy", "alloy family"), ("metal", "base metal"), ("time", "time (rolling origin)"), ("time2020", "time (from 2020)")]
HEAD = "new paper and new compounds"


def tables():
    done, waits = [], []

    def have(name, by):
        p = RES / name
        if not p.exists():
            waits.append(f"{name} ({by})")
            return None
        return need(p, by)

    # Table 1: blocks
    if have("p_table1.csv", "s1_stats.py, p_tables.py"):
        t = pd.read_csv(RES / "p_table1.csv", dtype=str)
        rows = [[esc(r.block), *(r[c].replace(",", "{,}") for c in ("values (all rows)", "default filter", "experiments", "papers (experiments)",
                                                                      "compounds (experiments)", "structures (default filter)")),
                 esc(r["main base metals (default filter, share of values)"]), r["median IE as printed (experiments, %)"]] for _, r in t.iterrows()]
        rows.insert(len(rows) - 1, "mid")
        write("n_t1_blocks", "lrrrrrrp{2.3cm}r", [["", r"\multicolumn{3}{c}{Values}", r"\multicolumn{2}{c}{Experiments}", "Default filter", "Default filter",
                                            "Experiments"],
                                           ["Block", "all rows", "default filter", "experiments", "papers", "compounds", "structures",
                                            "main base metals", "median IE as printed (\\%)"]], rows)
        done.append("n_t1_blocks")

    # no table of the earlier collections here; their numbers are in
    # results/n_results1_table.csv and n_results1_numbers.txt

    # model families (appendix)
    if have("n_models_table.csv", "g_arms.py, n_models.py"):
        t = pd.read_csv(RES / "n_models_table.csv")
        rows = []
        for _, r in t.iterrows():
            # names by split; "main model" -> "compact model (LightGBM)"
            lab = r.arm.replace(" (g_main)", "").replace(" (fm_run)", ", second run")
            lab = "compact model (LightGBM)" if lab.startswith("main model") else lab
            row = [esc(lab)]
            for tag in ("headline", "new_paper"):
                if r.get(f"status_{tag}") != "scored":
                    row += ["pending", "", ""]
                    continue
                row += [ci(r[f'r2c_{tag}'], r[f'r2c_{tag}_lo'], r[f'r2c_{tag}_hi'], stack=True, first=f" [{int(r[f'seeds_{tag}'])}]"),
                        num(r[f"pairs_{tag}"]),
                        "--" if r.arm.startswith("main model") or pd.isna(r.get(f"d_r2c_{tag}")) else
                        ci(r[f"d_r2c_{tag}"], r[f"d_r2c_{tag}_lo"], r[f"d_r2c_{tag}_hi"], plus=True, stack=True)]
            rows.append(row)
        write("n_s_models", r">{\raggedright\arraybackslash}p{3.0cm}cccccc", [["", r"\multicolumn{3}{c}{paper split (test compounds removed)}", r"\multicolumn{3}{c}{test compounds kept}"],
                                               ["Model", "$R^2$ inside cells [seeds]", "pairs", r"$-$ compact model", "$R^2$ inside cells [seeds]", "pairs",
                                                r"$-$ compact model"]], rows, hw=16,
              note=r"Steel test set (the 10 steel test papers). In square brackets the number of seeds; under each value its 95 \% interval. "
                   r"Right: a check whose training data keep the rows of the test compounds. "
                   r"Intervals: papers and seeds resampled; differences to the compact model (LightGBM) of the same "
                   r"training data on matched seeds, paired." + TOUCH_NOTE)
        done.append("n_s_models")
    if have("n_models_validation.csv", "val_desc.py, n_models.py"):
        t = pd.read_csv(RES / "n_models_validation.csv")
        rows = [[esc(r.description), ci(r.r2c_steel, r.r2c_steel_lo, r.r2c_steel_hi), num(r.pairs_steel), num(r.r2c_nine),
                 "--" if pd.isna(r.get("d_r2c_steel")) else ci(r.d_r2c_steel, r.d_r2c_steel_lo, r.d_r2c_steel_hi, plus=True)]
                for _, r in t.iterrows()]
        write("n_s_validation", "lcccc", ["Molecule description", "$R^2$ inside cells, steel", "pairs, steel", "$R^2$ inside cells, nine families",
                                          r"$-$ compact, steel"], rows,
              note=r"Paper cross-validation over the development rows (5 folds over paper groups, "
                   + "/".join(str(int(x)) for x in sorted(set(pd.read_csv(RES / "val_desc.csv").seeds)))   # count from the file
                   + r" repetitions); 95 \% intervals, papers "
                   r"and repetitions resampled; differences paired." + TOUCH_NOTE)
        done.append("n_s_validation")

    # hold-outs (appendix)
    if have("n_holdouts.csv", "n_holdouts.py after the hold-out cells"):
        h = pd.read_csv(RES / "n_holdouts.csv")
        rows = []
        for s, lab in HOLDOUTS:
            for a, al in (("lgbm_sar", "compact"), ("lgbm_cond", "conditions only")):
                r = h[(h.split == s) & (h.arm_code == a)]
                if not len(r):
                    continue
                r = r.iloc[0]
                iv = bool(r.folds_vary)
                rows.append([lab if a == "lgbm_sar" else "", al, str(int(r.seeds)), num(r.r2_rows_all),
                             ci(r.r2c_steel, r.r2c_steel_lo if iv else float("nan"), r.r2c_steel_hi if iv else float("nan")),
                             num(r.pairs_steel), num(r.r2c_all), num(r.pairs_all)])
        write("n_s_holdouts", "llcccccc", ["Held out", "model", "rep.", "$R^2$, all rows", "$R^2$ inside cells, steel", "pairs, steel",
                                          "$R^2$ inside cells, all", "pairs, all"], rows,
              note=r"Development rows. Intervals (95 \%, papers and repetitions resampled) only where the folds are drawn again per repetition. "
                   r"$R^2$ inside cells and pairs are taken inside cells of one held-out fold, so the hold-outs are scored on different "
                   r"rows; the time hold-outs score only the papers after the cut. The compound hold-out keeps other forms of the same "
                   r"parent in training; the compound-with-parent hold-out is the strict version.")
        done.append("n_s_holdouts")

    # material description (appendix)
    if have("n_material.csv", "n_material.py after the material cells"):
        m = pd.read_csv(RES / "n_material.csv")
        dm = pd.read_csv(RES / "n_material_diff.csv").set_index("variant")
        rows = [[esc(r.variant), ci(r.r2c_steel, r.r2c_steel_lo, r.r2c_steel_hi), num(r.pairs_steel), num(r.r2c_all),
                 "--" if r.variant not in dm.index else ci(dm.d_r2c_steel[r.variant], dm.d_r2c_steel_lo[r.variant], dm.d_r2c_steel_hi[r.variant], plus=True)]
                for _, r in m.iterrows()]
        write("n_s_material", "lcccc", ["Material input", "$R^2$ inside cells, steel", "pairs, steel", "$R^2$ inside cells, nine families",
                                        r"$-$ base+comp, steel"], rows,
              note=r"Paper cross-validation over the development rows; 95 \% intervals, papers and repetitions resampled; "
                   r"differences paired." + TOUCH_NOTE)
        done.append("n_s_material")

    # cross-validation over papers by family of metals (appendix): both variants of the hold-out
    if all(have(f, "t_cells.py") for f in ("t_cells.csv", "t_cells_diff.csv", "t_numbers.txt")):
        import fam
        tc = pd.read_csv(RES / "t_cells.csv")
        tc = tc[tc.scope == "nine families"].set_index("arm")
        td = pd.read_csv(RES / "t_cells_diff.csv").dropna(subset=["d_r2c_steel"]).set_index(["arm", "ref"])
        txt = (RES / "t_numbers.txt").read_text(encoding="utf-8")
        a, b = tc.loc["compact (lgbm_sar)"], tc.loc["compact [new paper and new compounds]"]
        d1, d2 = td.loc[("compact", "conditions only")], td.loc[("compact [new]", "compact [new paper]")]
        rows = []
        for k in fam.AGG + ["all"]:
            short = "all" if k == "all" else fam.SHORT[k]
            m = re.findall(r"^" + re.escape(short) + r"\s+(\d+) /\s*(\d+) /\s*(\d+) /\s*(\d+); R2c ([-0-9.]+) ", txt, re.M)
            assert len(m) == 1 and abs(float(m[0][4]) - a[f"r2c_{k}"]) < 6e-4, (k, m)      # the line of this family
            if k == "all":
                rows.append("mid")
            rows.append([esc("nine families together" if k == "all" else fam.LABEL[k]), thou(int(m[0][3])), thou(int(m[0][1])),
                         ci(a[f"r2c_{k}"], a[f"r2c_{k}_lo"], a[f"r2c_{k}_hi"], stack=True),
                         ci(d1[f"d_r2c_{k}"], d1[f"d_r2c_{k}_lo"], d1[f"d_r2c_{k}_hi"], plus=True, stack=True),
                         ci(b[f"r2c_{k}"], b[f"r2c_{k}_lo"], b[f"r2c_{k}_hi"], stack=True),
                         ci(d2[f"d_r2c_{k}"], d2[f"d_r2c_{k}_lo"], d2[f"d_r2c_{k}_hi"], plus=True, stack=True)])
        write("n_s_families", r">{\raggedright\arraybackslash}p{3.4cm}rrcccc",
              [["", "", "", r"\multicolumn{2}{c}{new paper}", r"\multicolumn{2}{c}{new paper and new compounds}"],
               ["Family", "Papers", "Cells", "$R^2$ inside cells", r"$-$ conditions only", "$R^2$ inside cells", r"$-$ new paper"]],
              rows, hw=22,
              note=r"One compact model over all metals in a cross-validation over the papers of the development rows (5 folds, "
                   + "/".join(str(int(x)) for x in sorted({a.seeds, b.seeds}))      # count from t_cells.csv
                   + r" repetitions), scored on the rows of each family. New paper: the papers of a fold are held out. New paper "
                   r"and new compounds: every training row of a compound of the held-out papers is removed as well. Papers and "
                   r"cells: those with a scored cell. Under each value its 95 \% interval, papers and repetitions resampled; differences paired." + TOUCH_NOTE)
        done.append("n_s_families")

    # the 10 test papers (appendix): description and the main model's per-paper scores; no other papers
    if all(have(f, "n_why_large.py / g_main.py") for f in
           ("g_main_variance_shares.csv", "g_main_papers.csv", "n_why_large_testpapers.csv")):
        vs = pd.read_csv(RES / "g_main_variance_shares.csv").set_index("paper")
        gp = pd.read_csv(RES / "g_main_papers.csv")
        gp = gp[gp.arm == f"compact [{HEAD}]"].set_index("paper")
        tp = pd.read_csv(RES / "n_why_large_testpapers.csv").set_index("paper")
        rule_sd = pd.read_csv(RES / "fs_steel_papers.csv").set_index("paper").sd_in_cells      # as the rule computed it
        tot = tp.loc["total"]
        tp = tp.drop(index="total")
        assert set(tp.index) == set(vs.index) == set(gp.index) and len(tp) == 10
        rows = []
        for p in vs.sort_values("sst_share", ascending=False).index:
            rows.append([esc(p).replace("/", r"/\allowbreak{}"), str(int(float(tp.at[p, "year"]))), thou(tp.at[p, "values"]),
                         thou(tp.at[p, "rows_in_cells"]), int(tp.at[p, "cells"]), int(tp.at[p, "compounds"]),
                         f"${rule_sd[p]:.1f}$", f"${tp.at[p, 'sd_in_cells_ip']:.2f}$", f"${100 * vs.sst_share[p]:.1f}$",
                         f"${100 * vs.pairs_share[p]:.1f}$ ({thou(tp.at[p, 'pairs_n'])})",
                         num(gp.r2c[p], plus=True), num(gp.pairs[p])])
        rows += ["mid", ["all 10 papers", "", thou(tot["values"]), thou(tot["rows_in_cells"]), int(tot["cells"]),
                         int(tot["compounds"]), "", "", "$100$", f"$100$ ({thou(tot['pairs_n'])})", "", ""]]
        write("n_s_testpapers", r">{\raggedright\arraybackslash}p{3.2cm}ccccccccccc",
              ["Paper (DOI)", "year", "values", "rows in cells", "cells", "com- pounds", "rule: SD in cells (IE)", "SD in cells (IP)",
               r"within- cell variance (\%)", r"pairs, \% (n)", "$R^2$ inside cells", "pairs right"], rows, hw=8,
              note=r"Values: steel rows of the paper that are scored. Cells: identical conditions with at least two "
                   r"compounds. Rule: SD in cells (IE): the standard deviation of the efficiencies inside cells as the selection rule "
                   r"computed it (IE points, efficiencies clipped to 0--100). SD in cells (IP): root mean square of the inhibition "
                   r"power minus its cell mean over the paper's rows in cells. "
                   r"Variance share: share of the test set's within-cell variance of the target (IP); pair share: share of its "
                   r"pairs of two compounds in one cell. $R^2$ inside cells and pairs right: compact model (LightGBM), paper split, "
                   r"trained without the test papers, the papers linked to them and the rows of a test compound (compound key or InChIKey skeleton); "
                   + str(int(pd.read_csv(RES / "g_main.csv").set_index("arm").seeds[f"compact [{HEAD}]"]))
                   + r" seeds, sums pooled over seeds. In the last row compounds and cells are counted once over all papers.")
        done.append("n_s_testpapers")

    # types of error found in the three earlier collections (Table 1; v_source_counts.py, one set of conventions)
    if have("v_source_counts.csv", "v_source_counts.py"):
        vs = pd.read_csv(RES / "v_source_counts.csv")
        COLL = ("ExCorr 1", "CORDATA", "Gong collection")

        def vc(coll, quantity):
            q = vs[(vs.collection == coll) & (vs.quantity == quantity)]
            return None if not len(q) else q.iloc[0]

        def cells(quantity, share=True, absent="--"):
            out = []
            for c in COLL:
                r = vc(c, quantity)
                if r is None:
                    out.append(absent[c] if isinstance(absent, dict) else absent)
                elif share:
                    out.append(f"{thou(r['count'])} ({100 * r['count'] / r.denominator:.1f})")
                else:
                    out.append(thou(r["count"]))
            return out
        for c in COLL:                                   # the shares are of the compared entries throughout
            n_c = vc(c, "compared (agrees + differs + no counterpart)")["count"]
            assert all(vs[(vs.collection == c) & vs.quantity.str.startswith(("type:", "no counterpart:"))].denominator == n_c), c
        rows = [["Entries (Gong et al.: of the papers we read)", ""] + cells("entries", share=False),
                ["Compared with the paper", ""] + cells("compared (agrees + differs + no counterpart)", share=False),
                ["\\quad agree", ""] + cells("agrees, of the compared"),
                ["\\quad differ in at least one field", ""] + cells("differs, of the compared"),
                ["\\quad no counterpart in the paper", ""] + cells("no counterpart, of the compared"),
                "mid"]
        TYP = [("structure", "Structure", "another compound, isomer or substituent than the paper names"),
               ("efficiency", "Efficiency", "another number than printed; the value of another method or test"),
               ("concentration", "Concentration", "unit or conversion (for example \\% or ppm to molar)"),
               ("method", "Method", "an impedance value stored as a polarization value"),
               ("temperature", "Temperature", "a default of 25\\,$^\\circ$C where the paper states another"),
               ("exposure time", "Exposure time", "the time of another test of the paper"),
               ("pH", "pH", "a nominal or default pH where the paper states another"),
               ("medium", "Medium", "another strength or salt than the paper states"),
               ("material", "Material", "another alloy or metal than the paper tests"),
               ("citation", "Citation", "a review or reprint cited instead of the source")]
        for key, lab, form in TYP:
            rows.append([lab, form] + cells(f"type: {key}", absent={"ExCorr 1": "--", "CORDATA": "--",
                                                                    "Gong collection": "n.a." if key == "citation" else "not rated"}))
        rows.append("mid")
        for key, lab, form in (("not found in the paper", "Not found in the cited paper", "the paper does not hold the value"),
                               ("not a measured value (predicted or quoted)", "Not a measured value", "predicted, or quoted from another paper"),
                               ("not an inhibition of corrosion", "Not an inhibition of corrosion", "another quantity than an inhibition efficiency"),
                               ("duplicate of another entry", "Duplicate", "the same value entered twice")):
            rows.append([lab, form] + cells(f"no counterpart: {key}"))
        rows.append("mid")
        rows.append(["Not compared: not read or left open", "paper not available, or the reading could not decide"] + cells("outcome: not verified", share=False))
        rows.append(["Not compared: outside the scope", "for example a mixture, an extract or a coating"]
                    + cells("outcome: out of scope", share=False)[:1] + ["--"] + cells("outcome: out of scope", share=False)[2:])
        assert vc("CORDATA", "outcome: out of scope")["count"] == 0, "CORDATA: out of scope is recorded now; print it"
        write("n_t1_errors", "p{3.7cm}p{5.3cm}rrr", ["Type of error", "Typical form", "ExCorr 1", "CORDATA", "Gong et al."], rows,
              note=r"Number of entries, in brackets the share in \% of the entries compared with the paper. An entry can have "
                   r"errors of several types. A field that a collection leaves empty and that was filled from the paper is not "
                   r"an error; neither is a value for a condition that the paper does not state, a temperature within 5\,K of a "
                   r"room temperature that we entered, a method label of another granularity, or another salt form of the same "
                   r"compound. No counterpart: the four rows below the types. The three collections could not be rated in "
                   r"exactly the same way, so the shares are not comparable between the columns without a qualifier: for ExCorr~1 "
                   r"every change of a filled field of the row counts, and the citation is counted whether or not another field "
                   r"differs; the measurements of CORDATA that are rows of ExCorr~1 were compared in efficiency, method, "
                   r"temperature and pH only; the entries of Gong et al.\ were rated by the agents against their reading of the "
                   r"paper, and a difference that rests on a convention or on a value we inferred is counted as left open. "
                   r"n.a.: an entry of Gong et al.\ was compared with the paper it cites. The differences are to a reading by "
                   r"language models that was checked by hand only on random samples (Appendix~\ref{app:audit}).")
        done.append("n_t1_errors")

    # scatter of the measurements by level (appendix; n_noise.py, everything in IP)
    if have("n_noise_levels.csv", "n_noise.py"):
        nl = pd.read_csv(RES / "n_noise_levels.csv")
        rows = []
        for lev, scope, lab in (("1 repeats, one laboratory", "Mg", "A single test repeated in one laboratory (Mg, hydrogen evolution)"),
                                ("2 neighbours in a series", "steel", "A value against its neighbours in a concentration series (steel)"),
                                ("3a two methods, values", "steel", "Two methods in one paper, single values (steel)"),
                                ("3b two methods, series", "steel", "Two methods in one paper, offset of two series (steel)"),
                                ("4w two papers, shared author, any method", "all", "Two papers with a shared author, alloy of the same name, offset of two series (all metals)"),
                                ("5w two papers, no shared author, any method", "all", "Two papers without a shared author, alloy of the same name (steel): cases, no estimate"),
                                ("6 level of a paper, not predicted", "steel", "Level of a paper that the model does not predict (steel; upper bound)")):
            q = nl[(nl.level == lev) & (nl.scope == scope)]
            if not len(q):
                continue
            r = q.iloc[0]
            if lev.startswith("1"):
                base = f"{int(r.groups)} groups, {int(r['values'])} values, {int(r.papers)} papers"
            elif lev.startswith(("4", "5")):
                base = f"{thou(r.n)} pairs of series, {int(r.paper_pairs)} pairs of papers"
            elif lev.startswith("6"):
                base = f"{thou(r.n)} values, {thou(r.papers)} papers"
            else:
                base = f"{thou(r.n)} {r.n_unit}, {thou(r.papers)} papers"
            if lev.startswith("5w"):         # a handful of pairs of papers: the cases, no standard deviation
                offs = sorted(abs(float(s_)) for s_ in str(r.pair_offsets).split("; "))
                rows.append([lab, base + "; absolute mean offset of each pair of papers: " + ", ".join(f"{v:.2f}" for v in offs) + "~IP",
                             "--", "--", "--"])
                continue
            if lev.startswith("4w"):
                base += f"; ${r.sd_loo_min:.2f}$ to ${r.sd_loo_max:.2f}$~IP with one pair of papers left out"
            rob = "" if pd.isna(r.robust_sd) else f"${r.robust_sd:.2f}$ (${r.ie_robust_at_0:.0f}$)"
            iv = "" if pd.isna(r.sd_lo) else f" (${r.sd_lo:.2f}$ to ${r.sd_hi:.2f}$)"
            rows.append([lab, base, f"${r.sd:.2f}$" + iv, f"${r.ie_sd_at_0:.0f}$", rob])
            if lev.startswith("1"):
                f3 = 3 ** -0.5
                assert abs(r.sd_mean_of_n - r.sd * f3) < 1e-4, "n_noise_levels.csv: the mean is not of three tests"
                rows.append(["The mean of three such tests, if they are independent", "the same, divided by $\\sqrt{3}$",
                             f"${r.sd_mean_of_n:.2f}$ (${r.sd_lo * f3:.2f}$ to ${r.sd_hi * f3:.2f}$)", f"${r.ie_sd_mean_of_n_at_0:.0f}$", ""])
        write("n_s_noise", "p{5.3cm}p{3.6cm}ccc",
              ["Level", "Data", "SD in IP (95\\,\\%)", "IE points at 0", "robust SD in IP (IE points at 0)"], rows,
              note=r"Standard deviation of one value, or of the offset of one series, on the IP scale: efficiencies are turned "
                   r"into IP first, and differences and standard deviations are taken of IP. Intervals: bootstrap of papers (first "
                   r"row: of the groups of repeats); none for the comparisons of two papers, which rest on a handful of pairs of "
                   r"papers (same compound, name of the alloy, medium and strength, temperature; the method may differ; every "
                   r"series of one paper against every series of the other, so that the pairs of series share series; "
                   r"Table~\ref{tab:paperpairs}). IE points at 0: the standard deviation of the efficiency of a compound with a "
                   r"true efficiency of 0 whose IP scatters normally with the given standard deviation. Robust: median absolute "
                   r"value divided by 0.6745.")
        done.append("n_s_noise")

    # the pairs of series of two papers (appendix; n_noise.py levels 4w and 5w): same compound, name of the alloy, medium,
    # strength and temperature; the method may differ
    if have("n_noise_paper_pairs.csv", "n_noise.py"):
        pq = pd.read_csv(RES / "n_noise_paper_pairs.csv")
        pq = pq[~pq.papers_share_values & pq.authors.isin(["shared", "none shared"])]
        short = {"weight loss": "WL", "potentiodynamic polarization": "PDP", "impedance": "EIS", "linear polarization resistance": "LPR",
                 "galvanostatic polarization": "GP", "electrochemical frequency modulation": "EFM", "H2 evolution": "HE"}
        hrs = lambda v: "--" if pd.isna(v) else f"{v:g}"                                    # noqa: E731
        chem = lambda s: re.sub(r"(?<=[A-Za-z)])(\d+)", r"$_{\1}$", esc(s))                    # noqa: E731  H2SO4 with subscripts
        rows = []
        for cls, lab in (("none shared", "Papers without a shared author"), ("shared", "Papers with a shared author")):
            q = pq[pq.authors == cls].sort_values(["paper_a", "paper_b", "name", "T_a", "method", "method_b"])
            if rows:
                rows.append("mid")
            rows.append([r"\multicolumn{8}{l}{\textbf{" + lab + "}}"])
            last = None
            for k, r in enumerate(q.itertuples()):
                assert r.method in short and r.method_b in short, (r.method, r.method_b)
                pair = (r.paper_a, r.paper_b)
                if pair != last:
                    rows.append([multi(8, "Paper 1: " + esc(r.paper_a) + "; paper 2: " + esc(r.paper_b))])
                rows.append([esc(r.name) if len(r.name) <= 26 else esc(r.name[:23]) + "...",
                             f"{r.M:g}\,M {chem(r.medium)}", f"{r.T_a:g}" if r.T_a == r.T_b else f"{r.T_a:g} / {r.T_b:g}",
                             esc(r.alloy_a) if r.alloy_a == r.alloy_b else f"{esc(r.alloy_a)} / {esc(r.alloy_b)}",
                             short[r.method] if r.same_method else f"{short[r.method]} / {short[r.method_b]}",
                             f"{hrs(r.hours_a)} / {hrs(r.hours_b)}", f"{int(r.evaluations)}", num(r.offset, 2, plus=True)])
                last = pair
        write("n_s_paperpairs", "p{3.7cm}lcp{2.1cm}lccc",
              ["Compound", "Medium", r"$T$ ($^\circ$C)", "Alloy as named", r"Method (1\,/\,2)", r"Hours (1\,/\,2)", "Points", "Offset (IP)"],
              rows, long=True,
              note=r"One line per pair of concentration series of one compound in two papers that agree in the name of the alloy, the "
                   r"medium and its strength and the temperature (within 2\,K); a paper enters only where it has a single series "
                   r"for the combination and the method. Every series of one paper is compared with every series of the other, "
                   r"so the lines of a pair of papers share series. Offset: mean difference of the "
                   r"inhibition power of the two series (paper 1 minus paper 2) over the points of either series that lie inside the "
                   r"concentration range of the other, which is read there by linear interpolation over the logarithm of the "
                   r"concentration; Points: their number (a concentration that both series hold counts twice). Alloy and exposure "
                   r"time as the papers give them (--: not given); the same name of an alloy, such as mild steel, is not the same "
                   r"material. WL weight loss, PDP potentiodynamic polarization, EIS impedance, LPR linear polarization "
                   r"resistance, EFM electrochemical frequency modulation. Left out: pairs between papers that print the same "
                   r"measurement, and pairs for which the dataset does not hold the authors of a paper.")
        done.append("n_s_paperpairs")

    # the repeated tests behind the first level (appendix; n_noise.py level 1, single results listed in CORDATA)
    if have("n_noise_repeats.csv", "n_noise.py"):
        rp = pd.read_csv(RES / "n_noise_repeats.csv", dtype=str, keep_default_na=False)
        rows, last = [], None
        for r in rp.itertuples():
            name = esc(r.inhibitor).replace("β", r"$\beta$").replace("′", "'")
            if r.doi != last:
                if last is not None:
                    rows.append("mid")
                rows.append([multi(7, "Paper: " + esc(r.doi))])
            rows.append([name, esc(r.alloy),
                         f"${1000 * float(r.conc_M):g}$", r.ie_values.replace("|", ", ").replace("-", "$-$"),
                         ", ".join(f"${-np.log10(1 - min(float(v), 99.99) / 100):.2f}$" for v in r.ie_values.split("|")),
                         f"${float(r.ip_mean):.2f}$",
                         f"${float(r.ip_sd):.2f}$"])
            last = r.doi
        write("n_s_repeats", "p{3.8cm}lcp{2.3cm}p{2.9cm}cc",
              ["Compound", "Material", "mM", r"single efficiencies (\%)", "IP of each", "mean IP", "SD (IP)"], rows, long=True, hw=18,
              note=r"Hydrogen evolution over 20\,h in 0.09\,M sodium chloride solution (pH 6.8, 25\,$^\circ$C); each line is one compound on one material at one "
                   r"concentration, with the single results as CORDATA lists them. IP $= -\log_{10}(1 - \mathrm{IE}/100)$ of each single "
                   r"result; SD: standard deviation of these IP values (divisor: number of repeats minus one).")
        done.append("n_s_repeats")

    # alloy scenarios, k = all (Results 2 / SI)
    for tag, fname, word in (("family", "n_s_alloys", "Alloy family"), ("base", "n_s_alloys_base", "Base metal")):
        if not (have(f"fm_table_s3_sar_{tag}.csv", "fm_signif.py") and have(f"fm_signif_sar_{tag}.csv", "fm_signif.py")):
            continue
        t3 = pd.read_csv(RES / f"fm_table_s3_sar_{tag}.csv")
        sg = pd.read_csv(RES / f"fm_signif_sar_{tag}.csv", dtype={"k": str})
        best = sg[(sg.k == "all") & (sg.arm == "pooled_w") & (sg.minus == "own_best_test")].set_index("alloy")
        rows = []
        for few in (False, True):
            u = t3[t3.few_papers.astype(bool) == few].sort_values("rows", ascending=False)
            if few and len(u):
                rows += ["mid", [multi(10, "fewer than 10 papers (not in the means)")]]
            for _, r in u.iterrows():
                if r.alloy not in best.index:
                    continue
                b = best.loc[r.alloy]
                rows.append([esc(r.alloy), thou(r.rows), str(int(r.papers)), num(r.others_only_k0, 2), num(r.own_kall, 2), num(r.own_cv_kall, 2),
                             (r"\makecell[t]{" + num(b.r2_minus, 2) + r"\\(" + OWN_NAMES.get(b.minus_is, b.minus_is) + ")}"
                              if "minus_is" in b.index and not pd.isna(b.minus_is) else num(b.r2_minus, 2)), num(r.pooled_w_kall, 2),
                             ci(r.gain_vs_own_best_test_kall_d_r2, r.gain_vs_own_best_test_kall_boot_lo, r.gain_vs_own_best_test_kall_boot_hi, 2, True, stack=True),
                             ci(r.gain_vs_own_best_test_k5_d_r2, r.gain_vs_own_best_test_k5_boot_lo, r.gain_vs_own_best_test_k5_boot_hi, 2, True, stack=True)])
        write(fname, r">{\raggedright\arraybackslash}p{2.2cm}rrcccccll", [["", "", "", r"\multicolumn{5}{c}{$R^2$ (IP scale), $k$ = all unless said}",
                                            r"\multicolumn{2}{c}{gain of weighted over best own}"],
                                           [word, "$n$", "Papers", "others only ($k{=}0$)", "own", "own (CV)", "best own (model)", "weighted",
                                            "$k$ = all", "$k{=}5$"]], rows, hw=9,
              note=r"Under each gain its 95 \% interval: classes' papers resampled with the fitted models held fixed; best own = the own-side model "
                   r"with the highest $R^2$ on the scored rows (an optimistic reference); default, small and medium name the settings of "
                   r"LightGBM." + TOUCH_NOTE)
        done.append(fname)
    print("tables written:", ", ".join(done))
    if waits:
        print("tables waiting:", "; ".join(waits))


if __name__ == "__main__":
    check_main()
    copied = figures()
    tables()
    if (HERE / "manuscript.tex").exists():
        references()
        stale = stale_includes(copied)
        if stale:
            print("NOTE: manuscript.tex still includes figure files of the earlier layout (not written by this run): "
                  + ", ".join(stale) + ". manuscript.tex is edited by hand; nothing was changed there.", file=sys.stderr)

"""The numbers the manuscript quotes, collected from the numbers files of the present standard into one plain-text file.

    python text_numbers.py      -> results/NUMBERS.txt

Nothing is computed here: every block is the text a script wrote from its own outputs (results/*_numbers.txt, and the
sections of g_numbers.txt that stay in the paper). Each file must exist and be newer than results/BUILD.txt and
MATERIAL.txt (p_common.need); a file that is not there yet is listed under WAITS with the step that writes it, and the
other blocks are still written. No archive folder is read (p_common.check_folder -> data.no_archive).
The manuscript has no number macros; its numbers are typed from this file.
"""
from pathlib import Path

import data
from p_common import RES, check_main, need

# (block title, file, writer, what it waits for if missing)
BLOCKS = [
    ("Dataset", "n_dataset_numbers.txt", "n_dataset.py", ""),
    ("Dataset statistics by level", "s1_stats.txt", "s1_stats.py", ""),
    ("Results 1: earlier collections and learning curve (steel test set)", "n_results1_numbers.txt", "n_results1.py", ""),
    ("Main model and references (steel test set)", ("g_numbers.txt", "D1"), "g_main.py", ""),
    ("Results 2: transfer across metals", "n_transfer_numbers.txt", "fm_fewshot_report.py, fm_signif.py, n_transfer.py", "few-shot cells"),
    ("Results 2 support: molecule effect inside cells per family (paper CV)", "t_numbers.txt", "t_cells.py", ""),
    ("Appendix: the 10 test papers", "n_why_large_numbers.txt", "n_why_large.py", ""),
    ("Appendix: measurement scatter, consistency, what R2 inside cells needs", "n_noise_numbers.txt", "n_noise.py", ""),
    ("Appendix: hold-outs", "n_holdouts_numbers.txt", "n_holdouts.py", "hold-out cells (cells_final_holdouts_cpu.txt)"),
    # the hold-outs scored on the test papers and the cell-rule check
    ("Appendix: hold-outs scored on the 10 test papers", "n_holdouts_test_numbers.txt", "n_holdouts_test.py",
     "test-paper hold-out cells (cells_final_holdouts_test_cpu.txt)"),
    ("Appendix: cell-rule check", "n_cellrule_numbers.txt", "n_cellrule.py", "hold-out cells and g_main"),
    ("Appendix: model families and validation of the description", "n_models_numbers.txt", "g_arms.py, n_models.py", ""),
    ("Appendix: material description", "n_material_numbers.txt", "n_material.py", "material cells (cells_final_material_cpu.txt)"),
]


def section(path, name):
    """One '## <name> ...' section of a sectioned numbers file (g_numbers.txt)."""
    out, on = [], False
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if line.startswith("## "):
            on = line[3:].startswith(name + " ")
        if on:
            out.append(line)
    if not out:
        raise SystemExit(f"{path}: no section {name}")
    return "\n".join(out)


if __name__ == "__main__":
    check_main()
    L = [f"NUMBERS of the manuscript (text_numbers.py), build {data.build_id()}, target {data.TARGET}, material "
         f"{data.MATERIAL_DEFAULT}. Each block is copied from the file named in its head.",
         "names in the manuscript: 'new paper and new compounds' = paper split; 'new paper' = paper split with the test "
         "compounds kept (appendix only)", ""]
    waits = []
    for title, f, by, wait in BLOCKS:
        name, sec = (f, None) if isinstance(f, str) else f
        p = RES / name
        if not p.exists():
            waits.append(f"{title}: {name} ({by}){'; waits for the ' + wait if wait else ''}")
            continue
        need(p, by)
        text = (section(p, sec) if sec else p.read_text(encoding="utf-8")).rstrip()
        L += ["=" * 100, f"{title}  [{name}" + (f", section {sec}" if sec else "") + f"; {by}]", "=" * 100, text, ""]
    if waits:
        L += ["WAITS (not yet written):"] + [f"  {w}" for w in waits]
    (RES / "NUMBERS.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print(f"results/NUMBERS.txt: {len(BLOCKS) - len(waits)} blocks; waits: {len(waits)}")
    for w in waits:
        print("  WAITS", w)

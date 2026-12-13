"""Repetition counts of the experiments. One place for
every reader and cell generator that would otherwise carry its own count.

    N_REPS     20  hold-outs (repetitions where the folds vary, model seeds where they are fixed; the training mean on
                   fixed folds is deterministic: 1), material, molecule description (m_run --val), per-family CV
                   (study files and the new-compound CV of t_cells.py), every model family on the steel test set
                   (networks, fine-tuned CheMeleon and TabPFN included), transfer per base metal and per alloy family,
                   main model (g_main), earlier collections (c_compare), learning curve (g_curve), the hold-out
                   variant scored on the test papers (n_holdouts_test.py)
    N_REPS_FT  10  fine-tuning (fm_finetune.py, all three encoders) and the reference families of the transfer that
                   only fm_finetune.py needs (the GPU queue: about 2,700 core hours already at 10)

Repetition r uses fold seed = model seed = r, so a repetition gives the same folds and model seed whenever it is run.

expect(found, n, what) is the loud check of a reader: the set of repetitions it found must be exactly 0..n-1.
"""
N_REPS = 20
N_REPS_FT = 10


def expect(found, n, what):
    """Stop with a clear message unless `found` (repetition numbers) is exactly 0..n-1; print the count used."""
    got = sorted(int(r) for r in found)
    if got != list(range(n)):
        miss = sorted(set(range(n)) - set(got))
        extra = sorted(set(got) - set(range(n)))
        raise SystemExit(f"{what}: found {len(got)} repetitions, expected {n} (0-{n - 1}); missing {miss[:25]}"
                         f"{' ...' if len(miss) > 25 else ''}; unexpected {extra[:25]}")
    print(f"{what}: {n} repetitions used", flush=True)
    return got

# Experiments of the ExCorr 2.0 paper

This folder holds the code, the result files, the figures and the LaTeX tables of the experiments in the paper.
The dataset itself is in `../data/`.

## What the experiments are

All experiments use the rows of the default filter without retracted papers and without the rows that repeat the
values of an earlier paper: 56,767 values of 4,221 compounds from 2,597 papers (`data.load()`). The target is the
inhibition power IP = -log10(1 - IE/100). Efficiencies above 99.99 % are set to 99.99 %; negative efficiencies
(accelerators) keep their negative IP; no prediction is clipped. The main model is the *compact model*: LightGBM on
13 molecule descriptors and 33 functional groups (`sar.py`), the test conditions, and the material, given as the
base metal and the alloy composition (`base+comp`, `data.MATERIAL_DEFAULT`).

The score is R2 inside cells (`score.py`). A cell holds the values of one paper under identical conditions; it is
scored if it holds at least two compounds. The cell mean is taken off values and predictions before the squared
errors are pooled. The share of pairs of a cell in the right order is reported beside it. Intervals are 95 %
bootstrap intervals over papers and repetitions; differences are paired.

- **Paper split: dataset comparison** (Section 3.2). The test set is ten steel papers with 684 values of 78
  compounds, drawn from the 21 steel papers that pass the selection rule (`results/fs_steel_papers.csv`, column
  `test`; `split.py`). That file is the record of the draw; no script of this folder writes it again. Training leaves out these papers, the papers linked to them, and every row of the 78 test
  compounds: 55,622 training values. The compact model is trained on ExCorr 2.0 and on each of the three earlier
  collections (ExCorr 1, CORDATA, the collection of Gong et al.), and a learning curve trains it on shares of the
  ExCorr 2.0 papers.
- **Scaffold split: transfer across metals** (Section 3.3). Bemis-Murcko scaffolds of the development rows (all rows
  outside the paper groups of the test papers) are held out in five folds. For a base metal or alloy family, k of its
  compounds are known; models of the class alone are compared with models trained on all other metals plus the known
  rows.
- **Appendix analyses**: the ten test papers, the scatter of the measurements and what R2 inside cells can reach,
  ways of holding out data (also scored on the test papers), cells with little spread or few compounds, the effect
  of the molecule by family of metals, descriptions of the molecule and of the material, model families, the
  scenarios per base metal and alloy family, fine-tuned networks, and the overview statistics of the dataset.

Every computation has 20 repetitions (`reps.N_REPS`; repetition r uses fold seed and model seed r). The fine-tuned
networks of the transfer scenarios, and the reference families that only they need, have 10 (`reps.N_REPS_FT`). The
readers stop unless they find exactly these repetitions.

Internal names in the code and in the result files:

| in code and result files | in the paper |
|---|---|
| `new paper and new compounds`, `--newcomp`, `dev_newcomp`, `steeltest-newcomp`, `headline` | paper split (test papers, linked papers and test compounds left out of training) |
| `new paper`, `steeltest` | the check with the rows of the test compounds kept in training (appendix) |
| `--split study` (fm_run.py) | cross-validation over papers (5 folds over paper groups of the development rows) |
| `--split final` (fm_run.py) | fits on the training rows of the paper split, predictions of the test rows |
| `--frame all` (fm_run.py) | hold-outs over all rows, the test papers included (scored on the test papers) |
| `sar`, `lgbm_sar` | compact model |
| `fm_fewshot`, `fm_signif` | scaffold split (scenarios across metals) |
| sections `D1`, `D3`, `D4`, `D5` of `results/g_numbers.txt` | main model, earlier collections, learning curve, model families |

## Layout

    experiments/
      *.py                 scripts and modules (run from this folder)
      run_workstation.py   the workstation part of the computations, in phases (see Run order)
      src/moleculedb/      graph featurisation and network encoders used by gnn.py
      v2_harmonize.py      harmonisation functions of the dataset build, used by oldsets.py for the earlier collections
      cluster/             SLURM templates, make_cells_final.py and the cells files (one command per line)
      results/             result files the paper's numbers, tables and figures come from; NUMBERS.txt collects the numbers
      figs/                the figures of the paper (pdf and png)
      manuscript/          make_tables.py and the LaTeX tables it wrote (tables/n_*.tex)
      cache/               written by the scripts (predictions, features); not in the repository
      models/              the CheMeleon checkpoint, if you add it (not in the repository)

Helper modules that the scripts import: `alloy.py` (alloy composition as model input), `fam.py` (analysis families of the alloys and scores per family), `g_common.py` (shared parts of the g_ experiments on the steel test set), `h_splits.py` (split groups: time, fingerprint clusters, author groups), `m_common.py` (shared parts of the m_ scripts: scorer, rows, folds, descriptions), `models.py` (grouped cross-validation, the classical models and the scores), `n_style.py` (figure style of the n_ scripts), `rankm.py` (scores of the order inside a paper, paper and cell keys), `reps.py` (repetition counts), `s6_paper_variants.py` (its `features()` gives the inputs of the compact model, through `g_common.py`), `scen.py` (the alloy scenarios of the transfer arms), `v_common.py` (shared helpers of the dataset tables and `s1_stats.py`).

Paths: `data.py` reads `../data/excorr_v2_0.parquet`. The environment variable `EXCORR2_DATA` points it to another
file, and `EXCORR2_WORK` to another folder for `cache/` and `results/`. The readers that write the paper's figures
and tables through `p_common.py` stop when one of these variables is set.

Guards: the first run writes the build id of the dataset file (the first 12 hex digits of its SHA-256), the
material variant and the target into `cache/` and `results/` (`BUILD.txt`, `MATERIAL.txt`, `TARGET.txt`). Every
script stops when the dataset file is another build than the one in `results/BUILD.txt` (`f51ccae9a5cf`). The
readers also stop when a result file is more than 1 s older than `results/BUILD.txt`. After a fresh clone all files
carry the checkout time; if a reader stops for this reason, touch the result files.

## Environment

Python 3.11 with the packages in `requirements.txt` (the versions the results were computed with). In addition:

- `chemprop` 2.0.0 in a separate environment for `m_chemeleon_embed.py` and `m_chemeleon_graphs.py`
  (`run_workstation.py` takes that interpreter from `EXCORR2_PY_CHEMPROP`, all others from `EXCORR2_PY` or the
  interpreter that runs it).
- TabPFN arms (`fm_run.py --arm tabpfn`, `tabpfn_sar`): the TabPFN model weights and, if your TabPFN version asks
  for one, an access token. `fm_run.py` reads `KEY=VALUE` lines from a `.env` file at the repository root; keep that
  file out of version control. On a cluster without internet, put the weights in a folder and set
  `TABPFN_MODEL_CACHE_DIR` (see `cluster/array_gpu_chunk.sbatch`).
- The CheMeleon checkpoint of the pretrained molecular network, as `experiments/models/chemeleon_mp.pt`
  (`m_chemeleon_embed.py`, `m_chemeleon_ft.py`). Obtain it from its authors.

A GPU is used by the network and TabPFN arms when present.

## Run order

All commands from this folder, as `python -X utf8 <script>`. The workstation steps are listed in full by
`python -X utf8 run_workstation.py --list`; the driver runs one phase at a time (`--only prep|main|post`), checks
the inputs of the phase before it starts and skips steps already done (marker files in `cache/final_driver/`).

1. Prepare, on the workstation (`run_workstation.py --only prep`):
   `h_prepare.py --graphs` (molecule features, Butina clusters, graphs); `c_prepare.py` (structures of the earlier
   collections; needs the files below); `m_smiles.py`; `m_mordred.py`; `m_chemeleon_embed.py` and
   `m_chemeleon_graphs.py` (chemprop environment). The cluster needs the outputs in `cache/`.
2. Cluster. `python -X utf8 cluster/make_cells_final.py` writes the cells files (through `n_holdouts.py --cells`,
   `n_holdouts_test.py --cells` and `n_material.py --cells` for three of them). Each array task runs M consecutive
   cells of a file (`sbatch --array=0-<T-1>%<at once> cluster/array_cpu_chunk.sbatch cluster/<cells file> <M>`,
   T = ceil(cells / M); GPU: `array_gpu_chunk.sbatch`). Fill in the placeholders of the templates first. The cells
   files were submitted as follows (all at once, with these dependencies):

   | cells file | cells | M | template | after |
   |---|---|---|---|---|
   | `cells_final_smoke_cpu.txt` (`--quick` smoke tests) | 9 | 3 | cpu | - |
   | `cells_final_smoke_gpu.txt` (`--quick` smoke tests) | 6 | 3 | gpu | - |
   | `cells_final_holdouts_cpu.txt` (hold-outs, study cells included) | 584 | 10 | cpu | CPU smoke |
   | `cells_final_holdouts_test_cpu.txt` (hold-outs over all rows, `--frame all`) | 400 | 10 | cpu | CPU smoke |
   | `cells_final_material_cpu.txt` (descriptions of the material) | 140 | 10 | cpu | CPU smoke |
   | `cells_final_tuned_cpu.txt` (tuned LightGBM on the test set) | 40 | 2 | cpu | CPU smoke |
   | `cells_final_transfer_base_cpu.txt` (scenarios per base metal) | 120 | 1 | cpu | CPU smoke |
   | `cells_final_transfer_family_cpu.txt` (scenarios per alloy family, reference families) | 390 | 2 | cpu | CPU smoke |
   | `cells_final_nets_gpu.txt` (networks, fine-tuned CheMeleon on the test set) | 160 | 4 | gpu | GPU smoke |
   | `cells_final_tabpfn_gpu.txt` (TabPFN on the test set) | 80 | 4 | gpu | GPU smoke |
   | `cells_final_finetune_cpu.txt` (fine-tuned MLPs) | 440 | 2 | cpu | CPU smoke, alloy-family scenarios |
   | `cells_final_finetune_gpu.txt` (fine-tuned D-MPNN) | 220 | 2 | gpu | GPU smoke, alloy-family scenarios |

   The settings of the network arms (`results/net_config.json`, `results/net_tune_*.csv`) are an input of the
   network and fine-tuning cells. They were chosen on the same build beforehand with `net_tune.py --enc dmpnn
   --part i/10` (i = 0..9), `net_tune.py --enc mlp --part i/5` and `net_tune.py --enc mlp_sar --part i/5`
   (i = 0..4), then `net_tune.py --pick`.

   A cell whose output file exists in `cache/` is skipped by the scripts. Outputs of `--quick` cells carry `__quick`
   in their names and are not used.
3. Workstation, in parallel with the cluster (`run_workstation.py --only main`):
   `g_main.py --seeds 20`;
   `c_compare.py --set S --split steeltest --newcomp --reps 0-19 --models sar` and the same without `--newcomp`
   (S = excorr1, cordata, mendeley); `g_compare.py`; `g_curve.py --draws 20`;
   `fm_run.py --split final --arm A --rep R --newcomp` and the same without `--newcomp` (A = lgbm_sar, lgbm;
   R = 0..19); `m_run.py --arm A --final --reps 0,1,...,19 --newcomp` and the same without `--newcomp`
   (A = reg:sar+chem32, reg:mordred).
4. After every cluster output is in `cache/` (`run_workstation.py --only post`):
   `m_run.py --arm A --val --reps 0,1,...,19` for the seven arms of `val_desc.py` (reg:sar, reg:sar+chem32,
   reg:chem32, cellcx:sar, reg:mordred, reg:sar+mordred, reg:full); then the readers, in this order:
   `fm_fewshot_report.py --model sar --by BaseMaterial`, the same with `--by alloy_family`;
   `fm_signif.py --model sar --by BaseMaterial`, the same with `--by alloy_family`; `n_transfer.py`;
   `fm_finetune_report.py`; `g_arms.py`; `val_desc.py`; `t_cells.py` (also fits the cross-validation without the
   compounds of the held-out fold, cached in `cache/t_pred/`); `n_models.py`; `n_holdouts.py`;
   `n_holdouts_test.py`; `n_material.py`; `n_cellrule.py`; `n_results1.py`; `n_why_large.py`; `n_noise.py`;
   `s1_stats.py`; `p_tables.py`; `n_dataset.py`; `n_flow.py`; `n_design.py`; `n_s_figs.py`; `text_numbers.py`
   (writes `results/NUMBERS.txt`); then in `manuscript/`: `python -X utf8 make_tables.py` (copies the figures into
   `manuscript/figs/` and writes `manuscript/tables/n_*.tex`).

## Manuscript item, script, result file

| manuscript item | script(s) | result files |
|---|---|---|
| Fig. compilation of ExCorr 2.0 | n_flow.py | figs/n_flow |
| Fig. design of the experiments | n_design.py | figs/n_design |
| Table of the error types in the earlier collections | v_source_counts.py (not distributed), manuscript/make_tables.py | v_source_counts.csv, v_source_counts.txt, manuscript/tables/n_t1_errors.tex |
| Fig. what ExCorr 2.0 holds | n_dataset.py | figs/n_dataset, n_dataset_numbers.txt |
| Fig. scatter of the measurements by level | n_noise.py | n_noise_levels.csv, n_noise_repeats.csv, n_noise_paper_pairs.csv, n_noise_deviations.csv, n_noise_numbers.txt, figs/n_scatter |
| Section 3.2, Fig. dataset comparison on the paper split | c_compare.py, g_compare.py, g_curve.py, g_main.py, n_results1.py | g_compare*.csv, g_curve*.csv, g_main*.csv, g_numbers.txt, n_results1_table.csv, n_results1_numbers.txt, figs/n_results1 |
| Section 3.3, Fig. transfer across metals | fm_fewshot.py, fm_fewshot_report.py, fm_signif.py, n_transfer.py | fm_fewshot_sar_*.csv, fm_signif_sar_*.csv, fm_table_s3_sar_*.csv, n_transfer_numbers.txt, figs/n_transfer |
| Table of the blocks of ExCorr 2.0 | s1_stats.py, p_tables.py, manuscript/make_tables.py | s1_levels_by_block.csv, p_table1.csv, manuscript/tables/n_t1_blocks.tex |
| Fig. the two passes over the mined papers | n_mining.py (not distributed) | figs/n_mining, n_mining_numbers.txt |
| Table of the ten test papers | g_main.py, n_why_large.py, manuscript/make_tables.py | fs_steel_papers.csv, g_main_papers.csv, g_main_variance_shares.csv, n_why_large_testpapers.csv, n_why_large_numbers.txt, manuscript/tables/n_s_testpapers.tex |
| Tables of the scatter by level, the repeats and the pairs of papers; Fig. what R2 inside cells can reach; the rule of the test papers on the IP scale | n_noise.py, manuscript/make_tables.py | n_noise_*.csv, n_noise_numbers.txt, figs/n_noise, manuscript/tables/n_s_noise.tex, n_s_repeats.tex, n_s_paperpairs.tex |
| Fig. and Table ways of holding out data | fm_run.py (cells_final_holdouts_cpu.txt), n_holdouts.py, manuscript/make_tables.py | n_holdouts.csv, n_holdouts_diff.csv, n_holdouts_numbers.txt, figs/n_holdouts, manuscript/tables/n_s_holdouts.tex |
| Cells with little spread or few compounds | n_cellrule.py | n_cellrule.csv, n_cellrule_numbers.txt |
| Fig. hold-outs scored on the test papers | fm_run.py --frame all (cells_final_holdouts_test_cpu.txt), n_holdouts_test.py | n_holdouts_test.csv, n_holdouts_test_diff.csv, n_holdouts_test_numbers.txt, figs/n_holdouts_test |
| Fig. effect of the molecule by family of metals | fm_run.py --split study, t_cells.py, n_s_figs.py | t_cells.csv, t_cells_diff.csv, t_numbers.txt, figs/n_s_famcv, manuscript/tables/n_s_families.tex |
| Fig. descriptions of the molecule and of the material | m_run.py --val, val_desc.py, n_models.py, fm_run.py (cells_final_material_cpu.txt), n_material.py, n_s_figs.py | val_desc.csv, val_desc_diff.csv, val_numbers.txt, n_models_validation.csv, n_material.csv, n_material_diff.csv, n_material_numbers.txt, figs/n_s_inputs, manuscript/tables/n_s_validation.tex, n_s_material.tex |
| Fig. model families | fm_run.py --split final, m_run.py --final, m_chemeleon_ft.py --final, net_tune.py, g_arms.py, n_models.py, n_s_figs.py | net_tune_*.csv, net_config.json, g_arms.csv, g_arms_diff.csv, n_models_table.csv, n_models_numbers.txt, figs/n_s_modelfam, manuscript/tables/n_s_models.tex |
| Figs. scenarios per base metal and per alloy family | fm_signif.py, n_transfer.py, n_s_figs.py, manuscript/make_tables.py | fm_table_s3_sar_*.csv, fm_signif_sar_*.csv, figs/n_s_gains, figs/n_fewshot_sar_base, figs/n_fewshot_sar_family, manuscript/tables/n_s_alloys*.tex |
| Fig. fine-tuned networks | fm_finetune.py, fm_finetune_report.py | fm_finetune*.csv, figs/n_finetune |
| Figs. overview of the dataset | s1_stats.py | s1_*.csv, s1_stats.json, s1_stats.txt, figs/n_s1_overview |
| numbers quoted in the text | text_numbers.py | NUMBERS.txt |

The run-state lines of the text files name
the hash of `data.py` the results were computed with; the hash of the file here differs because its comments were
edited.

## Not in the repository

- `cache/`: predictions of every fit and the molecule features (about 2.8 GB). Without it, the readers in step 4
  that score predictions (for example `g_compare.py`, `n_holdouts.py`, `fm_fewshot_report.py`, `val_desc.py`)
  cannot run; the fits of steps 2 and 3 have to be repeated first. Readers that only read result files (for example
  `n_results1.py`, `n_transfer.py`, `n_models.py`, `text_numbers.py`, `manuscript/make_tables.py`) run without it.
  `n_noise.py` also needs `results/n_why_large_papers_cv.csv` (the scores of the single papers in the
  cross-validation over papers), which `n_why_large.py` writes from the cache; it is not in the repository.
- The earlier collections. `c_prepare.py`, `c_compare.py` (and so the dataset comparison), `n_flow.py` and
  `n_noise.py` (the repeats of level 1) read them from `../data/earlier_collections/`, in these sub-paths:
  - `db/samples_flat.json`: ExCorr 1 as released;
  - `cordata/cordata_measurements.csv` (replicate rows merged to measurements) and
    `cordata/cordata_export_2026-10-27.tsv` (the export): CORDATA;
  - `recheck/mendeley/source/mendeley.parquet`: the collection of Gong et al. (Mendeley Data,
    doi 10.17632/wm65mb6p29.2), every cell as a string;
  - `recheck/release/v2_0/mendeley_rows_all.csv`: the rows of that collection with their DOI and data id.

  Obtain the collections from their publishers. The merged CORDATA file and the two derived files of the Gong
  collection are made by the build of the dataset, not by the scripts here; their column layout is the one the
  loaders in `oldsets.py` read.
- Two scripts whose inputs are files of the curation of the dataset that are not distributed: `v_source_counts.py`
  (the table of error types; it reads the change log of the recheck of ExCorr 1 and the ratings of the mined
  entries) and `n_mining.py` (the figure of the two passes over the mined papers; it reads the paper lists of the
  mining batches). Their outputs are here: `results/v_source_counts.csv`, `results/v_source_counts.txt`,
  `results/n_mining_numbers.txt`, `figs/n_mining`, `manuscript/tables/n_t1_errors.tex`. `run_workstation.py` does not
  run them.
- The model weights of TabPFN and CheMeleon (see Environment).

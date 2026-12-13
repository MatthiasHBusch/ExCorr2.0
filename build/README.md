# Build code of ExCorr 2.0

This folder holds the code that turned the readings of the papers into the tables of ExCorr 2.0: the build
script of the released build (`excorr_v2_0.parquet`, SHA-256 starting `f51ccae9a5cf`; 62,858 rows, 58,723 valid
values, 57,040 in the default filter), the modules it imports, the script that built its ExCorr block, and the
scripts that ran the reading passes and wrote the tables the build reads.

**What this code can and cannot do.** The code documents the rules: how a reading result becomes a row, which checks
an answer must pass before it is merged, which corrections are applied by rule or by id, how the derived columns,
flags and filters are computed. It cannot rebuild the dataset from this repository alone. Most of its inputs are
the result files of the reading passes (the answers of the language-model agents and of the scripted pipeline,
with their notes, locators and quoted text of the papers), the papers themselves and caches of publisher full
texts. These are not distributed, because they hold text of the papers. Section 4 lists every input of the build
and says which are in the repository.

Files of this folder and where each comes from: `FILES.md` (with the hash of the source and of the copy, and every
edit).

## 1 Layout

The code keeps the folder layout it ran in, so that the paths inside the scripts still hold. The folder that holds
`recheck/` and `stereo/` is the root of the build tree; every path in the code is relative to the location of the
script (`HERE`, `HERE.parent`), so the tree can be placed anywhere.

    recheck/
      build_v2_0.py          the build of ExCorr 2.0 (the version recorded in BUILD_STAMP_v2_0.txt)
      build_v1_2.py          the build of the ExCorr block (rows of ExCorr 1.0 and CORDATA read against their papers)
      build_manifest.py      papers of ExCorr 1.0 with their DOI and publisher route (manifest.csv, crossref_cache.json)
      check_result.py        format check of a result file of the ExCorr 1.0 recheck
      tools/                 modules of the build and the scripts of the reading passes (section 2)
    stereo/                  the stereochemistry step (section 2, G)

Folders the code expects beside these and that are not distributed: `recheck/results/`, `recheck/results_cordata/`,
`recheck/mendeley/` (runs, reports, coating pass, material pass, prompts and protocols), `recheck/release/`,
`screen/`, `corrected/`, `cordata/`, `db/`, `cache/` (papers, publisher XML, working folders of the agents) and
`external/` (two published source files read by script, section 2 C).

## 2 Stage by stage, from the readings to the tables

The paper (Methods, "Compilation and verification", and the appendix "Compilation in detail") describes these
stages; the scripts below are those that ran them. Where an agent read a paper, the agent's answer is a JSON file per
paper; scripts prepared the agent's task, checked the format and completeness of its answer, and merged the answers
into tables.

**A. ExCorr 1.0 and CORDATA, read row by row against their papers.**
`build_manifest.py` lists the papers of ExCorr 1.0 (as corrected by an earlier check, release v1_1, an input in
`corrected/`) with their DOI (the DOI field of ExCorr, else Crossref candidates of that earlier check, else a Crossref
title search). Agents read each paper's rows against the paper under the written protocol and wrote
`results/<paper>.json`; `check_result.py` checks such a file against the paper's brief (keys, verdicts, actions,
fields, numbers, structures). For CORDATA, `tools/cordata_match.py` merges the exported rows into measurements
(rows with the same paper, structure, alloy, concentration, method, temperature, pH and synergist; the efficiency is
their mean) and matches them to ExCorr rows; the measurements ExCorr lacked were read against their paper by agents
(`results_cordata/<paper>.json`, checked by `tools/check_cordata_result.py`).
`build_v1_2.py` applies the result files to release v1_1: every change is the value printed in the paper with its
locator; rows not in the cited paper or not correctable are kept with the verdict `not_in_source` or
`excluded_recheck`; the value of the labelled method found in the paper becomes an added row `<row>-A<nn>`; CORDATA
measurements read against their paper become rows `CD...`, marked as duplicates where they repeat a kept ExCorr row.
It writes `excorr_corrected_v1_2.parquet` and its stamp; this is the ExCorr block that `build_v2_0.py` reads from
`recheck/release/v2_0/_excorr_block/`.

**B. The papers of the Gong collection and of the literature search, first pass (scripted pipeline).**
`tools/run_batch.sh <batch>` runs the pipeline on one batch of papers (`tools/md_batches.py` draws the batches):
`md_extract.py` (three independent readings per paper by Claude Haiku 5.5 through the OpenRouter API),
`md_compare.py` (each reading against the verified ExCorr rows of the same paper, where there are any) and
`md_numcheck.py` (look-up of every efficiency in the text layer), `md_tables.py` and `md_plan.py` (context and two
independent plans per table, cells read by script from the publisher XML grid (`md_xml.py`) or the PDF text layer,
else transcribed in parts; comparison of the transcriptions and recomputation of an efficiency from the printed
quantity and the blank), `md_review.py build` (the values of the three readings clustered and compared),
`md_hreview.py` (review of the values against the paper, and the single-compound check) and `md_report.py` (one
report per paper with the flags of every value). `md_mendeley.py`, imported by `md_opus.py`, reads the entries of
the Gong collection and matches them to values.

**C. Second pass (agents) and the two sources read by script.**
`tools/md_opus.py` freezes the values of each report by group (one group per table), writes a brief per paper and
packs of papers for the agents (Claude Opus 5.5), checks every answer (`validate`: format, ids, fields, structures,
the material and setup block, the verdicts on the entries of the Gong collection) and merges the answers of a run
(`merge`) into `mendeley/opus/<run>/final_values.csv`, `materials.csv`, `setup.csv`, `mendeley_rows.csv` and
`mendeley_material.csv`. The supplement table of Song et al. 2025 (`tools/n01x_song2025.py`,
`tools/n01x_song2025_build.py`, run `n01x`) and the Delft AA2024-T3 dataset (`tools/n03x_delft.py`,
`tools/n03x_delft_build.py`, run `n03x`; the efficiency is computed from the polarisation resistances) are written
by script in the same format. `tools/new_papers_meta.py` writes the citations of the papers of the literature search
(`mendeley/new_papers_meta.csv`).

**D. Coating pass.** `tools/md_coating.py` gives the values the second pass left out as films, coatings,
admixtures or vapour-phase tests to agents (Claude Sonnet 5.5) and merges their answers into
`mendeley/coating/final_values.csv`, applying `value_fixes.csv` (written by `tools/coating_audit_fixes.py`) and
`coordinator_overrides.csv` (decisions by id that take a value out). `tools/md_coating_rows.py` (candidates from
`tools/coating_screen_blocks.py`) classifies rows already in the dataset (`rows_classes.csv`),
`tools/coating_galvanised.py` decides for galvanised steel and tinplate whether the tested layer is intact
(`galvanised_surface.csv`), and `tools/coating_rows_mined.py` (imported by the build) classifies the mined rows by
rules on their own text.

**E. Material pass of the ExCorr blocks.** `tools/md_matpass.py` prepares the papers of the blocks `excorr_v1`,
`excorr_added` and `cordata` for reading agents (Claude Sonnet), checks and merges their answers into
`mendeley/material_pass/` (`materials.csv`, `setup.csv`, `row_links.csv`, `papers.csv`, `row_checks.csv`,
`doubts.csv`). `tools/matpass_fixes.py` sorts the proposals of `row_checks.csv` by rule into `row_fixes.csv` (applied
by the build) and `row_review.csv` (left to a person).

**F. Final corrections.** `tools/final_corrections.py` reads a built table and writes `final_review.csv` (one line
per rule, paper and kind, with a proposal and a column for a chemist's decision) and `final_corrections.csv` (per
row: `out`, `set` or `append`). It reads the build's own output; its rules give the same lines on a table that holds
the corrections already.

**G. Stereochemistry.** `stereo/stereo_flags.py` finds the stereo elements of every structure;
`stereo/stereo_resolve.py` makes one entry per paper, structure and name with an open element, closes entries whose
name states the configuration, sets the convention for C=N and azo bonds and writes the final table;
`stereo/stereo_run.py` prepares the reading of the papers by agents, checks and merges their answers;
`stereo/stereo_manual.py` holds the decisions on single entries that the coordinating language model took where
the reading agents were unsure; `stereo/stereo_assume.py` sets the stated assumptions
(natural forms, racemates by synthesis, the size rule for double bonds); `stereo/stereo_lib.py` and
`stereo/stereo_pubchem.py` are shared functions (stereoisomers, OPSIN and PubChem look-ups). The outputs the build
reads are `stereo/stereo_final_v2_0.csv` and `stereo/stereo_entries_v2_0.csv`.

**H. The build.** `recheck/build_v2_0.py` (run as `python -I -X utf8 build_v2_0.py --out DIR`; `--out` is required;
`--matpass DIR` and `--fc DIR` name other folders for the material pass and the final corrections):

1. maps the ExCorr block (blocks `excorr_v1`, `excorr_added`, `cordata`) to the columns of ExCorr 2.0; repairs DOIs
   (cut-off DOIs from the result file of the paper the row was read against, full-width characters, one spelling
   per DOI); fills a missing year from Crossref or the reference string;
2. reads the mined block from every run in `mendeley/opus/` (a paper read in the pilot run and again later counts
   in the later run), the values of the coating pass (ids `K...`, kept stable through `mendeley/coating/k_ids.csv`),
   the citations, and the material and setup entry of each value;
3. marks cross-block duplicates (`cross_block_duplicates.csv`), sets base metals by substrate where needed and
   stops if a printed composition names another main element;
4. writes the material and setup entries of the material pass into the rows of the ExCorr blocks;
5. normalises journal names, sets `value_from_figure` for ExCorr rows located only in a figure, and applies the row
   fixes of the material pass (the build stops if a row's value is no longer the old value of its line);
6. applies `final_corrections.csv` (every line is checked against the DOI and the efficiency of its row);
7. sets `application`, `substrate_kind`, `coating` and `application_dose` (coating pass, rules on the mined rows,
   classes per row, galvanised layers) and moves the concentration of rows not in solution to `application_dose`;
8. derives the structure columns with RDKit (`tools/v2_harmonize.py`), writes the configuration of the stereo step
   into `isomeric_SMILES` and `inchikey` (the build stops if an assignment is not a stereoisomer of the row's
   structure), the compound key, the concentrations in mM and ppm, the medium family and the alloy family;
9. sets the scope flags (retractions from `retracted.csv`, editorial notices, polymers, final corrections,
   computed efficiencies, stereo flags), `value_ok` and `default_filter`;
10. finds pairs of papers that print at least three values alike (`repeats_values_of`, with the decisions of
    `repeat_pair_decisions.csv`);
11. writes the MILES string of every row of the default filter on a metal (`tools/miles_writer.py`);
12. writes `excorr_v2_0.parquet` / `.csv`, the molecule, paper, material, setup and stereo tables, the list of pairs,
    the rating of the entries of the Gong collection (`tools/gong_lenient.py`), the values left out with the reason,
    `STATS_v2_0.md`, a `README_v2_0.md` and `BUILD_STAMP_v2_0.txt`.

## 3 The build stamp

`BUILD_STAMP_v2_0.txt` (in `data/` of the repository) records the counts of the build and the SHA-256 of its inputs:
the ExCorr block and the script and result files it was built from (`results/*.json`: 395 files,
`results_cordata/*.json`: 118 files, each set as one hash over the sorted file hashes), the `final_values.csv` of
each run of the mined block, the build script and its modules, every list of decisions, the files of the coating
pass and the material pass, the Crossref caches, the Mendeley source table, the stereo tables, three protocols and
an internal report of the material pass (hashed only; their content is not used), and the versions of Python,
RDKit, pandas and NumPy. A rebuild from the same inputs can be checked against these hashes.

The files in this folder are not byte-identical with the scripts the stamp hashes: absolute paths were made
relative and comments and docstrings that pointed to internal material were reworded (`FILES.md` lists every edit;
the code itself is unchanged except for the path statements and one line of a README template in
`build_v2_0.py`). The hashes of the originals are in `FILES.md`; for
`build_v2_0.py`, `build_v1_2.py`, `tools/v2_harmonize.py`, `tools/coating_rows_mined.py`, `tools/gong_lenient.py`,
`tools/final_corrections.py`, `tools/miles_writer.py`, `tools/md_matpass.py` and `tools/matpass_fixes.py` they are the
hashes in the stamp. The stamp line `material pass:` prints the folder of the material pass as an absolute path on
the machine that runs the build; in the stamp of the repository this line names the folder relative to the build
tree. The comments and the working README that `build_v2_0.py` writes name further working files of the project
(a list of open questions, reports of review rounds, notes on the MILES encoding); they are not distributed.

## 4 Inputs of the build

| input (relative to the root) | written by | in the repository |
|---|---|---|
| `recheck/release/v2_0/_excorr_block/excorr_corrected_v1_2.parquet` | `build_v1_2.py` | no: intermediate table with the recheck log of every row |
| `corrected/excorr_corrected_v1_1.parquet` (input of `build_v1_2.py`) | an earlier check of ExCorr 1.0 (code not in this folder) | no |
| `recheck/results/*.json`, `recheck/results_cordata/*.json` | reading agents (A) | no: answers with text of the papers |
| `recheck/manifest.csv`, `recheck/crossref_cache.json` | `build_manifest.py` | no (Crossref metadata) |
| `recheck/mendeley/opus/<run>/*.csv`, the agents' answers in `out/` or the run archives | `md_opus.py merge`, `n01x_song2025_build.py`, `n03x_delft_build.py` | no: answers with text of the papers; the values that were left out are released as `mined_values_not_included.csv` |
| `recheck/mendeley/coating/*.csv` and the archive of the coating answers | `md_coating.py`, `md_coating_rows.py`, `coating_galvanised.py`, `coating_audit_fixes.py`; `rows_classes_audit.csv`, `galvanised_surface_audit.csv` and `coordinator_overrides.csv` by hand (no script found) | no |
| `recheck/mendeley/material_pass/*.csv` | `md_matpass.py`, `matpass_fixes.py`; `setup_overrides.csv` by hand (no script found) | no: the reading's evidence quotes the papers |
| `recheck/mendeley/new_papers_meta.csv` | `new_papers_meta.py` | no |
| `recheck/mendeley/source/mendeley.parquet` | the table `IE_datasets.xlsx` of the Gong collection (Mendeley Data 10.17632/wm65mb6p29.2, CC BY 4.0) read as strings (script not in this folder) | no; the source is public |
| `screen/mendeley_papers.csv`, `screen/crossref_mendeley_title_cache.json` | screening of the Gong collection: titles resolved to DOIs (script not in this folder) | no |
| `stereo/stereo_final_v2_0.csv`, `stereo/stereo_entries_v2_0.csv` | `stereo_resolve.py apply` after the steps of G | the entries table is released as `stereo_entries_v2_0.csv` (columns renamed) |
| `recheck/final_corrections.csv` (`final_review.csv` hashed only) | `final_corrections.py` | no |
| `recheck/retracted.csv`, `recheck/editorial_notices.csv` | `retraction_check.py`, `retraction_bulk.py` and the agents' notes, entered by hand | yes, in this folder (in `retracted.csv` the column `seen` is shortened, so its hash differs from the stamp) |
| `recheck/polymer_review.csv`, `recheck/cross_block_duplicates.csv`, `recheck/repeat_pair_decisions.csv` | lists of decisions | no |
| `recheck/paper_titles.csv` | `paper_titles.py` | no |

The scripts of the passes read further files that are not distributed: the papers (`cache/papers/`), the publisher
XML (`cache/elsevier/`), the prompts and protocols in `recheck/mendeley/` (the protocols are in the folder `protocols/` of the
repository), the API key of OpenRouter (`md_extract.py` reads the line `OPENROUTER_API_KEY=` of a file `.env` at the
root of the build tree; no key is in this folder), and two published source files under `external/`: the Word
supplement of Song et al. 2025 (`1-s2.0-S0010938X25002306-mmc1.docx`) and the processed table of the Delft dataset
(10.4121/4de7f57f-b694-4cf1-b8a5-69c10e865568.v1).

## 5 Environment

The stamp of the released build records Python 3.11.7, RDKit 2023.03.3, pandas 2.1.4 and NumPy 1.26.4 (InChIKeys
and `compound_key` depend on the RDKit version). The build also needs a Parquet engine (pyarrow); its version is not
recorded. The pipeline scripts use PyMuPDF (`fitz`), lxml, requests and python-docx; their versions were not
recorded either. Run the scripts with `python -I -X utf8` from the folder named in their docstrings.

## 6 What could not be established

- The build script, its modules, `md_matpass.py`, `matpass_fixes.py` and `final_corrections.py` are the versions
  whose hashes the stamp records; the stereo scripts are the copy kept with the build's inputs. The other scripts
  of the passes (B to E) are their last versions. They were changed while the runs went on, and no hash of the
  version that ran a given run was kept, so for an early run the script that ran it may have differed. The dates of
  the files are consistent with the last versions having written the merged tables of the coating pass, of the two
  sources read by script and of the last runs of the second pass.
- `README_v2_0.md`, which the build writes, is an internal document of the build: its text names internal files
  and states a licence note that is superseded by the licence of the repository. The guide to the dataset is
  `DATASET_GUIDE.md`.
- The scripts that wrote some of the agents' result files of stage A for single papers or batches, the screening of
  the Gong collection, the reading of its source table and the earlier check of ExCorr 1.0 (release v1_1) are not in
  this folder.

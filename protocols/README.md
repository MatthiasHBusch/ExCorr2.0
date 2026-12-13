# Protocols of the readings behind ExCorr 2.0

This folder holds the written protocols and prompts under which language models read the papers behind ExCorr 2.0:
what the agents and the scripted pipeline were told, in the version that the rows of the released build rest on.
The paper summarises them in Section 2.2 ("Compilation and verification") and in Appendix S1 ("Compilation in
detail"); the blocks are those of `DATASET_GUIDE.md`, section 3.

The files are records, not instructions for a reader of the data. They are reproduced verbatim except for the edits
listed at the end. They use the working names of the project: "Mendeley", "the Mendeley dataset" or "Mendeley rows"
is the collection of Gong et al. (published on Mendeley Data); "the miner" is the first pass over its papers, "the
Opus stage" the second pass; "ExCorr v1_1" is ExCorr 1.0 as served in September 2026 after an earlier audit, and
"v1_2" an intermediate build of its corrected rows. A "slug" is a paper's DOI with `/` replaced by `_`; a "brief"
is the per-paper list of values or rows that a script prepared for the agent (briefs, answer files and the scripts
are not part of this folder). `RECHECK`, `WORK`, `RUN`, `ROWS`, `STEREO` and `PAPERS` are working folders that the
task text named. "The user" is the author who directed the readings and decided open cases; "the
orchestrator" or "coordinator" is the coordinating language-model agent that prepared the tasks and merged the
answers.

## Index

| file | reading | block(s) | in the paper | model (as the paper states it) |
|---|---|---|---|---|
| `excorr1_recheck.md` | recheck of the rows of ExCorr 1.0 against the cited paper, field by field; also the re-sourcing of rows against their true source and the re-check of rows ExCorr 1.0 had already closed | `excorr_v1`, `excorr_added` | Sec. 2.2; App. S1.1, S1.4 | Claude Opus 5.5 in Claude Code (Sec. 2.2) |
| `excorr1_recheck_normalize.md` | follow-up task of the recheck: the machine-readable corrections (action, corrections, additions) added to result files written before the protocol required them | `excorr_v1`, `excorr_added` | Sec. 2.2 | as above |
| `excorr1_recheck_horner_match.md` | the 542 rows of ExCorr 1.0 from Horner and Meisel (1978), matched to the tables of the paper that holds them | `excorr_v1` | Sec. 2.2 (the rows read against another paper than the one cited) | as above |
| `cordata_reading.md` | reading of the CORDATA measurements against their papers (tasks `add`, `compare`, `lead`) | `cordata`; fixes to `excorr_v1` | Sec. 2.2; App. S1.1, S1.4 | Claude Opus 5.5 in Claude Code (Sec. 2.2) |
| `cordata_reading_task.md` | the task text given with the CORDATA batches (reads with `cordata_reading.md` and `excorr1_recheck.md`) | `cordata` | Sec. 2.2 | as above |
| `cordata_inferred_fields.md` | pass over the CORDATA result files: conditions stated, implied (kept and listed as inferred, e.g. room temperature as 23.3 C) or not given (cleared) | `cordata` | Sec. 2.2; App. S1.4 | not stated separately |
| `mining_first_pass_extraction_prompt.md` | first pass, step (i): whole-paper reading, three times per paper (system prompt) | `mined`, `mined_search` | Sec. 2.2; App. S1.2 | Claude Haiku 5.5 through the OpenRouter API, reasoning "xhigh" (App. S1.2) |
| `mining_first_pass_table_context_prompt.md` | first pass, step (ii): the context of the tables (compounds behind the labels, method and conditions per table) | `mined`, `mined_search` | App. S1.2 | as above |
| `mining_first_pass_table_plan_prompt.md` | first pass, step (ii): two independent plans per table for the scripted cell reading | `mined`, `mined_search` | App. S1.2 | as above |
| `mining_first_pass_table_transcription_prompt.md` | first pass, step (ii): transcription by the model, in parts of at most 40 values, where no usable table grid exists | `mined`, `mined_search` | App. S1.2 | as above |
| `mining_first_pass_review_prompt.md` | first pass, step (iv): review of the values against the paper, at most 40 per call, and the single-compound check | `mined`, `mined_search` | App. S1.2 | as above |
| `mining_first_pass_user_messages.md` | the user messages that went with the five system prompts above | `mined`, `mined_search` | App. S1.2 | as above |
| `mining_second_pass.md` | second pass: the agents' check of the first pass table by table, the verdicts on the entries of the collection of Gong et al., and the material and setup entries | `mined`, `mined_search` | Sec. 2.2; App. S1.2, S1.3, S1.4 | Claude Opus 5.5 in Claude Code, reasoning "xhigh" for the papers of the Gong collection (App. S1.2); the materials-only packs: Claude Sonnet 5.5 (App. S1.3) |
| `mining_second_pass_task.md` | the task texts of a pack of the second pass and of a materials-only pack | `mined`, `mined_search` | App. S1.2, S1.3 | as above |
| `material_pass.md` | material pass over the papers of ExCorr 1.0 and CORDATA: material and setup entries, and checks of the conditions, the source and the kind of each efficiency | `excorr_v1`, `excorr_added`, `cordata` | Sec. 2.2; App. S1.3 | Claude Sonnet 5.5 (Sec. 2.2: "second checks, for example of the material of a paper") |
| `material_pass_task.md` | the task text of a pack of the material pass | as above | as above | as above |
| `coating_pass.md` | coating pass: the values left out as films, coatings, vapour-phase tests and the like read again, and the rows of the other blocks classified (`application`, `substrate_kind`, `coating`, `application_dose`) | `mined` (ids `K...`); classes for all blocks | Sec. 2.1, 2.2; App. S1.2 | not stated |
| `coating_pass_task.md` | the task texts of the two kinds of pack of the coating pass | as above | as above | not stated |
| `stereochemistry_rules.md` | what the papers state about the configuration of the compounds (`stereo_entries_v2_0.csv`, `stereo_v2_0.csv`); the task text and the `TOOL` commands are added at the end | all blocks | Sec. 2.2 (structures) | not stated |

The two screening sources read by script (Sec. 2.2) have no reading protocol: the supplementary table of Song et al.
(2025) and the dataset of Özkan et al. were parsed by script, and the structures taken from the source or from
PubChem.

## Names in the files and the files here

The protocols refer to each other by their working names:

| name in the text | file here |
|---|---|
| `PROTOCOL.md` | `excorr1_recheck.md` |
| `NORMALIZE_TASK.md` | `excorr1_recheck_normalize.md` |
| `MATCH_TASK.md` (folder `horner/`) | `excorr1_recheck_horner_match.md` |
| `PROTOCOL_CORDATA.md` | `cordata_reading.md` |
| `cordata/AGENT_TASK.md` | `cordata_reading_task.md` |
| `cordata/INFERRED_TASK.md` | `cordata_inferred_fields.md` |
| `mendeley/EXTRACT_PROMPT.md` (version `EXTRACT_PROMPT_v3.md`) | `mining_first_pass_extraction_prompt.md` |
| `mendeley/TABLE_CONTEXT_PROMPT.md` | `mining_first_pass_table_context_prompt.md` |
| `mendeley/TABLE_PLAN_PROMPT.md` | `mining_first_pass_table_plan_prompt.md` |
| `CHUNK_PROMPT` in `tools/md_plan.py` | `mining_first_pass_table_transcription_prompt.md` |
| `mendeley/HAIKU_REVIEW_PROMPT.md`, `SCOPE_TASK` in `tools/md_hreview.py` | `mining_first_pass_review_prompt.md`, `mining_first_pass_user_messages.md` |
| `mendeley/OPUS_PROTOCOL.md` | `mining_second_pass.md` |
| `mendeley/MATERIAL_PASS_PROTOCOL.md` | `material_pass.md` |
| `mendeley/COATING_PROTOCOL.md` | `coating_pass.md` |
| `STEREO_PROTOCOL.md` | `stereochemistry_rules.md` |

Tools named in the texts (`tools/md_opus.py`, `check_result.py`, `stereo_run.py`, ...) are the project's scripts:
they prepared the briefs, rendered pages, and validated the format of each answer before it was merged.
"Open question 39" in `mining_second_pass.md` is an entry of the list of open questions that a chemist reviewed.

## Versions

The protocols gained rules while the readings ran (Sec. 2.2). The files here are the last version, which is the
version the build was made with:

- `mining_second_pass.md`, `material_pass.md`, `coating_pass.md`: their sources are identical (SHA-256) to the files
  whose hashes the build stamp of the released build records; the copies here differ from them only by the
  bracketed edits listed at the end.
- `mining_second_pass.md` reached this text on 7 November 2026. The second-pass answers of the runs m12 to m19 and of
  the literature search (n01, n02), and of 169 of the 200 papers of run m11, were written under it. The runs m01 to
  m10 and 31 papers of m11 were answered under earlier states of the same file, which grew to this one by added
  rules. Of these states only the last one was kept; it lacks only the paragraph that begins '"Column" also means
  one compound's or one medium's block of rows' (marked "m11, 2026-11-07"). The materials-only packs (956
  papers of runs m01 to m06) were answered between 2 and 4 November 2026 under the section "Material and setup" as
  it stood then; it was refined during those packs.
- First pass: every run of the released mined blocks (m01 to m19, n01, n02) used the extraction prompt in this
  version (`v3`) at reasoning effort "xhigh". For the review prompt and the single-compound check, the stored
  answers carry a hash of the prompt they were made with; they match these texts.
- `excorr1_recheck.md` is the last version (26 October 2026). The first readings of ExCorr 1.0 were made under
  earlier states of it, before the section "Machine-readable corrections" existed; `excorr1_recheck_normalize.md`
  added those fields to the earlier result files.
- `cordata_reading.md`: the CORDATA papers were read under this protocol before the bullet on unstated and implied
  conditions was added (28 October 2026); `cordata_inferred_fields.md` then applied that bullet to all 118 result
  files.
- `coating_pass.md`: the pilot pack was read before four additions (mixed groups, pigments named by a formula,
  approximate numbers as noise, `duration_h` as the time in the test medium); every later pack under this text.
- `stereochemistry_rules.md`: the reading of the stereo entries ran on 2 December 2026 under this text. The file
  was last saved a few minutes after the first answers had been written (about 12 of 541 papers); what changed then
  is not recorded.

## What was edited for publication

The texts are verbatim. Edits were made only where something must not be public, and each is marked in place in
square brackets: absolute paths and Windows user names on our machines were replaced by a neutral name (`[papers]`
for the folder of the paper files, `[recheck folder]`, `[material pass working folder]`, `[coating pass working
folder]`, `[cordata folder]`), the name of our project folder by `[the project folder]`, and the place where
credentials are stored by `[the credentials folder]`. No e-mail address, key, token, cluster account or name of a
private person occurs in the texts. Text that was not part of what the models were told is marked
`[Added for publication: ...]` (the introductions of the files written out from code, and the last section of
`stereochemistry_rules.md`). Edits per file:

| file | edits |
|---|---|
| `excorr1_recheck.md` | 1 (path) |
| `excorr1_recheck_normalize.md` | 2 (paths) |
| `excorr1_recheck_horner_match.md` | 1 (path) |
| `cordata_reading.md` | 2 (paths) |
| `cordata_reading_task.md` | 4 (2 paths, project folder, credentials folder) |
| `cordata_inferred_fields.md` | 4 (2 paths, project folder, credentials folder) |
| `mining_first_pass_extraction_prompt.md` | 0 |
| `mining_first_pass_table_context_prompt.md` | 0 |
| `mining_first_pass_table_plan_prompt.md` | 0 |
| `mining_first_pass_table_transcription_prompt.md` | 0 (introduction added) |
| `mining_first_pass_review_prompt.md` | 0 |
| `mining_first_pass_user_messages.md` | 0 (written out from code; introduction and labels added) |
| `mining_second_pass.md` | 3 (path, project folder, credentials folder) |
| `mining_second_pass_task.md` | 0 (introduction added) |
| `material_pass.md` | 2 (path, credentials folder) |
| `material_pass_task.md` | 0 (introduction added) |
| `coating_pass.md` | 3 (path, project folder, credentials folder) |
| `coating_pass_task.md` | 0 (introduction added) |
| `stereochemistry_rules.md` | 1 (path); last section added |

The templates written out from code keep their placeholders in braces (`{pk}`, `{HERE.as_posix()}`, ...); the
scripts filled them in with the pack's name, counts and the working folders.

[Added for publication: the text below is a string of the script `tools/md_opus.py` (function `prompt`: the task text of a pack), written out verbatim. Text in braces `{...}` is filled in by the script at run time.]

Task text of a pack of the second pass (packs `pNN`):

```
Check {len(slugs)} papers of the Mendeley miner (Opus stage, run "{run}", pack {pk}).

RECHECK = {HERE.as_posix()}
RUN = {R.as_posix()}

Read RECHECK/mendeley/OPUS_PROTOCOL.md in full and follow it. Your papers are listed in RUN/packs/{pk}.txt, one slug
per line. For each paper, in that order: read RUN/briefs/<slug>.md, check every group against the paper at the depth
the brief gives, add the material and setup block, write RUN/out/<slug>.json, and run
`python -I -X utf8 RECHECK/tools/md_opus.py validate {run} <slug>`; fix what it reports before the next paper. Skip
papers whose out file already validates.

Reply with one line per paper: slug, groups checked (brief/full/transcribe/add), values accepted / corrected /
rejected / added, and the most important finding. Then list anything you could not settle.
```

Task text of a materials-only pack (packs `qNN`, for the papers whose values were checked before the material step was added):

```
Add the material and setup block to {len(slugs)} papers whose values are checked already (Opus stage, run
"{run}", materials pack {pk}).

RECHECK = {HERE.as_posix()}
RUN = {R.as_posix()}

Read RECHECK/mendeley/OPUS_PROTOCOL.md: "How to read the paper", "Material and setup" and "Rules". Your papers are
listed in RUN/packs_mat/{pk}.txt, one slug per line. For each paper, in that order: read RUN/briefs_mat/<slug>.md,
read the paper's experimental section (and its composition table, if any), write RUN/out_mat/<slug>.json with the
keys slug, materials, setup, mendeley_material and summary, and run
`python -I -X utf8 RECHECK/tools/md_opus.py validate {run} <slug> --mat`; fix what it reports before the next paper.
Skip papers whose out_mat file already validates. Do not change RUN/out/.

Reply with one line per paper: slug, materials (designation, composition given or not), Mendeley sets right / wrong
(fields). Then list anything you could not settle.
```

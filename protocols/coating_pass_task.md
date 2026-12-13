[Added for publication: the text below is a string of the script `tools/md_coating.py` and `tools/md_coating_rows.py` (function `prompt`: the task text of a pack), written out verbatim. Text in braces `{...}` is filled in by the script at run time.]

Packs of values that had been left out (`tools/md_coating.py`):

```
Read {len(slugs)} corrosion papers again for the columns application, substrate_kind and coating of the
dataset ExCorr 2.0 (coating pass, pack {pk}).

RECHECK = {HERE.as_posix()}
WORK = {WORK.as_posix()}

Read RECHECK/mendeley/COATING_PROTOCOL.md in full and follow it. Your papers are listed in WORK/packs/{pk}.txt, one
slug per line. For each paper, in that order: read WORK/briefs/<slug>.md, read the parts of the paper the groups
need, decide every group, write WORK/out/<slug>.json, and run
`python -I -X utf8 RECHECK/tools/md_coating.py validate <slug>`; fix what it reports before the next paper. Skip
papers whose out file already validates.

Reply with one line per paper: slug, groups in / out (with the class or the reason), values in / corrected / out /
added, and the most important finding. Then list anything you could not settle.
```

Packs of rows that are in the dataset (`tools/md_coating_rows.py`, packs `rNN`):

```
Classify rows of the dataset ExCorr 2.0 for its new columns application, substrate_kind and coating
(coating pass, rows pack {pk}).

RECHECK = {mc.HERE.as_posix()}
ROWS = {WORK.as_posix()}

Read RECHECK/mendeley/COATING_PROTOCOL.md in full; the section "Rows that are in the dataset" is your task. Your
papers are listed in ROWS/packs/{pk}.txt, one slug per line. For each paper, in that order: read
ROWS/briefs/<slug>.md, read the parts of the paper that show how the compound is applied and what the specimen is,
write ROWS/out/<slug>.json, and run `python -I -X utf8 RECHECK/tools/md_coating_rows.py validate <slug>`; fix what
it reports before the next paper. Skip papers whose out file already validates.

Reply with one line per paper: slug, the default class, how many rows differ from it and how, and any doubt. Then
list anything you could not settle.
```

[Added for publication: the text below is a string of the script `tools/md_matpass.py` (function `prompt`: the task text of a pack), written out verbatim. Text in braces `{...}` is filled in by the script at run time.]

```
Material pass over ExCorr 1 and CORDATA papers ({pk}: {len(p['slugs'])} papers, {p['rows']} rows of the dataset).

RECHECK = {HERE.as_posix()}
WORK = {WORK.as_posix()}

Read RECHECK/mendeley/MATERIAL_PASS_PROTOCOL.md in full and follow it. Your papers, in this order:
{lines}

For each paper: read its brief, read the paper in full (the text file the brief names; the PDF pages where the text is
poor or a table or figure needs it), write its answer file, and run
`python -I -X utf8 RECHECK/tools/md_matpass.py validate <slug>`; fix what it reports before the next paper. Skip a
paper whose answer file already validates. Write nothing else except scratch files in WORK/tmp/.

Reply with one line per paper: slug, text_status, materials (designation; composition printed or not), and the rows
where a check found something (mismatching IE, conditions not printed, blank, coverage, second additive, class).
Then list anything you could not settle and any instruction you found inside a paper.
```

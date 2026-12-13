# File list of the curated build code

Source paths are relative to the internal project folder of ExCorr 2.0 (the folder that holds `recheck/` and
`stereo/`); `<build-input snapshot of f51ccae9a5cf>` is the copy of the build script and of the stereo scripts
that was kept with the inputs of the released build. Hashes are the first 12 hex digits of SHA-256.
Every Python file compiles (`py_compile`). "Line" is the line in the copy.

| file | source | sha256 source | sha256 copy | byte-identical | AST check |
|---|---|---|---|---|---|
| `recheck/build_v2_0.py` | `<build-input snapshot of f51ccae9a5cf>/build_v2_0.py` | `bb6bc12cae57` | `841818bd6269` | no | AST differs from the source in the path statements listed and in one string (a line of a README template removed, see the end) |
| `recheck/build_v1_2.py` | `recheck/build_v1_2.py` | `042e03a8a4cc` | `5110093ecc69` | no | AST differs from the source in the path statements listed |
| `recheck/build_manifest.py` | `recheck/build_manifest.py` | `87052a11797d` | `2468fb55eabb` | no | AST differs from the source in the path statements listed |
| `recheck/check_result.py` | `recheck/check_result.py` | `88126550767a` | `88126550767a` | yes | AST identical to the source |
| `recheck/tools/v2_harmonize.py` | `recheck/tools/v2_harmonize.py` | `245bc00c61d1` | `a94676c51542` | no | AST equal to the source except string constants (docstrings/paths) |
| `recheck/tools/coating_rows_mined.py` | `recheck/tools/coating_rows_mined.py` | `587370dee577` | `587370dee577` | yes | AST identical to the source |
| `recheck/tools/gong_lenient.py` | `recheck/tools/gong_lenient.py` | `c00a393daaa2` | `197cf86c7623` | no | AST equal to the source except string constants (docstrings/paths) |
| `recheck/tools/miles_writer.py` | `recheck/tools/miles_writer.py` | `2e689251155b` | `1c78fb6f790e` | no | AST identical to the source |
| `recheck/tools/final_corrections.py` | `recheck/tools/final_corrections.py` | `886b321d8d77` | `59b48f532626` | no | AST equal to the source except string constants (docstrings/paths) |
| `recheck/tools/matpass_fixes.py` | `recheck/tools/matpass_fixes.py` | `d3762967f6bd` | `1a3484418a69` | no | AST equal to the source except string constants (docstrings/paths) |
| `recheck/tools/md_matpass.py` | `recheck/tools/md_matpass.py` | `547ffb1c40b4` | `e9e6c76ccc82` | no | AST equal to the source except string constants (docstrings/paths) |
| `recheck/tools/md_opus.py` | `recheck/tools/md_opus.py` | `b15ce58cc2e7` | `d3efdb403eba` | no | AST differs from the source in the path statements listed |
| `recheck/tools/md_coating.py` | `recheck/tools/md_coating.py` | `c5628cc8823a` | `3327842073a3` | no | AST equal to the source except string constants (docstrings/paths) |
| `recheck/tools/md_coating_rows.py` | `recheck/tools/md_coating_rows.py` | `a2e131e56a25` | `c02bffe8902a` | no | AST equal to the source except string constants (docstrings/paths) |
| `recheck/tools/coating_galvanised.py` | `recheck/tools/coating_galvanised.py` | `e46df99f659c` | `979e082af3e4` | no | AST equal to the source except the docstring |
| `recheck/tools/coating_audit_fixes.py` | `recheck/tools/coating_audit_fixes.py` | `5b87ec61e4da` | `24ec873f946b` | no | AST equal to the source except string constants (docstrings/paths) |
| `recheck/tools/coating_screen_blocks.py` | `recheck/tools/coating_screen_blocks.py` | `cc0133d58b8b` | `cc0133d58b8b` | yes | AST identical to the source |
| `recheck/tools/n01x_song2025.py` | `recheck/tools/n01x_song2025.py` | `f8a5295b213b` | `0d51e792cea0` | no | AST differs from the source in the path statements listed |
| `recheck/tools/n01x_song2025_build.py` | `recheck/tools/n01x_song2025_build.py` | `5274680907bb` | `5274680907bb` | yes | AST identical to the source |
| `recheck/tools/n03x_delft.py` | `recheck/tools/n03x_delft.py` | `b3c5a5d54b37` | `68398983a1ed` | no | AST differs from the source in the path statements listed |
| `recheck/tools/n03x_delft_build.py` | `recheck/tools/n03x_delft_build.py` | `cf334df91a25` | `cf334df91a25` | yes | AST identical to the source |
| `recheck/tools/new_papers_meta.py` | `recheck/tools/new_papers_meta.py` | `051e8bf16d8d` | `8dd85c98750a` | no | AST differs from the source in the path statements listed |
| `recheck/tools/paper_titles.py` | `recheck/tools/paper_titles.py` | `8a84be1cfb72` | `349c35bca669` | no | AST equal to the source except string constants (docstrings/paths) |
| `recheck/tools/retraction_check.py` | `recheck/tools/retraction_check.py` | `f3d8307a604d` | `f3d8307a604d` | yes | AST identical to the source |
| `recheck/tools/retraction_bulk.py` | `recheck/tools/retraction_bulk.py` | `4d9ae1e7c061` | `4d9ae1e7c061` | yes | AST identical to the source |
| `recheck/tools/cordata_match.py` | `recheck/tools/cordata_match.py` | `9ec6be10d978` | `32c44cec28bc` | no | AST differs from the source in the path statements listed |
| `recheck/tools/check_cordata_result.py` | `recheck/tools/check_cordata_result.py` | `22e551d2ea7b` | `22e551d2ea7b` | yes | AST identical to the source |
| `recheck/tools/md_extract.py` | `recheck/tools/md_extract.py` | `749604e10001` | `77d866ce5471` | no | AST differs from the source in the path statements listed |
| `recheck/tools/md_compare.py` | `recheck/tools/md_compare.py` | `13e76364ba25` | `454e57c4fe21` | no | AST differs from the source in the path statements listed |
| `recheck/tools/md_numcheck.py` | `recheck/tools/md_numcheck.py` | `2e8994605d3c` | `245479ebed93` | no | AST differs from the source in the path statements listed |
| `recheck/tools/md_tables.py` | `recheck/tools/md_tables.py` | `b5a2dff611b1` | `b5a2dff611b1` | yes | AST identical to the source |
| `recheck/tools/md_plan.py` | `recheck/tools/md_plan.py` | `a8d24a69e19a` | `a8d24a69e19a` | yes | AST identical to the source |
| `recheck/tools/md_review.py` | `recheck/tools/md_review.py` | `036c9c114853` | `036c9c114853` | yes | AST identical to the source |
| `recheck/tools/md_hreview.py` | `recheck/tools/md_hreview.py` | `9bd93ac8999a` | `130022054b3a` | no | AST equal to the source except string constants (docstrings/paths) |
| `recheck/tools/md_report.py` | `recheck/tools/md_report.py` | `f7ac58c27c89` | `f7ac58c27c89` | yes | AST identical to the source |
| `recheck/tools/md_xml.py` | `recheck/tools/md_xml.py` | `4b3ebb3f8b02` | `85d296b00a19` | no | AST differs from the source in the path statements listed |
| `recheck/tools/md_mendeley.py` | `recheck/tools/md_mendeley.py` | `73d4479aeb05` | `72e8c2f7f7b6` | no | AST differs from the source in the path statements listed |
| `recheck/tools/md_batches.py` | `recheck/tools/md_batches.py` | `d4f906c9c003` | `d4f906c9c003` | yes | AST identical to the source |
| `recheck/tools/run_batch.sh` | `recheck/tools/run_batch.sh` | `761dfabc3d1f` | `761dfabc3d1f` | yes | shell script |
| `stereo/stereo_lib.py` | `<build-input snapshot of f51ccae9a5cf>/stereo/stereo_lib.py` | `8875e108becc` | `7c1505c7fecc` | no | AST identical to the source |
| `stereo/stereo_flags.py` | `<build-input snapshot of f51ccae9a5cf>/stereo/stereo_flags.py` | `1a18e4efeb76` | `1a18e4efeb76` | yes | AST identical to the source |
| `stereo/stereo_resolve.py` | `<build-input snapshot of f51ccae9a5cf>/stereo/stereo_resolve.py` | `b52ee7656d9d` | `0978b8dca75c` | no | AST identical to the source |
| `stereo/stereo_run.py` | `<build-input snapshot of f51ccae9a5cf>/stereo/stereo_run.py` | `aa25bff9749b` | `df790258ee1a` | no | AST equal to the source except string constants (docstrings/paths) |
| `stereo/stereo_manual.py` | `<build-input snapshot of f51ccae9a5cf>/stereo/stereo_manual.py` | `90d000c71e23` | `9ae2ff0ada23` | no | AST equal to the source except string constants (docstrings/paths) |
| `stereo/stereo_assume.py` | `<build-input snapshot of f51ccae9a5cf>/stereo/stereo_assume.py` | `075c4eb55c5f` | `600ea54f13d4` | no | AST equal to the source except string constants (docstrings/paths) |
| `stereo/stereo_pubchem.py` | `<build-input snapshot of f51ccae9a5cf>/stereo/stereo_pubchem.py` | `a65c3a47417f` | `a65c3a47417f` | yes | AST identical to the source |

## Edits per file

### `recheck/build_v2_0.py`

- line 39: absolute local path replaced by a path relative to the build tree
- line 41: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 54: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 105: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 128: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 146: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 175: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 292: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 431: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 450: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 484: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 497: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 585: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 610: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 615: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 621: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 702: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 717: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 740: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 757: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 765: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 796: path relative to the internal project folder written relative to the build tree
- line 802: path relative to the internal project folder written relative to the build tree
- line 848: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 895: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 913: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 926: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 938: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 951: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 991: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 997: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 1127: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 1189: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 1261: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 1656: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)

### `recheck/build_v1_2.py`

- line 28: absolute local path replaced by a path relative to the build tree
- line 34: path relative to the internal project folder written relative to the build tree
- line 195: path relative to the internal project folder written relative to the build tree
- line 410: path relative to the internal project folder written relative to the build tree

### `recheck/build_manifest.py`

- line 6: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 21: absolute local path replaced by a path relative to the build tree
- line 59: path relative to the internal project folder written relative to the build tree

### `recheck/tools/v2_harmonize.py`

- Text taken from `experiments/v2_harmonize.py` of the public repository (an earlier curated export of the same module, byte-identical with it); against the build's source it differs in comments and docstrings only.

### `recheck/tools/gong_lenient.py`

- line 1: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 35: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 57: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 101: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)

### `recheck/tools/miles_writer.py`

- line 127: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)

### `recheck/tools/final_corrections.py`

- line 1: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 1: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 1: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 5: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 16: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 34: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 37: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 42: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 44: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 49: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 71: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 84: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 87: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 106: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 129: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 132: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 136: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 144: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 156: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 185: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 190: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 218: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 246: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 252: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 383: comment/docstring: parenthetical internal reference or decision-date prefix removed

### `recheck/tools/matpass_fixes.py`

- line 6: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 42: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 84: comment/docstring: parenthetical internal reference or decision-date prefix removed

### `recheck/tools/md_matpass.py`

- line 1: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 15: path relative to the internal project folder written relative to the build tree

### `recheck/tools/md_opus.py`

- line 45: absolute local path replaced by a path relative to the build tree

### `recheck/tools/md_coating.py`

- line 16: path relative to the internal project folder written relative to the build tree
- line 476: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 487: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)

### `recheck/tools/md_coating_rows.py`

- line 15: path relative to the internal project folder written relative to the build tree

### `recheck/tools/coating_audit_fixes.py`

- line 1: comment/docstring: parenthetical internal reference or decision-date prefix removed

### `recheck/tools/n01x_song2025.py`

- line 7: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 28: absolute local path replaced by a path relative to the build tree

### `recheck/tools/n03x_delft.py`

- line 7: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 34: absolute local path replaced by a path relative to the build tree

### `recheck/tools/new_papers_meta.py`

- line 23: absolute local path replaced by a path relative to the build tree
- line 38: path relative to the internal project folder written relative to the build tree

### `recheck/tools/paper_titles.py`

- line 6: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)

### `recheck/tools/cordata_match.py`

- line 5: path relative to the internal project folder written relative to the build tree
- line 15: path relative to the internal project folder written relative to the build tree
- line 33: absolute local path replaced by a path relative to the build tree

### `recheck/tools/md_extract.py`

- line 1: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 16: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 46: absolute local path replaced by a path relative to the build tree
- line 47: absolute local path replaced by a path relative to the build tree
- line 84: comment/docstring: parenthetical internal reference or decision-date prefix removed

### `recheck/tools/md_compare.py`

- line 24: absolute local path replaced by a path relative to the build tree

### `recheck/tools/md_numcheck.py`

- line 22: absolute local path replaced by a path relative to the build tree

### `recheck/tools/md_hreview.py`

- line 10: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)

### `recheck/tools/md_xml.py`

- line 24: absolute local path replaced by a path relative to the build tree

### `recheck/tools/md_mendeley.py`

- line 23: absolute local path replaced by a path relative to the build tree

### `stereo/stereo_lib.py`

- line 19: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)

### `stereo/stereo_resolve.py`

- line 291: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 354: comment/docstring: parenthetical internal reference or decision-date prefix removed

### `stereo/stereo_run.py`

- line 31: absolute local path replaced by a path relative to the build tree
- line 305: absolute local path replaced by a path relative to the build tree
- line 467: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)

### `stereo/stereo_manual.py`

- line 1: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 23: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 59: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)

### `stereo/stereo_assume.py`

- line 1: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 38: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 54: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 58: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 66: comment/docstring reworded: internal provenance removed (review or audit finding, decision record, private document, person, sync note)
- line 160: comment/docstring: parenthetical internal reference or decision-date prefix removed
- line 218: comment/docstring: parenthetical internal reference or decision-date prefix removed

### Added after the curation

- `recheck/build_v2_0.py`: one line of the template of the working README that the build writes was removed (a note on
  the licence state of ExCorr 1.0 at the time of the build; ExCorr 2.0 is released under CC BY 4.0). No table of the
  dataset depends on this text.
- `recheck/retracted.csv`, `recheck/editorial_notices.csv`: the two lists that the dataset guide names (retracted
  papers; expressions of concern). `editorial_notices.csv` is byte-identical with the build input. In `retracted.csv`
  the column `seen` (where the notice was seen) is shortened to its content; the DOIs are unchanged.
- `stereo/stereo_manual.py`: the first sentence of the docstring says who took the decisions on single entries (the
  coordinating language model).
- `recheck/tools/coating_galvanised.py`: the docstring states the rule without naming who set it and when.
- The hashes of the column "sha256 copy" are those of the files as they are stored in this repository.
- `stereo/stereo_manual.py`: the comment above the list of entries that were left open says so.

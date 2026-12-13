# Corrections to ExCorr 1.0, CORDATA and the collection of Gong et al.

ExCorr 2.0 was compiled from the papers that three earlier collections point to: ExCorr 1.0 (Winkler et al.,
2025), CORDATA (Galvão et al., 2022) and the collection of Gong et al. (Gong, Zhang and Ma, 2026, Mendeley Data,
doi 10.17632/wm65mb6p29.2). Where an entry of one of these collections and our reading of the paper differ,
ExCorr 2.0 holds our reading. This folder lists those entries: for each collection, the entries that differ
from our reading of their papers, with the value in the collection, the value we read from the paper and, where
we have it, the place in the paper. A second table per collection gives the outcome of every entry that was
compared (its identifier and outcome only), so that the counts of the paper can be reproduced.

Please read these lists as what they are:

- **The differences are to our reading, not to a verified truth.** The papers were read by language models
  (agents of Claude models) under written protocols; cases in which an agent was unsure were reviewed by a
  chemist. The reading was checked by hand only on random samples of papers (two samples, described in the
  appendix of the paper). An entry listed here may be right and our reading wrong. Each difference carries the
  DOI and, where we have it, the locator, so that it can be checked against the paper.
- **A difference is not always an error.** The table of error types in the paper counts as an error only what
  is clearly one: a field that a collection leaves empty and that we filled from the paper is not an error;
  neither is a value for a condition that the paper does not state, a temperature within 5 K of a room
  temperature that we entered, a method label of another granularity, or another salt form, charge state or
  stereo label of the same compound. For the collection of Gong et al. a medium from which a minor component was
  left out and a field in which the paper contradicts itself are not counted either. The files say for each
  difference whether that rule counts it (column `table_rule`) and give each entry its outcome under the rule
  (column `table_outcome`).
- **The three collections could not be rated in the same way** (see each section), so their shares are not
  comparable without a qualifier.
- **The lists hold only entries that differ**, plus the outcome tables. They are not copies of the
  collections; for the collections themselves go to their sources. CORDATA is available at
  https://datacor.shinyapps.io/cordata/.

The lists describe the build of ExCorr 2.0 of 2 December 2026 (the parquet file whose hash starts with
`f51ccae9a5cf`). The column `sample_id` joins them to the rows of the dataset.

## Files

| file | rows | size | what |
|---|---|---|---|
| `excorr1_corrections.csv` | 9,121 | 1.6 MB | ExCorr 1.0: one row per field in which the original entry and the released row differ |
| `excorr1_entries.csv` | 5,815 | 0.5 MB | ExCorr 1.0: every row of ExCorr 1.0 with its verdict and outcome |
| `cordata_differences.csv` | 4,013 | 1.1 MB | CORDATA: one row per field in which a measurement differs from the paper, as the reading recorded it |
| `cordata_entries.csv` | 4,822 | 1.6 MB | CORDATA: every measurement with its route and outcome |
| `gong_differences.csv` | 34,967 | 8.1 MB | collection of Gong et al.: one row per field of an entry rated as differing |
| `gong_entries.csv` | 34,662 | 4.2 MB | collection of Gong et al.: every entry of the papers we read, with its rating and outcome |

All files are UTF-8 CSV with a header line. Lists inside a cell are separated by `;`. An empty cell means no
value. The column `table_outcome` takes one of five values throughout: `agrees` (compared, no field differs
under the rule), `differs` (at least one field differs), `no counterpart` (the paper does not hold the entry as
such: not found, not a measured value, not an inhibition of corrosion, or a duplicate), `not verified` (not read
against the paper, or the reading left it open) and `out of scope` (not an efficiency of the kind ExCorr 2.0
holds). The entries compared with the paper are those that agree, differ or have no counterpart.

## ExCorr 1.0

**How the list was made.** We started from ExCorr 1.0 as served on 10 September 2026 (5,815 rows). ExCorr 1.0
has no row identifier; `sample_id` is the index of the compound in four digits and the position of the
measurement under that compound in two (`0019-00`). A first audit of ours marked duplicates and corrected some
entries. Then every row whose source we could obtain was read against the paper it cites, field by field:
compound and structure, concentration and its unit, method, substrate, medium, temperature, immersion time, pH
and efficiency. A row was confirmed, corrected, marked as a duplicate of another row, or marked as not found in
the cited source. Where the cited paper did not hold a row but another paper did, the row was read against that
paper and its reference replaced. Where a row held the value of another method than the one it names, the
paper's value for the named method was added as a new row; these 999 rows (`source_block` = `excorr_added` in
the dataset) are not entries of ExCorr 1.0 and are not listed here. Later, a pass over the papers for the
material and the test setup corrected conditions that belonged to another test, a round of final corrections
took out or changed single values, and DOIs that were cut off or misspelt were repaired. The list compares each
original entry with the row as it stands in the release, and names the step that made each change.

Only a change of a value counts as a difference, not a change of notation: numbers are compared as numbers, DOIs
without the `https://doi.org/` prefix and without regard to case, and the method labels `gravimetry` and
`weight loss`, and `polarization resistance` and `linear polarization resistance`, are the same. The fields
compared are the measurement fields of ExCorr 1.0 and the DOI (the citation): `IUPAC`, `SMILES`,
`BaseMaterial`, `Alloy`, `Method`, `AggressiveComponent`, `pH`, `Temperatue_Celsius` (ExCorr's spelling),
`duration_h`, `Operating_Concentration_mM`, `Operating_Concentration_ppm`, `IE` and `DOI`. Not compared: the
bibliographic text (`References`, `Year`, `Journal`), `CAS`, `MW`, the free-text details, and the raw values
of the blank and of the inhibited test, which the material pass filled for some impedance rows (those fills
are listed in the column `changes` of the dataset).

**`excorr1_corrections.csv`**, one row per field that differs:

| column | meaning |
|---|---|
| `sample_id` | the row of ExCorr 1.0 and of ExCorr 2.0 |
| `DOI` | the DOI of the released row (the paper the row was read against) |
| `field` | the column of ExCorr 1.0 |
| `field_group` | the field in the words of the paper: compound name, structure, material, method, medium, pH, temperature, exposure time, concentration, efficiency, citation |
| `value_excorr1` | the value in ExCorr 1.0 (empty: none) |
| `value_excorr2` | the value in the released row of ExCorr 2.0 (empty: none) |
| `change` | `changed`, `filled` (empty in ExCorr 1.0, filled from the paper), `emptied` (the value was removed), or `changed back` (the recheck changed the field and a later step restored the original value; kept so that the recheck can be counted) |
| `step` | the step that made the change: `first audit`, `recheck` (the reading against the paper), `material and setup pass`, `final corrections`, `DOI repair`, `release rule: concentration only for a compound in solution` (the concentration columns hold only the concentration of a compound dissolved in the test medium), `release rule: not a number` (a non-numeric entry in a numeric column); several steps are separated by `;` |
| `locator` | where in the paper: the place the recheck gave for this change, otherwise the locator of the released row |
| `note` | the note of the change where one exists (for a DOI the reason, such as `true source`; the reason code of the material pass; the reason of a final correction; or a note of the recheck) |
| `table_rule` | how the error table of the paper rates this change of the recheck: `counted`, or not counted as `fill`, `same parent structure`, `name only`; `not rated (not a change of the recheck)` for changes of the other steps |

**`excorr1_entries.csv`**, one row per row of ExCorr 1.0:

| column | meaning |
|---|---|
| `sample_id`, `DOI` | as above |
| `verdict` | the verdict of the row in ExCorr 2.0: `confirmed`, `corrected`, `duplicate`, `not_in_source`, `untested` (paper not available to us), `excluded_recheck`, `suspicious` |
| `recheck_result` | the result of the reading against the paper: `confirmed`, `mismatch`, `not_in_source`, `ambiguous`; empty where the row was not read |
| `duplicate_of` | for a duplicate, the row it repeats |
| `read_against_other_paper` | `yes` where the cited paper did not hold the row and it was read against another paper |
| `out_of_scope_flags` | the flags `out_*` of the dataset that take the row out (a surface coverage, an efficiency from a quantity that does not follow the corrosion rate, an isomer not stated, a single row) |
| `fields_changed` | the fields listed in `excorr1_corrections.csv` for this row (without `changed back`) |
| `table_outcome` | the outcome under the rule of the error table |
| `table_error_types` | for an entry that differs, the types of error the table counts it under |
| `citation_corrected` | `yes` where the citation of a compared row was corrected (the table counts this whether or not another field differs) |

**Counts.** Of the 5,815 rows, 993 were confirmed, 3,980 corrected in at least
one field (829 only in the reference), 171 marked as duplicates
(57 of them in the first audit), 79 not found in the cited
source, 563 not tested because their papers were not available to us, and
29 excluded on recheck or marked as suspicious (column `verdict`);
706 rows were read against another paper than the one cited (`read_against_other_paper`).
By field, the 4,973 rows that were read and kept (verdict confirmed or corrected) were changed by
the recheck in the reference (1,897 rows), the method (1,322), the immersion time
(1,239), the temperature (973), the concentration
(497), the medium (402), the structure (288), the alloy
(267), the pH (135) and the efficiency (129): rows with a line in
`excorr1_corrections.csv` whose `step` contains `recheck`, counted once per row and field (reference: `DOI`;
concentration: either concentration column; structure: `SMILES`; alloy: `Alloy`). These counts include fills.

Under the rule of the error table, 5,074 rows were compared with the paper: 2,961 agree,
1,897 differ in at least one field and 216 have no counterpart
(108 not found in the cited paper, 108 duplicates); 648
were not compared (not read, or left open) and 93 are outside the scope. By type, the rows
that differ differ in the method (1,234), temperature (437), concentration (247), structure (247), medium (235), exposure time (233), efficiency (121), pH (80), material (78); the citation was corrected in 684 compared rows. For ExCorr 1.0 every change of a filled
field by the recheck counts under this rule, also an efficiency changed by at most one point and every change
of the immersion time or of the medium, since the rows of ExCorr 1.0 were not assessed for inferred fields when
the recheck was made. The table rates the changes of the recheck only, not those of the later steps.

## CORDATA

**How the list was made.** The export of CORDATA (all metals, read on 27 October 2026; 4,991 rows) was merged
to measurements: rows that agree in every field but the efficiency (metal, reference, inhibitor and its
structure, alloy, concentration, method, temperature, pH, time, salt concentration, synergist and its
concentration) are replicates of one measurement, and their efficiencies were averaged. Each measurement was
matched to ExCorr 1.0. A measurement that ExCorr 1.0 already held was compared with that row, which had been
read against the paper itself, in the efficiency, the method, the temperature and the pH. The other measurements
were read against the paper they cite, where we could obtain it, and a new row was built from the values of the
paper; the reading recorded, field by field, where CORDATA's entry differs from the paper and why. Where
CORDATA held a value that the paper shows only in a figure, the value was read from the figure (flagged in the
dataset, column `value_from_figure`).

**`cordata_differences.csv`**, one row per field that differs, as recorded:

| column | meaning |
|---|---|
| `cordata_mid` | our identifier of the measurement (column `cordata_mid` of the dataset) |
| `cordata_metal`, `cordata_no` | the measurement in CORDATA: the metal table and the row number(s) of the export (replicates joined by `\|`) |
| `DOI` | the paper the measurement cites |
| `compared_with` | `paper` (the reading of the paper) or `ExCorr 1.0 row read against the paper` (a measurement that ExCorr 1.0 already held) |
| `field` | the field as the reading named it (for example `c_M` concentration in M, `t_h` time in h, `T` temperature, `salt_M` salt concentration of the medium, `synergist`, `electrolyte`, `inhibitor`, `SMILES`) |
| `field_type` | the type of the table of error types: efficiency, concentration, structure, temperature, exposure time, pH, method, medium, material, citation; `duplicate`; `medium (not recorded by CORDATA)` for the electrolyte, which CORDATA does not record |
| `value_cordata`, `value_paper` | the value in CORDATA and the value in the paper, as the reading wrote them (`not stated`: the paper gives none) |
| `explanation` | why, as the reading wrote it, often with the place in the paper |
| `measurement_added` | `yes` where a row of ExCorr 2.0 was built from the measurement's paper |
| `table_rule` | `counted`; or not counted: `paper states none`, `room temperature`, `field not recorded by CORDATA`, `no counterpart` (a duplicate), `not rated (...)` with the reason (a measurement that was not added, or a matched one that is rated through its ExCorr 1.0 row) |
| `locator` | where in the paper the value is |
| `excorr2_sample_ids` | the rows of ExCorr 2.0 built from or matched to the measurement |

**`cordata_entries.csv`**, one row per measurement:

| column | meaning |
|---|---|
| `cordata_mid`, `cordata_metal`, `cordata_no`, `DOI` | as above |
| `n_replicates` | the number of CORDATA rows merged into the measurement |
| `route` | `matched to an ExCorr 1.0 row`, `read against the paper`, `not read: no paper cited`, `not read: paper not available` |
| `excorr1_sample_id` | for a matched measurement, the row of ExCorr 1.0 |
| `reading_action`, `reading_result` | for a measurement read against the paper: whether a row was built from it (`add`), it was left out (`skip`, the note says why) or only compared (`compare`); and the result: `confirmed`, `mismatch`, `not_in_source`, `ambiguous` |
| `table_outcome`, `table_error_types` | the outcome under the rule of the error table and, for a measurement that differs, its types |
| `excorr2_sample_ids` | the rows of ExCorr 2.0 that point to the measurement |
| `locator`, `note` | the place in the paper and the note of the reading |

**Counts.** Of the 4,822 measurements, 1,334 correspond to
a row of ExCorr 1.0. 3,399 were read against their paper;
39 cite no paper and 50
are in papers we could not obtain (`route`). 3,190 rows of ExCorr 2.0 were built from the
measurements (the distinct values in `excorr2_sample_ids` of this table).

Under the rule of the error table, 4,480 measurements were compared: 2,619 agree,
1,852 differ in at least one field and 9 have no counterpart
(duplicates); 342 were not compared (neither matched nor added). By type, the
measurements that differ differ in the concentration (616), structure (467), method (402), exposure time (251), medium (245), temperature (233), efficiency (196), material (128), pH (64), citation (1). The matched measurements are rated in the efficiency, the method, the temperature and the pH only. For the
others the rule is applied to the field names of the reading as they stand; the same-parent rule for
structures and the method-kind rule are not applied to them, so structure and method differences of CORDATA
may be counted more strictly than those of the other two collections. A value that CORDATA gives for a
condition the paper does not state (for example 298 K or pH 7) is not a difference, and the electrolyte, which
CORDATA does not record, is not counted either. The field records of the reading name the concentration (716), structure (590), pH (576), method (436), temperature (422), exposure time (400) most often.

## Collection of Gong et al.

**How the list was made.** The entries of this collection were not corrected one by one. We resolved the papers
of the collection to identifiers, obtained the full texts we have access to (supplementary files were not read)
and extracted their values again: a scripted pipeline around a language model read each paper, and agents of
Claude models then checked the values and the structures table by table against the paper. Every entry of the
collection for a paper we read was then compared with the values read from that paper. Where an agent gave a
verdict on an entry, the verdict decides; otherwise the entry was compared by script with the checked value
whose efficiency it matched (concentration, temperature, method and structure), or classified by the reason
why that value was left out (column `rated_by`). The material of the paper was rated apart and is not part of
these lists. A second, lenient rating keeps as a difference only what is clearly one: a field stops counting if
the paper states no value for it, if our own value is inferred (for example a room temperature) and the entry
is within 5 K of it, if the method label is only of another granularity (the collection has four method
labels), if the medium lacks a minor component (a gas saturation, a co-solvent, a pH adjustment), if the
structure is the same compound in another salt form, charge state or stereo label, if the entry is a surface
coverage taken as the efficiency, or if the paper contradicts itself there. The table of error types uses the
lenient rating, and in addition does not count a field that the entry leaves empty and that we filled.

**`gong_differences.csv`**, one row per field of each entry that the agents' rating has as differing (before
the lenient rule; `table_rule` says what the rule does with it):

| column | meaning |
|---|---|
| `data_id` | the identifier of the entry in the collection (`Data_ID`) |
| `DOI` | the paper |
| `field` | efficiency, concentration, structure, compound name, temperature, exposure time, method, medium, material; or, for an entry without a counterpart, the reason: not found in the paper, not a measured value (predicted or quoted from another paper), not an inhibition of corrosion, duplicate |
| `value_collection` | the value in the collection (for a medium, its concentration and name; for a material, its name and grade; for an entry without a counterpart, its efficiency) |
| `value_paper` | the value of our reading the entry was compared with (temperature in °C, time in h, efficiency in %); empty for the material and for an entry without a counterpart |
| `table_rule` | `counted`; `fill (the entry leaves the field empty)`; or `left open:` with the reason of the lenient rule |
| `locator` | where in the paper our value is |
| `note` | the note of the rating (agents' verdicts; the script comparison writes none or a short one) |
| `rated_by` | `agent` or `script comparison` |
| `excorr2_sample_ids` | the rows of ExCorr 2.0 that the entry points to |

**`gong_entries.csv`**, one row per entry of the papers we read:

| column | meaning |
|---|---|
| `data_id`, `DOI`, `rated_by`, `excorr2_sample_ids` | as above |
| `outcome`, `fields` | the rating: `right`, `wrong` (with the fields), `out of scope` (not judged, for example a mixture or a coating), `unclear` (could not be decided), `no IE` (no efficiency), `unchecked` |
| `outcome_lenient`, `fields_lenient`, `lenient_dropped` | the lenient rating: `wrong` entries whose every difference the rule drops become `not verified`; the fields that still count, and those dropped with the reason |
| `table_outcome`, `table_error_types` | the outcome under the rule of the error table and, for an entry that differs or has no counterpart, its types |

**Counts.** For the 3,647 papers that were read, 34,662 entries of the collection
were compared with the reading. As rated, 8,537 entries agree with it and
23,392 differ from it in at least one respect (`outcome`): a field differs, most often
the structure (14,945) and the temperature (5,646, which includes a default of
25 °C where the reading found none stated), or the entry was not found in the paper (675),
is not a measured value (1,936), not an inhibition of corrosion
(955) or a duplicate (193) (`fields` of the entries
rated `wrong`). 2,073 are outside the scope and were not judged,
656 could not be decided, and 4
had no efficiency or were not checked. Of the ratings, 19,638 are verdicts of an agent
and 15,024 come from the script comparison (6,749
of the entries rated as differing).

Under the lenient rule 3,172 of the 23,392 entries are
left open (`outcome_lenient` = `not verified`), 4 agree because
their only difference was a field that the collection leaves empty, and
20,216 remain: 16,608 that differ in a field and
3,608 without a counterpart in the paper (`table_outcome`). So 28,757 entries were
compared, of which 8,541 agree; 3,832 were not compared (left open, undecided,
no efficiency or not checked) and 2,073 are outside the scope. By type, the entries that
differ differ in the structure (13,784), medium (1,413), temperature (1,331), method (846), efficiency (658), concentration (657), exposure time (642), material (178) (structure: the structure or the compound name); in 11,628 the structure is the only
difference. The pH is not rated, and the citation cannot differ (an entry is compared with the paper it cites).

`value_paper` is our reading as it stood when the entries were rated; the released rows of ExCorr 2.0
(`excorr2_sample_ids`) are the current state. Of the entries, 22,860 point to a released row; for all of them the efficiency of the reading is
the efficiency of the row.

## Counts that these files do not hold

Some numbers of the paper are about ExCorr 2.0 and not about the entries of the collections; they follow from
the dataset: the 999 values added from the papers of ExCorr 1.0 (`source_block` = `excorr_added`), the
2,651 CORDATA rows in the default filter, the 555 CORDATA values read
from figures (421 of them in the default filter), and the values of the mined papers that have
no entry in the collection of Gong et al. (29,092 of the 50,929 mined
values outside the pass over films and coatings: rows of `source_block` = `mined` whose `sample_id` does not
start with `K` and whose `mendeley_data_ids` is empty).

## Notes of the reading

The columns `note`, `explanation`, `locator` and `lenient_dropped` are the record of the reading as it was
written, by the agents and by the rules. They are kept as written, except that names of our working files and
labels of our tasks were taken out of about 190 notes. They use their own words for things: the
collection of Gong et al. is often called "Mendeley" there; the "miner" is the first, scripted reading of
the paper and the "brief" what the checking agent was given (the values of that reading and their automatic
match to the entries); "the protocol" is the written protocol of the reading (folder `protocols/`). The
"orchestrator" is the coordinating language-model agent that checked and merged the answers of the reading
agents; "audit" with a number or a date, and "audit finding", name internal review rounds of the dataset;
`v1_1` and `v1_2` are intermediate states of the rows of ExCorr 1.0 (after an earlier check, and after the
recheck).


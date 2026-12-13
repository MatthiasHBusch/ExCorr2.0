# How to read ExCorr 2.0

This guide explains what a row of ExCorr 2.0 is, where its values come from, which rows to use, and what each column
means. It describes the build of 2 December 2026 (62,858 rows, file hash starting `f51ccae9a5cf`).

## 1 What the dataset is

ExCorr 2.0 collects inhibition efficiencies of corrosion modulators from the literature: one row is one
efficiency of one compound on one metal in one medium under one set of conditions, measured by one method.

It is the second release of ExCorr (Winkler et al. 2025). For the update, three existing collections were used to
find papers: ExCorr 1, CORDATA (Galvão et al. 2022) and the collection of Gong, Zhang and Ma (2026). Their values
were then checked against the papers, or the papers were extracted again, by language models under written
protocols. A literature search added further sources.

Where an entry of these collections and our reading of the paper differ, the dataset holds the reading. This is not
a claim that the dataset is free of errors. The values were read by language models; a check by hand of a random
sample of 20 papers found no valid value that differs from its paper, which excludes frequent errors but not rare
ones (section 8); and a row whose paper was not available could not be checked at all.

## 2 Files

| file | rows x columns | content |
|---|---|---|
| `excorr_v2_0.parquet` | 62,858 x 89 | one row per value; the last column is `MILES` |
| `excorr_v2_0.csv.zip` | 62,858 x 88 | the same table as CSV, zipped; it lacks the column `material_json` |
| `molecules_v2_0.csv` | 4,557 x 13 | one row per structure (InChIKey) of the valid values, with its `isomeric_SMILES`, compound key and the number of valid values (`n_values`), of default-filter values (`n_default`; 4,451 structures have one) and of papers. Where several `isomeric_SMILES` share an InChIKey (section 5), the file shows one of them |
| `papers_v2_0.csv` | 2,878 x 12 | one row per DOI (2,877), and one row for the 621 rows without a DOI (its title says so; it has no year and no journal), with the number of rows, of valid values and of default-filter values |
| `repeated_values_pairs_v2_0.csv` | 41 x 6 | pairs of papers that print at least three values alike (section 7) |
| `materials_v2_0.csv` | 4,147 x 24 | material entries per paper, for all blocks; `reading` says which reading wrote the entry (`mined` for the mined blocks, 3,696 entries; `material_pass` for the papers of the ExCorr blocks, 451 entries), `blocks` the blocks of the paper's rows |
| `setup_v2_0.csv` | 5,539 x 15 | test setups per paper, in the same form (`mined` 4,904, `material_pass` 635 entries) |
| `material_pass_review_v2_0.csv` | 16 x 10 | rows of the ExCorr blocks whose material the material pass reads as another metal or alloy, or as unclear, and the row of a review article whose "material" is a quoted study (what the reading proposes is not applied) |
| `mined_values_not_included.csv` | 28,668 x 29 | values that were read in a paper but left out, with the reason |
| `stereo_v2_0.csv` | 23,435 x 7 | one row per row of the dataset whose structure has a stereo element: how far its configuration is known, and why (section 5b) |
| `stereo_entries_v2_0.csv` | 1,703 x 9 | one row per paper, structure and name that was read for its configuration, with the basis and the quoted evidence (section 5b) |
| `STATS_v2_0.md`, `BUILD_STAMP_v2_0.txt` | text | counts of the build, and the hashes of the inputs it was built from |
| lists of corrections | | in the folder `corrections/` of the repository: the entries of ExCorr 1, CORDATA and the Gong collection that differ from our reading of the paper |

The files are in the folder `data/` of the repository. The lists `retracted.csv` and `editorial_notices.csv` named in
section 6 are files of the build process; they are in the folder `build/recheck/` of the repository, with the code
that builds the dataset. The written protocols of the readings are in the folder `protocols/`.

### Columns of `mined_values_not_included.csv`

| column | meaning |
|---|---|
| `DOI`, `slug`, `run` | the paper (`slug`: the DOI with `/` written as `_`) and the batch of papers it was read in |
| `id`, `group`, `key` | the id of the value inside its paper, its group (one group per table: `T1`, `T2`, ...; `X` for values outside the tables; `A` for values that the second pass added) and the key of the value in the first pass (empty for a value that the second pass added and for the 30 values of the source read by script) |
| `where` | the place in the paper |
| `status`, `why` | `excluded`: outside the scope, either set aside by the first pass or added by the second pass only so that a verdict on an entry of the Gong collection can point to it (660 rows, empty `key`); `why` says which kind (not a single compound: mixture, polymer, plant extract, ...; not a measured value: predicted, quoted from the literature). `rejected`: the second pass took the value out, and `why` is its class (`duplicate`, `coating`, `literature`, `mixture`, `not_single_compound`, `other`, `not_an_IE`, `not_corrosion`, `predicted`, `not_in_paper`), in a few rows with a short reason after a colon |
| `miner_scope` | the scope note of the first pass, where it set one |
| `miner_level` | the result of the checks of the first pass: `fine` (no finding), `gap` (only fields that the paper states and the value leaves empty), `check` (another finding); `script` for 30 values of a source that was read by script; empty for a value that the second pass added |
| `opus_reason` | the reason given by the agent of the second pass |
| `changed`, `structure_changed` | the fields that the second pass changed before the value was left out, and whether the change gave another structure |
| `compound_name`, `smiles`, `conc_value`, `conc_unit`, `temperature_C`, `duration_h`, `pH`, `method`, `electrolyte`, `substrate`, `ie_percent`, `other_condition` | the value as it was read |
| `inferred` | the fields listed as inferred |
| `paper_inconsistent` | a contradiction in the paper that the agent noted |
| `material` | the number of the paper's material entry (`material` in `materials_v2_0.csv`) that the value belongs to; 28 values name a number without an entry in that table |

### Working names in the notes

The free-text notes of the dataset (`changes`, `paper_inconsistent`, `inferred_reason`, `other_condition`, the notes
of the tables of materials and setups, `opus_reason`, and the notes of the lists in `corrections/`) are records of
the readings and use the working names of the project. The *miner* is the first, scripted pass over a mined paper,
and *Opus* or the *Opus stage* is the second pass by agents. The *orchestrator* or *coordinator* is the
coordinating language-model agent that checked and merged the answers of the reading agents; a note marked with it
is its remark. *Audit* with a number or a date, and *audit finding*, name internal review rounds of the dataset.
*Mendeley* is the collection of Gong et al. A *brief* is the list of values that a script prepared for an agent.
`v1_1` and `v1_2` are intermediate states of the rows of ExCorr 1, and `m01` to `m19`, `n01` to `n03x` and `b1-5`
are runs (batches of papers).

## 3 The five blocks (`source_block`)

| block | rows | valid values | in the default filter | where the rows come from |
|---|---|---|---|---|
| `excorr_v1` | 5,815 | 4,222 | 4,203 | the rows of ExCorr 1, read against their source where it was available |
| `excorr_added` | 999 | 982 | 982 | values added in that reading: where a row of ExCorr 1 held the value of another method than the one it names, the paper's value for the named method |
| `cordata` | 3,190 | 2,906 | 2,651 | measurements of CORDATA that ExCorr 1 did not hold, read against their paper |
| `mined` | 51,964 | 49,723 | 48,319 | values of the papers of the Gong collection, extracted again from the papers, and 1,035 values of a pass over films, coatings and vapour-phase tests (ids `K...`) |
| `mined_search` | 890 | 890 | 885 | values of 26 sources from a literature search; two of them are screening datasets read by script |

The blocks were treated differently, and a user should know this:

- **ExCorr 1 and CORDATA** were checked row by row. An agent (a language model) compared the row with the paper
  field by field and confirmed it, corrected it, marked it as a duplicate, or marked it as not found in the source.
  If a source held a value that the paper shows only in a figure, the agent read it from the figure; where the paper
  prints no efficiency, the agent computed it from the printed rates or currents (flag `ie_computed`).
- **The papers of the Gong collection** were not corrected entry by entry. The papers were extracted again: a
  scripted pipeline around a language model transcribed the tables, and agents then checked the values and
  structures table by table against the paper. The entries of the collection were only compared with the result.
  In these blocks a value is taken if the paper prints it as a number; values read off a plot, bounds ("above
  90 %"), values measured with a second additive, and efficiencies the paper does not print are not taken. The
  exception are the 107 values of the Delft screening dataset, which are computed from its polarisation resistances
  (flag `ie_computed`).

## 4 Which rows to use

Two columns select rows.

- **`value_ok`** marks a valid value of any kind: a usable verdict (not `untested`, not a duplicate, found in the
  source), an efficiency in percent, a structure that can be parsed, a paper that is not retracted, no polymer
  without a defined chain length, and not taken out by the final corrections (flags `out_*`). 58,723 rows.
- **`default_filter`** marks the rows for the classical question: `value_ok`, one compound dissolved in the test
  medium (`application == "in_solution"`), a bare metal (`substrate_kind == "bare_metal"`), and no second additive.
  This is the scope that every block shares. 57,040 rows.

Valid values outside the default filter are a different kind of measurement and have their own selection:

| what | rows (valid) | how to select |
|---|---|---|
| a film or pretreatment formed beforehand, tested without the compound in the solution | 827 | `application == "pre_formed_film"` |
| vapour-phase tests | 173 | `application == "vapour_phase"` |
| the compound in concrete, mortar or a paste | 98 | `application == "in_matrix"` |
| the compound as an additive in a coating | 62 | `application == "in_coating"` |
| in solution, but on a coated specimen, a specimen in concrete, a galvanic couple or a non-metal | 275 | `application == "in_solution"` and `substrate_kind != "bare_metal"` |
| in solution on bare metal, measured together with a second additive | 248 | flag `second_additive` |

For these rows the conditions (`Temperatue_Celsius`, `duration_h`, `pH`, medium) are those of the test, not of the
treatment, and the concentration columns are empty: how much of the compound was applied, and how, is in
`application_dose`.

Rows outside `value_ok` stay in the table so that nothing disappears silently: untested rows (563), duplicates, rows
not found in their source, rows excluded in the recheck, rows without a structure (1,417 mined rows), 684 rows of
ExCorr 1 that hold an ordinal score instead of an efficiency (`ie_quantity`), retracted papers, undefined polymers
and the rows taken out by the final corrections.

The default filter says that a value is usable for the classical question, not that it suits every purpose.
Depending on the question, filter further:

- **Repeated values.** 273 rows of the default filter repeat values that an earlier paper prints (flag
  `repeats_other_paper`, section 7). Leave them out of anything that treats papers as independent sources; the
  experiments of the paper do.
- **Computed efficiencies.** `ie_computed` marks 159 rows of the default filter whose efficiency no source prints.
- **Negative efficiencies** (accelerators; 1,372 rows of the default filter below zero, 485 of them below -100 %,
  down to -4,834 %) are kept as measured. Whether to clip them depends on the use.
- **Configuration.** `isomeric_SMILES` carries configurations that were assumed and not read in the paper; the flags
  `stereo_*` say where (section 5b).
- `scope_flags` (section 6) marks further cases such as values from figures, drug products or an expression of
  concern on the paper.

## 5 Columns

Printed values keep the column names of ExCorr 1, including the old spelling `Temperatue_Celsius`.

### Identity and provenance of a row

| column | meaning |
|---|---|
| `sample_id` | identifier. ExCorr 1 ids as before (`0019-00`), added values `0019-A001`, CORDATA `CD01234`, mined rows `M<paper>-<value>`, literature search `N<paper>-<value>`, the pass over films and coatings `K<paper>-<value>` |
| `source_block` | see section 3 |
| `verdict` | `confirmed`, `corrected`, `added_from_source`, `mined_checked` (usable); `untested` (paper not available); `duplicate`, `not_in_source`, `excluded_recheck`, `suspicious` (not for use) |
| `check_level` | ExCorr 1 block: 3 means read against the source in the recheck; 1 and 2 are rows that only the earlier, lighter checks touched |
| `value_ok`, `default_filter` | see section 4 |
| `duplicate_of` | for a duplicate, the `sample_id` it repeats (within a paper, or the same paper in two blocks) |
| `repeats_values_of` | the DOI of an earlier paper that prints the same values (section 7); empty otherwise |
| `DOI`, `References`, `ref_authors`, `Year`, `Journal` | the source. 621 rows of 59 sources have no DOI and are identified by `References`; 119 rows of ExCorr 1 hold a URL instead of a DOI. Journal names are written one way per journal |
| `source_ref` | the result file and value id the row was built from (internal) |
| `locator` | where the value stands in its source: table, row and column, or the sentence. Empty for rows that were not read |
| `value_status` | mined blocks: what the second pass did with the first transcription (`accepted`, `corrected`, `added`, `included`). ExCorr 1 block: the verdict of the recheck |
| `changes` | the fields that were changed, with old and new value and the place in the paper |
| `mined_run` | mined blocks: the run that produced the row (internal) |
| `cordata_mid`, `mendeley_data_ids` | the entries of CORDATA and of the Gong collection that point to this value |

### Compound

| column | meaning |
|---|---|
| `IUPAC` | the compound name as the source gives it (not always a systematic name) |
| `CAS` | ExCorr 1 block only |
| `SMILES` | the structure as tested and as recorded. Salts are written with their counter-ions and, where the paper names the hydrate it dosed, with the hydrate water. It does not carry the configurations that the stereochemistry step added (section 5b) |
| `isomeric_SMILES` | the canonical SMILES of RDKit, derived from `SMILES`, with the configuration that is known or assumed written in (section 5b). |
| `inchikey` | the standard InChIKey of `isomeric_SMILES` |
| `MW`, `net_charge` | derived from `SMILES` with RDKit; `MW` is the molar mass of the whole formula |
| `compound_key` | the identity of a compound; use it to count compounds and to group rows by compound. It does not tell stereoisomers apart. See below |
| `active_metal` | the metals of the compound other than the alkali metals, element symbols joined by ";"; empty for an organic compound or an alkali or ammonium salt |
| `inchikey_skeleton` | first block of the InChIKey of the largest fragment. It puts salts of different cations under one key (cerium, zinc and sodium nitrate are one "compound") and does not tell stereoisomers apart; kept for comparison, not for counting |
| `inhibitor_class` | `organic` or `inorganic` (no carbon, or only cyanide or carbonate carbon) |
| `compound_index` | ExCorr 1 block: the compound number of ExCorr 1 |

How `compound_key` is made: the bonds between a metal and N, O, S, P, Se or a halogen are broken, so that a salt or a
complex written as one molecule gives the same pieces as when written as ions. The pieces that count are those of four
or more heavy atoms that are not a common inorganic counter-ion (nitrate, sulfate, perchlorate, phosphate, carbonate,
sulfite, BF4, PF6); the key is their first InChIKey blocks, sorted and joined by ".". If no piece counts (a metal
halide, a metal nitrate, a bare ion), the largest piece that is not a lone metal ion or a lone oxygen decides. Then
follow "+" and `active_metal` where that is not empty. So:

- cerium chloride written as `Cl[Ce](Cl)Cl` and as `[Ce+3].[Cl-].[Cl-].[Cl-]` is one compound;
- cerium nitrate and zinc nitrate are two compounds; sodium, potassium and ammonium nitrate share the key of nitrate
  (alkali and ammonium ions are counted as spectators); a hydrochloride keeps the key of its base;
- an organic salt keeps both its ions (a pyridinium dodecylbenzenesulfonate is not sodium dodecylbenzenesulfonate;
  ionic liquids with one anion and different cations are different compounds);
- calcium, magnesium, strontium and barium salts keep their metal (they are not alkali metals);
- a metal inside an oxoanion (chromate, molybdate, tungstate, vanadate, permanganate) is not disconnected: the key is
  that of the anion, and the metal is in `active_metal` ("Cr" for sodium chromate, "Cr;Zn" for zinc chromate);
- a metal complex keeps its metal and every ligand, also where the paper's structure is written as `ligand.Cl[M]Cl`
  (Co-cyclam with acetylacetonate and with a dithiocarbamate are two compounds);
- a bare metal ion without a counter-ion (`[Ce+3]`) gets the key of the ion plus the metal;
- metalloids (B, Si, Ge, As, Sb, Te) are not metals here; metal-carbon bonds (organotin) are not broken.

Not told apart: the oxidation state of a metal (cerium(III) and ammonium cerium(IV) nitrate, FeCl2 and FeCl3), and
drawings that InChI does not unify (zinc acetylacetonate as enolate or as carbanion, some tautomers).

**Counting structures.** The default filter holds 4,221 compounds (`compound_key`), 4,451 InChIKeys (`inchikey`),
4,469 structures when the configuration marks are removed from `isomeric_SMILES` (RDKit canonical SMILES), and 4,510
distinct `isomeric_SMILES` (stereoisomers apart). The InChIKey keeps stereoisomers apart as far as InChI encodes them
but unifies tautomers and other drawings that give different SMILES: 55 InChIKeys of the default filter hold more
than one `isomeric_SMILES`, none of them differing in configuration only.

A net charge means that the paper names an ion without its counter-ion (flag `charged_smiles`).

### Material

| column | meaning |
|---|---|
| `BaseMaterial` | base metal, the element of most mass (Fe, Al, Cu, Mg, Zn, Ni, Sn, Ti, Pb, Ag, Co, In, Mo, V, Mn, Li). This is the class of a material. Brass and bronze are Cu; a zinc or zinc-aluminium layer on steel is Zn, a 55 % Al-Zn layer is Al, where the layer counts (flag `layer_on_steel`). `other` only for substrates that are not a metal (glass, pyrite, a carbide hardmetal) or whose metal the row does not tell (Ni-Co deposits of unknown ratio, "metal not stated") |
| `Alloy` | the alloy designation |
| `substrate_as_reported` | the substrate in the words of the source |
| `alloy_family` | a coarse family derived by rule (mild steel, carbon steel, pipeline / OCTG steel, reinforcing steel, stainless steel, cast iron, iron, Fe-base metallic glass, copper, brass, bronze, copper-nickel, Al 2xxx, Mg AZ31, Mg alloy (other), ...). The steel families follow the words of the paper ("mild" or "carbon") unless a grade is named; for grouping only. |
| `material_designation`, `material_temper`, `material_form`, `material_composition`, `material_processing`, `material_heat_treatment` | the material entry of the paper, in one form for all blocks (mined blocks: the second, checking pass; ExCorr, added and CORDATA rows: the material pass of 2026-11-25). `material_composition` is only what the paper prints for its own specimens, "El value, ... (unit, basis)" with basis `measured` or `stated`; values as printed (`<0.03`, `0.14-0.22`, `-`, `null` for a garbled print); a unit `%` means the paper does not say wt% or at%. Never from a grade name. Contents stated only in the substrate's wording ("Cu37Zn", "13Cr-5Ni-2Mo") are not written here |
| `surface_abrasion`, `surface_polish`, `surface_cleaning` | surface preparation, same sources |
| `surface_finish_excorr`, `surface_treatment_excorr` | ExCorr 1 block: the fields of ExCorr 1 |
| `material_json` | parquet only: the full material entry |

### How the compound meets the metal

| column | meaning |
|---|---|
| `application` | `in_solution` (the compound is in the test medium), `pre_formed_film` (a film or pretreatment formed beforehand and tested without the compound in the solution), `in_coating` (an additive in a coating or paint), `in_matrix` (admixed to concrete, mortar or a paste), `vapour_phase` |
| `substrate_kind` | `bare_metal`, `coated_metal`, `embedded` (in concrete), `non_metal` (glass, pyrite), `galvanic_couple` |
| `coating` | the film, coating, matrix or metallic layer in the paper's words |
| `application_dose` | for everything but `in_solution`: how much of the compound was applied and how (bath concentration and time, loading of a coating, admixture) |

Galvanised steel and tinplate count as the metal of the layer where the test is on the intact layer
(`substrate_kind == "bare_metal"`); where the steel is exposed, or the paper does not let one tell, they are
`coated_metal`. Every such row carries the flag `layer_on_steel`, and `coating` says which case it is.

A value of the kinds other than `in_solution` was taken only where one compound is varied and the reference differs
from the test in that compound alone: a coating with the compound measured against bare metal is not in the dataset,
nor is a study of a coating as a whole.

### Medium and conditions

| column | meaning |
|---|---|
| `AggressiveComponent` | the electrolyte as printed, with its concentration ("1 M HCl") |
| `medium_family`, `medium_conc_M`, `medium_conc_basis`, `medium_mixed` | derived by rule: the first known component, its molarity (printed, from normality, or from weight percent with an approximate density) and whether a second component is named |
| `pH` | only where the paper prints it for the test solution. In the ExCorr blocks the material pass cleared nominal acid pH values (336 rows) and pH values not printed for the test solution, and filled printed ones; a pH printed as "~2" is kept and listed in `inferred_fields`. Rows the pass left to a person are unchanged |
| `Temperatue_Celsius` | test temperature. "Room temperature" without a number is stored as 23.3 and listed in `inferred_fields` (all blocks; in the ExCorr blocks since the material pass); a number printed with it ("room temperature (22 C)") is that number. A temperature printed only for another test of the paper is kept and listed in `inferred_fields`; where the paper prints none anywhere the field is empty |
| `duration_h` | immersion time before or during the measurement, including a stated pre-immersion. In the ExCorr blocks the material pass replaced times of another test (a weight-loss time in an impedance row) by the printed one or cleared them; a time the paper ties to this test ("same conditions as", a sequence of runs) is kept and listed in `inferred_fields` |
| `other_condition` | further conditions in words; for ExCorr 1 its field `ExperimentalDetails`. The material pass appended a co-solvent or a further medium component as the reader wrote it ("co-solvent: ethanol 1 % v/v"); this does not set the flag `second_additive` |
| `aeration`, `stirring`, `reference_electrode`, `electrolyte_volume_mL`, `exposed_area_cm2` | the test setup, where the paper states it for the method of the row (mined blocks: the one setup entry naming the method; ExCorr blocks: the entry the material pass links to the row); `electrolyte_volume_mL` can be the size of the cell where the paper prints only that (five such entries found by the audits were cleared) |

### Concentration of the compound

| column | meaning |
|---|---|
| `conc_value`, `conc_unit` | mined blocks: the concentration as printed |
| `Operating_Concentration_mM`, `Operating_Concentration_ppm` | ExCorr 1 and CORDATA blocks: the concentration as these sources give it |
| `conc_mM`, `conc_ppm` | derived for every row, in both units, through the molar mass of the whole formula; ppm means mg per litre |
| `conc_basis` | what was printed: `molar`, `mass`, `percent_wv`, `percent_w_density1` or `percent_unstated_density1` (weight percent, or a bare %, converted with density 1), `no_value`, `unit_not_convertible` |

All concentration columns mean the concentration in the test medium and are empty for rows that are not
`in_solution`.

### Method and efficiency

| column | meaning |
|---|---|
| `Method` | one vocabulary in all blocks: weight loss, potentiodynamic polarization, impedance, linear polarization resistance, H2 evolution, electrochemical frequency modulation, galvanostatic polarization, electrochemical noise, thermometric, other. The ExCorr blocks also hold cyclic polarization (25 rows), optical inspection (the ordinal scores) and atomic adsorption spectroscopy (2 rows). ExCorr's "gravimetry" is written as weight loss and its "polarization resistance" as linear polarization resistance. Empty in 28 rows (the paper does not say) |
| `IE` | the inhibition efficiency in percent as reported. Negative values mean that the compound accelerated corrosion |
| `ie_quantity` | `percent_efficiency_as_reported`, or `ordinal_score_0_10_x10` for 684 rows of ExCorr 1 that hold a score (not valid values) |
| `reference_value`, `inhibited_value` | ExCorr and CORDATA blocks: the measured quantity without and with the compound, where the source holds it. For impedance rows the material pass added the printed blank ("Rct 22.4 ohm cm2", 1,348 rows) where the column was empty and no doubt of the reading concerns the blank |

The efficiency is a derived quantity. It depends on the method and on the blank, and papers compute it from different
measured quantities (corrosion rate, corrosion current, charge-transfer or polarisation resistance, hydrogen volume).
Which quantity a paper used is not recorded. Several methods of one paper often give several efficiencies for one
compound at one concentration; these are not independent measurements.

### Marks of uncertainty

| column | meaning |
|---|---|
| `paper_inconsistent` | the paper contradicts itself on this value; the text says how. The printed number the value comes from is kept; where several places agree against one number that looks like a slip, the agreeing number is taken |
| `inferred_fields`, `inferred_reason` | fields that the paper does not print for this value but that follow from it (room temperature, a condition stated for another test of the paper) |
| `inferred_assessed` | `yes`: the row was assessed for printed against implied conditions. All mined and CORDATA rows, and since the material pass every row of ExCorr 1 and of the added values that the pass read; `no` for 849 rows of ExCorr 1 it did not read (839 of them no valid value: no paper, duplicates, not in the source) |
| `value_from_figure` | `yes` where the value was located in a figure and not in a table. In the mined blocks this is a number printed in a figure (values read off a plot were not taken); in the ExCorr 1 and CORDATA blocks it can be a value read off a plot |
| `method_label_risk` | ExCorr 1 block: the method label of this row is known to be unreliable and was not read |
| `suspicions` | ExCorr 1 block: remarks of the recheck |
| `p_value_ok`, `p_identity_ok` | ExCorr 1 block: rough confidence scores for the value and for the structure, set by rule from the verdict. They are not calibrated |

## 5a The column `MILES`

`MILES` holds the row in the MILES notation, format 0.1A, as the authors' package `milescoder` 0.1.3 writes it
(`MILESCoder.encode`), with four stated differences: the full SMILES (the package cuts it at 50 characters and drops
backslashes and `%`); plain decimals instead of scientific notation; a content of 1 written `1.0`; a compound without
a molarity written with empty brackets `[]` (the package writes `[0]`, which reads as 0 mol/L). The build writes it
from the final values of the row, after every correction; it is never edited by hand.

- **Which rows.** Every row of the default filter whose `BaseMaterial` is a metal element: 57,037 of 57,040. All
  other rows have an empty string. The other valid values (films, coatings, matrices, vapour-phase tests, coated
  specimens, couples, mixtures with a second additive) get none on purpose: the notation has no field for these, and
  the string would describe another test (the medium alone with the efficiency for a film, the compound alone with
  the efficiency of a mixture).
- **Compound.** The compound is written as its `isomeric_SMILES`, with the configuration (section 5b).
- **Composition.** A printed composition (`material_composition`) is converted to atomic percent with the base metal
  as balance (wt%, unstated % and ppm converted; ranges at their midpoint; bounds such as `<0.03`, nil and `-` left
  out). Nothing is written from a grade name.
- **What it does not hold.** The notation has no field for the measuring method, nor for which compound is the
  inhibitor: the medium is written first, the inhibitor after it. Medium names longer than 50 characters are cut,
  and the package's cleaning runs the numbers of a mixed medium together; 7 strings keep Cyrillic letters in the
  material designation. The single pH slot is read by the package as the final pH, while ours is mostly the pH of the
  test solution at the start.
- **Reading it back.** The package's own decoder reads back 48 % of the strings completely. The failures are the
  package's: it splits the string at every `/`, also inside a quoted SMILES (12,853 strings carry a double-bond
  configuration written with `/`) or a reference electrode such as `Ag/AgCl`, and it skips compounds without a
  molarity. With the `/` inside quotes masked before decoding, 73 % come back completely.

Rows with a string, and the share of them that carry a field (ID = material designation, EC = composition, ET =
temperature, IM = immersion time, RE = reference electrode, SE = exposed area):

| block | rows | with a string | ID | EC | medium SMILES | medium molarity | compound molarity | ET | IM | RE | SE |
|---|---|---|---|---|---|---|---|---|---|---|---|
| all | 62,858 | 57,037 | 34.1 % | 75.3 % | 85.5 % | 73.7 % | 99.0 % | 89.4 % | 72.9 % | 57.8 % | 48.6 % |
| excorr_v1 | 5,815 | 4,203 | 41.2 % | 70.0 % | 85.2 % | 49.1 % | 98.6 % | 83.5 % | 75.2 % | 44.8 % | 34.8 % |
| excorr_added | 999 | 982 | 22.8 % | 91.6 % | 100.0 % | 99.7 % | 100.0 % | 99.7 % | 89.3 % | 97.6 % | 76.3 % |
| cordata | 3,190 | 2,651 | 43.1 % | 67.1 % | 88.5 % | 71.9 % | 100.0 % | 88.6 % | 87.4 % | 43.3 % | 43.7 % |
| mined | 51,964 | 48,316 | 32.3 % | 76.0 % | 84.9 % | 76.1 % | 99.1 % | 90.2 % | 71.4 % | 58.9 % | 49.5 % |
| mined_search | 890 | 885 | 83.4 % | 71.1 % | 94.6 % | 41.5 % | 95.1 % | 68.2 % | 84.1 % | 58.9 % | 49.9 % |

## 5b Stereochemistry

`isomeric_SMILES` carries the configuration of the compound as far as it is known or assumed; there is no separate
stereo column. `SMILES` stays the structure as recorded and does not carry the configurations that were added.
`inchikey` is the key of `isomeric_SMILES`; `compound_key` and `inchikey_skeleton` do not tell stereoisomers apart.

**Which stereo elements count.** Tetrahedral centres (as the InChI algorithm lists them) and double bonds with two
arrangements (C=C, C=N, N=N; not those inside a ring, not C=N-H, and not a C=N whose carbon carries N-H, O-H or S-H,
as in most amidines and guanidines). Axial chirality and the arrangement of ligands around a metal are not covered.

**How far the configuration is known.** Every row whose structure has a stereo element is listed in
`stereo_v2_0.csv` with a status; the scope flags carry the same information in the main table. Elements that stay
open (a mixture, not stated, unclear) are left open in `isomeric_SMILES`, which keeps what is known of the rest.

| status in `stereo_v2_0.csv` | flag in `scope_flags` | rows | valid | default filter |
|---|---|---|---|---|
| not listed: no stereo element | none | 38,064 | 36,097 | 34,655 |
| not listed: no structure | `no_structure` | 1,359 | 0 | 0 |
| `specified`: every element assigned from the structure of the source, from the name of the row, or from the paper (a name with descriptors, a drawing, a statement, a supplier line, the name of a single stereoisomer) | none | 8,501 | 8,196 | 8,073 |
| `assumed`: every element assigned, at least one by an assumption | `stereo_assumed` | 7,974 | 7,820 | 7,737 |
| `mixture`: the paper or the name states a racemate or a mixture of isomers (also the anomers of a reducing sugar) | `stereo_mixture` | 770 | 756 | 741 |
| `assumed_mixture`: no statement, but taken as a mixture of the stereoisomers (see below) | `stereo_presumed_mixture` | 2,176 | 2,095 | 2,095 |
| `not_stated`: the paper was read and gives no configuration for an open element, and none was assumed | `stereo_not_stated` | 3,724 | 3,524 | 3,504 |
| `unclear`: the paper contradicts itself, a drawing with several wedged centres was not turned into a structure, or there is no paper to read | `stereo_unclear` | 290 | 235 | 235 |

The flags can stand together, so they count more rows than the statuses. `stereo_assumed` marks every row with an
element set by an assumption (8,695 rows, 8,419 in the default filter): it stands alone where the structure is fully
assigned, and next to the flag of the open part otherwise (721 rows, 682 in the default filter). Where the centres
are a presumed mixture and a double bond of the same structure is not stated, `stereo_presumed_mixture` stands next
to `stereo_not_stated` (243 rows, all in the default filter). The rows keep `value_ok` and `default_filter`.
The flag `no_structure` (section 6) stands on 1,417 rows: the 1,359 of the table and 58 rows that
`stereo_v2_0.csv` lists as `not_stated`; none of them is a valid value.

**Assumptions** (`configuration_assumed == "yes"`, the basis in `stereo_basis`): E for the CH=N of imines, hydrazones
and azines and for azo bonds; the larger substituents trans at other double bonds (cis in a fatty chain); the natural
form of an amino acid, a sugar or a named natural product; the configuration the compound has elsewhere in the
dataset. A compound made without a chiral reagent from achiral or racemic starting materials, or sold as the
racemate where no form is named, is taken as a mixture of the stereoisomers (with one new centre, the racemate). These
are conventions, not readings of the paper: where the configuration matters, leave out or treat apart the rows with
`stereo_assumed` and `stereo_presumed_mixture`.

**The two side tables.**

- `stereo_v2_0.csv` (one row per row of the dataset with a stereo element): `sample_id`, `stereo_status`,
  `configuration_assumed`, `stereo_basis` (the basis of an added configuration or of a mixture), `stereo_entry` (the
  entry of `stereo_entries_v2_0.csv` the row belongs to; empty for 5,902 rows, all with status `specified`),
  `isomeric_SMILES`, and `SMILES_as_recorded`, the structure before this step.
  `isomeric_SMILES` differs from it in 11,633 rows.
- `stereo_entries_v2_0.csv` (one row per paper, structure and name; 1,703 entries, from 777 papers with a DOI and 33 entries without one):
  `SMILES_as_recorded`, `name`, `rows`, `isomeric_SMILES`, `stereo_status`, `stereo_basis` and `stereo_evidence`,
  the place in the paper and the quoted words the decision rests on.

The configurations were read from the papers by language models, as the values were (they chose the structure from
a list of stereoisomers or had a name turned into a structure), and the assumptions were set by rule. In
`stereo_evidence` the words `TOOL name` (37 entries) mean that the configuration was taken from a name (the paper's
name, or the standard name of a single stereoisomer) that OPSIN or PubChem turned into a structure;
`protocols/stereochemistry_rules.md` describes the step.

**Limits.** The standard InChIKey does not encode every configuration that `isomeric_SMILES` holds. In 410 rows of
the default filter (56 structures) a C=N configuration is not in the key, for example in Schiff bases on a
heteroaromatic cation or in hydrazones next to a ring N-H, where InChI moves a hydrogen or a charge: the E and the Z form of such a structure get the same
InChIKey. In this build no InChIKey holds two such forms, but `inchikey` and
`molecules_v2_0.csv` (one row per InChIKey) do not carry these configurations; use `isomeric_SMILES` where they
matter.

## 6 Scope flags (`scope_flags`)

A row can carry several flags, separated by semicolons. A flag does not change a value; it marks a case that a user
may want to treat separately. Counts refer to the default filter unless said otherwise.

| flag | rows | meaning |
|---|---|---|
| `paper_inconsistent` | 7,663 | see the column of that name |
| `negative_ie` | 1,372 | efficiency below zero |
| `value_from_figure` | 924 | see the column of that name |
| `method_other` | 455 | mined blocks: the efficiency does not come from one of the standard methods (SVET, solution analysis, limiting current, ...) |
| `no_concentration` | 390 | no concentration printed |
| `drug_product` | 313 | the name or the conditions mention an expired drug, tablet, syrup, capsule or ampoule; the row holds the active compound |
| `repeats_other_paper` | 273 | the value stands in an earlier paper as well (section 7) |
| `charged_smiles` | 260 | an ion without its counter-ion |
| `conc_unit_not_convertible` | 161 | a unit without a conversion (vol%, mL/L, normality, per weight of cement) |
| `ie_computed` | 159 | no source prints this efficiency: the recheck of ExCorr 1 computed it from printed rates, currents or resistances (named in the locator or in `changes`), or it is one of the 107 Delft values computed from polarisation resistances |
| `layer_on_steel` | 128 | galvanised steel, another zinc or zinc-aluminium layer on steel, or tinplate (section 5) |
| `polymer_name` | 55 | the name reads like a polymer (poly..., chitosan, cellulose, ...); name-based, also coordination polymers and ethoxylates |
| `expression_of_concern` | 28 | the publisher has issued an expression of concern on the paper (`editorial_notices.csv`); the rows stay valid |
| `stereo_assumed` | 8,419 | a configuration in `isomeric_SMILES` is assumed, not read (section 5b) |
| `stereo_not_stated` | 3,504 | the paper gives no configuration for an open stereo element (section 5b) |
| `stereo_presumed_mixture` | 2,338 | taken as a mixture of stereoisomers without a statement in the paper (section 5b) |
| `stereo_mixture` | 741 | the paper or the name states a racemate or a mixture of isomers (section 5b) |
| `stereo_unclear` | 235 | the configuration is not settled (section 5b) |
| `second_additive` | 248 valid, none in the default filter | measured together with a second additive ("with synergist ..." in `other_condition`; rows from CORDATA) |
| `steel_in_concrete` | 108 valid, none in the default filter | steel embedded in concrete or mortar |
| `method_label_risk` | 121 rows, none valid | see the column of that name |
| `retraction_noted` | 70 rows, not valid | the paper is retracted or withdrawn (`retracted.csv`) |
| `polymer_undefined` | 225 rows, not valid | a polymer or mixture without a defined chain length |
| `no_structure` | 1,417 rows, not valid | the paper gives no structure that can be drawn |
| `out_theta`, `out_method`, `out_blank`, `out_isomer`, `out_single` | 298, 426, 42, 87 and 1 rows, not valid | taken out by the final corrections: the value is a surface coverage; the efficiency comes from a quantity that does not follow the corrosion rate; the blank differs from the test in more than the compound; tolyltriazole whose isomer the paper does not state for the tested material; a single row |

## 7 Conventions

- **Temperature.** As printed; whole kelvin to whole degrees Celsius. No temperature printed: empty.
- **pH.** Only a number printed for the test solution. A pH printed for the blank alone is not entered.
- **Duration.** A range ("after 3 to 4 h") is not one duration: empty, with the range in `other_condition`.
- **Electrolyte.** One medium per value. A co-solvent belongs to it if its share in the test solution is printed.
- **Structures.** The drawn structure or the systematic name of the paper decides, with the printed formula or
  molar mass as a check. A few structures were completed from a name or a cited synthesis, and those of the two
  screening sources read by script come from the dataset or from PubChem; the row says so. The configuration follows
  the rules of section 5b.
- **Inferred values** are listed in `inferred_fields`. The 107 efficiencies of the Delft screening dataset were
  computed from its polarisation resistances and are listed there as well.
- **Blanks.** An efficiency counts only if its blank matches the test in every condition except the compound.
- **Coverages.** A surface coverage (theta) is not an efficiency. It stays only where the paper itself presents that
  number as an inhibition efficiency: in a column header or caption, in a sentence that names that table's values the
  efficiency, or in a sentence that prints the number as an efficiency.
- **Efficiencies from other quantities than a corrosion rate** stay if the measured quantity is roughly proportional
  to the corrosion; surface coverages (theta) are not efficiencies.
- **Duplicates within the dataset.** A measurement printed in two tables of one paper is kept once. A paper held by
  two blocks keeps its rows once (the others are `duplicate`). A value that a paper quotes from another paper is not
  taken, so a quoting paper does not count as a source of a compound.
- **The same values in two papers.** A duplicate publication, or a table taken over without saying so, is found by
  rule: two papers share at least three values with the same compound (`compound_key`), base metal, medium family
  and concentration (to 0.01 in log10 mM), with efficiencies between 0 and 99.9 that agree at the precision of the
  coarser of the two values (a whole number counts as printed to the unit, nothing finer than 0.1 is compared; a
  value that agrees only after rounding counts when the method agrees too), and the two rows of each shared value do
  not contradict each other in temperature (more than 3 K apart) or strength of the medium (more than 5 % apart).
  The rows of the later paper are flagged; `repeats_values_of` names the earlier paper. The earlier paper is the one
  published first: the year, in the same year the publication date, else the year and month of an Elsevier PII DOI;
  where nothing decides (6 pairs), the DOI that sorts first, and the pair file says "undecided". Pairs read in the
  papers are fixed in a list of decisions (5 pairs: the order, and in one pair rows whose concentration is printed on
  another basis; a decided pair counts with fewer than three shared values). Inside a pair, values of 0 or below and
  of 99.9 or above that match are marked as well (22 rows). 41 pairs of papers, 309 rows (273 in the default
  filter). In every pair whose authors are known the two papers share authors. The pairs were found by rule and not read in the papers.

## 8 What to keep in mind

- The values were read by language models. In a check by hand, all rows of 20 randomly drawn papers (603 rows, 598
  of them valid values) were compared field by field with their sources: no field of a valid value differed from
  what the paper prints. With no error in 20 papers, at most 14 % of the papers hold an error (one-sided 95 %
  bound); rare errors cannot be excluded, and the completeness of the values of a paper was not assessed. What the
  check found were sources that can be read in more than one way, and rows that are not valid values: in one paper
  "room temperature" is entered as 23.3 °C although the paper's own tables suggest 30 °C (M0615-021 to M0615-030);
  one row that is not a valid value lacks a concentration that the paper implies (M0829-002); and two untested
  rows of ExCorr 1 hold values of a table of the linear polarization resistance under a polarization label
  (1204-00, 1204-01). The paper describes the check in its appendix.
- The rows of ExCorr 1 and CORDATA were read once; the mined blocks had two passes. In the rows of ExCorr 1 that
  were read and kept, the recheck changed the efficiency in 2.6 %, the structure in 5.8 % and the concentration in
  10 % of the rows; most changes concern the reference, the method, the immersion time and the temperature.
- Derived columns (`compound_key`, `alloy_family`, `medium_*`, the concentration conversions) are rule-based readings.
  They serve grouping and modelling; the printed strings beside them decide.
- Configurations in `isomeric_SMILES` are partly assumed by rule (flag `stereo_assumed`, section 5b), and the
  InChIKey does not encode every C=N configuration.
- Supplementary files of the papers of the Gong collection were not read.
- Papers we have no access to are missing, which may favour some publishers.
- 74 % of the default-filter values are on iron-based alloys and 57 % were measured in hydrochloric acid.
- Of the compounds of the default filter, 84 % have measurements from one paper only. Of the variance of the
  efficiencies between 0 and 100 %, about half lies between papers. Comparisons of compounds across papers therefore
  mix differences between compounds with differences between papers.
- Some questions of scope cannot be settled by a rule that a script applies to every row. They are handled by the
  conventions of section 7, and the scope flags mark the affected rows where a script can tell.
- **Material pass of the ExCorr blocks.** The papers of ExCorr 1, the added values and CORDATA were read once more
  for their material, setup and conditions. Its corrections are applied by rule from a list (each value change is
  noted in `changes`); what the rules leave to a person (527 cases) is unchanged in the data: conditions printed for
  another test of the same method family or printed in conflict, ranges, sign cases, blanks of another time, and
  materials read as another metal or alloy.
- **Known limitations.** A review of the build found errors that stay in the data, among them the IE sign of CD00532 /
  CD00533 (it follows the currents, not Table 4 of the paper), 10 rows of 0683-* with room temperature as 23.3 C
  where the paper's isotherm fit uses 293 K, readers' doubts that are not carried into `paper_inconsistent`, and a few
  groups of mined rows that are identical in every value field and not marked as duplicates.

## 9 References

- Winkler, D. A., et al. (2025). ExCorr, the first release.
- Galvão, T. L. P., et al. (2022). CORDATA.
- Gong, H., Zhang, D., Ma, L. (2026). Corrosion inhibitor dataset from 5,597 literature. Mendeley Data, version 2.
  doi:10.17632/wm65mb6p29.2

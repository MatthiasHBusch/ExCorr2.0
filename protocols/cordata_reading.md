# CORDATA rows against their papers: protocol for verification agents

CORDATA (Aveiro, https://datacor.shinyapps.io/cordata/) is a second corrosion-inhibitor database. Its rows were
exported on 27 Oct 2026 (`[cordata folder]/cordata_export_2026-10-27.tsv`) and matched to
ExCorr v1_2 (`tools/cordata_match.py`). You read CORDATA measurements against the paper they cite. The paper
decides, exactly as in `PROTOCOL.md` (same PDF handling, same tolerances, same method vocabulary). Read
PROTOCOL.md first: sections "How to read the PDF", "What to compare" and "Machine-readable corrections" apply
here unchanged.

A verified CORDATA measurement becomes a new ExCorr row, built from the values **you** read in the paper (not
from CORDATA's values). CORDATA's own errors go to an errata list for its maintainers.

## Inputs

- `cordata/briefs/<slug>.csv`: CORDATA measurements of one paper. One measurement = CORDATA rows with the same
  paper, compound, alloy, concentration, method, T, pH and synergist (replicate rows are merged: `IE_cordata` is
  their mean, `IE_replicates` lists them). Columns: `mid` (measurement id, e.g. CD00412), `cordata_no` (CORDATA
  row numbers), `task`, `metal, inhibitor, smiles, mw, alloy, method, T_K, pH, t_h, c_M, salt_M, synergist,
  synergist_M, IE_cordata, IE_replicates, reference`, and for `compare` tasks the ExCorr row it was matched to
  (`excorr_sample_id, excorr_IE, excorr_method, excorr_T_C, excorr_pH, excorr_c_mM, diffs`).
- `briefs/<slug>.csv` (if it exists): the ExCorr rows of the same paper, as context: a CORDATA measurement that
  ExCorr already holds must not be added twice.
- The PDF: `[papers]/<slug>.pdf` (+ `<slug>_si*`).

## Tasks

| task | what you do |
|---|---|
| `add` | CORDATA holds it, ExCorr does not (CORDATA-only paper, or a measurement of a shared paper with no ExCorr row). Find it in the paper; if it is there and not already an ExCorr row, give the full row from the paper (`action: add`). |
| `compare` | CORDATA and ExCorr hold the same measurement but disagree (`diffs`). Decide from the paper which one is right. If ExCorr is wrong, write the ExCorr fix (see below). If CORDATA is wrong, list it in `cordata_errors`. |
| `lead` | An ExCorr row that is not in its cited paper (or has no DOI) matches this CORDATA measurement of another paper. Check whether this paper holds the ExCorr row; if so, write it as a re-source (see below). |

## Per measurement: what to check

The same fields as PROTOCOL.md: compound (name, structure, salt form, isomer), concentration (unit!),
method (which table/column the number comes from), substrate, electrolyte with concentration, temperature,
immersion time, pH, IE. CORDATA's known weak points: temperature defaulted to 298 K (or rounded), pH defaulted,
the electrolyte not recorded at all (only a "salt" molarity), structures drawn as the free acid for a salt or
with the wrong amino acid, values of the wrong method ("Current density" = icorr from polarisation; "Polarization
resistance" may be LPR or the EIS Rct/Rp), replicate runs stored as separate rows, efficiencies stored as scores
(Winkler's 0-10 visual rating x10 is `ie_quantity: ordinal_score_0_10_x10`).

Verdict on the CORDATA measurement (exactly one): `confirmed` (CORDATA agrees with the paper in every field you
could check), `mismatch` (found, but a CORDATA field disagrees: list it in `cordata_errors`), `not_in_source`
(positive search: say where you looked), `ambiguous` (figure only and not readable, several candidates, ...).

## Output: `results_cordata/<slug>.json`

```json
{
  "paper": "<slug>", "doi": "10.xxxx/...", "status": "done | partial | blocked",
  "is_data_source": true,
  "citation": {"authors": "Surname1, Surname2, ...", "year": 2009, "journal": "Corrosion Science",
               "title": "short title (max 15 words)"},
  "provenance": "P4_article_table | P3_si_pdf_table | P5_article_text_only | P6_figure_only",
  "summary": "2-4 sentences: tables, methods, what agreed, CORDATA's systematic problems in this paper",
  "rows": [
    {"mid": "CD00412", "task": "add", "verdict": "mismatch", "action": "add", "locator": "Table 2, 5 mM, 303 K",
     "row": {"IUPAC": "paper's compound name", "SMILES": "...", "BaseMaterial": "Fe", "Alloy": "mild steel",
             "Method": "weight loss", "AggressiveComponent": "1M HCl", "Temperatue_Celsius": 30,
             "duration_h": 6, "pH": null, "Operating_Concentration_mM": 5, "Operating_Concentration_ppm": null,
             "IE": 91.2, "ie_quantity": "percent_efficiency_as_reported",
             "synergist": null, "reference_value": "CR 12.3 mg cm-2 h-1", "inhibited_value": "CR 1.08"},
     "cordata_errors": [{"field": "T", "cordata": "298 K", "paper": "303 K", "why": "Table 2 header"}],
     "already_in_excorr": null, "confidence": 0.9, "note": ""}
  ],
  "missing_in_cordata": {"count": 0, "note": "measurements the paper prints for these compounds that neither database holds; count only"}
}
```

- `action`: `add` (the paper prints this measurement, ExCorr lacks it), `skip` (not in the paper, unreadable,
  or ExCorr already holds it: then `already_in_excorr: "<sample_id>"`), `compare` (for `compare` and `lead`
  tasks; the ExCorr side goes into the files below).
- `row` is required for `add` and holds the **paper's** values, in ExCorr's columns and units: IE in %,
  temperature in C, duration in h (immersion time of weight loss, or the stated exposure before the
  electrochemical test; null when the paper gives none), concentration in mM and/or ppm (mg/L) as printed
  (convert M, g/L, % and state the molar mass in `note` when you convert), `pH` only if the paper states the
  test solution's pH. `Method` uses ExCorr's vocabulary (PROTOCOL.md), extended for methods ExCorr has no
  label for: `electrochemical frequency modulation`, `galvanostatic polarization`, `cyclic polarization`,
  `electrochemical noise`. `AggressiveComponent` like
  ExCorr: `1M HCl`, `0.5M H2SO4`, `3.5 wt.% NaCl`, `0.1M NaCl`. `BaseMaterial` is one of Fe, Al, Mg, Cu, Zn,
  Ni, Ti; `Alloy` the paper's substrate label (mild steel, carbon steel, Q235, AA2024-T3, pure, ...).
  `SMILES` must parse in RDKit and match the paper's structure (formula / molar mass if printed); salts with
  their counter-ion. `synergist`: `{"name": "KI", "c_mM": 5}` when the measurement is a mixture, else null.
  `ie_quantity`: `percent_efficiency_as_reported`, or `ordinal_score_0_10_x10` for visual ratings.
- **Conditions the paper does not give for a measurement stay null.** Never fill in CORDATA's value, a typical
  value or a default (298 K, pH 7, a weight-loss time on an electrochemical row), and do not compute a pH from the
  acid concentration (`AggressiveComponent` carries the acid). A value the paper **implies** but does not print
  for this measurement is given and flagged in `inferred` (row field -> short reason): "room temperature" ->
  23.3 C (the user's choice); a condition stated in another section or table (the weight-loss section's "all tests at 30 C" used for
  the EIS rows); a concentration, temperature or time assumed from the rest of the series; a method assigned
  because the table does not name it; a condition read from a figure's axis or marker position; a unit or salt
  form resolved by assumption. Example: `"inferred": {"Temperatue_Celsius": "room temperature", "Method": "Table 3
  names no method; its values match the polarization data"}`. A value printed for this measurement with "ca." or
  "~" is stated, not inferred. Keys are `row` field names (`synergist` is one field); an `extra_rows` entry may
  carry its own `inferred`, else it inherits its measurement's. The build writes the flag to the columns
  `inferred_fields` and `inferred_reason`. Set top-level `"inferred_checked": true` once a file follows this rule.
- One `row` per value as the paper reports it: if the paper prints a mean (± SD) of replicate runs and CORDATA
  stored the runs separately, add one row with the mean and note it.
- Every `mid` of the brief appears exactly once in `rows`.

### ExCorr fixes from `compare` tasks: `results/<slug>__cd.json`

Only when the paper shows an ExCorr row of v1_2 is wrong: a normal result file in the `PROTOCOL.md` format
(`rows` with `sample_id`, `verdict`, `action`, `corrections` with locators, `confidence`). List only the rows
that need a change. Their earlier corrections stay; yours are applied after them.

### Re-sources from `lead` tasks: `results/<slug>_cd__rs.json`

When this paper holds an ExCorr row that is not in its cited paper: a normal `__rs` result file (PROTOCOL.md
format) with `"true_source_doi": "<this paper's DOI>"` and the row read against this paper (verdict, action,
corrections to this paper's values).

## After writing

Run `python -I -X utf8 RECHECK/tools/check_cordata_result.py RECHECK/results_cordata/<slug>.json` (and
`RECHECK/check_result.py` on any `results/` file you wrote) and fix what they report. Reply with one line per
paper: slug, measurements, confirmed / mismatch / not_in_source / ambiguous, rows to add, ExCorr fixes, and the
most important finding.

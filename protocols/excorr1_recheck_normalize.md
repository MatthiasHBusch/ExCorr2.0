# Add machine-readable corrections to existing result files

The result files in `results/` were written before PROTOCOL.md required the fields `action`,
`duplicate_of`, `corrections` and `additions` on every row (section "Machine-readable corrections").
Your job: add these fields to every row of the files assigned to you, without changing anything else
(verdicts, mismatches, notes stay as they are). The corrected ExCorr release is built from these fields
alone, so they must be exact values taken from the paper.

For each row:

1. Read `verdict`, `paper`, `mismatches` (each has `field`, `db`, `paper`, `category`, `why`) and `note`.
2. Decide `action`:
   - `exclude`: verdict `not_in_source`; values only quoted from another paper (provenance: the paper
     reprints/cites the number) unless the true source is verified; a measurement whose concentration or
     compound does not exist in the paper (e.g. invented x10 copies); rows the verifier says cannot be
     fixed from this paper.
   - `duplicate` (+ `duplicate_of`): the verifier says the row repeats another ExCorr row's measurement.
   - `keep`: everything else (confirmed rows, and mismatches that become right with corrections).
3. Write `corrections` for every mismatch that can be fixed from the paper, using exactly the field
   names, units and Method vocabulary in PROTOCOL.md. Typical translations:
   - "IE is the EIS value, labelled PDP" -> `{"field": "Method", "new": "impedance"}` (IE stays, it is the
     paper's EIS number) and an `additions` entry `{"Method": "potentiodynamic polarization", "IE": <PDP
     value from paper.IE_labelled_method or the mismatch text>}` when the paper prints a PDP value for
     that compound, concentration and temperature.
   - Weight-loss value under a PDP label -> Method `weight loss` (+ addition of the PDP value if printed).
   - "stored 25 C, paper 303 K" -> `{"field": "Temperatue_Celsius", "new": 30}`.
   - Wrong concentration -> the paper's value in mM (`Operating_Concentration_mM`); if the row stores ppm
     instead, correct `Operating_Concentration_ppm` too or set the right one.
   - Wrong substrate/electrolyte -> `Alloy` / `BaseMaterial` / `AggressiveComponent` with the paper's
     value (e.g. "0.5 M H2SO4", "Al-bronze (Cu-7Al)" with BaseMaterial "Cu").
   - Sign or row-shift errors in IE -> `IE` with the paper's number.
   - Identity errors -> `SMILES` with a structure you derive from the paper (name, scheme, formula, molar
     mass). Check it with RDKit (`python -I -X utf8`): it must parse and its formula/MW must match what
     the paper prints, if printed. If you cannot pin the structure down, give no SMILES correction and
     set `action` to `exclude` with a note, unless the identity issue is only a missing counter-ion or
     stereo descriptor (then keep, no correction).
   - Wrong temperature only stated as "room temperature" or "ambient": no correction.
   - Info-level notes, and "Carbon Steel" vs "mild steel": no correction.
4. Open the paper (PAPERS/<paper>.pdf, page images in tmp/) only where the existing result does not
   contain the value you need (e.g. the PDP value for an addition, a SMILES).

After editing a file, run `python -I -X utf8 check_result.py results/<file>.json` (strict mode is the
default) and fix every complaint. Keep the JSON formatting readable (indent 1, ensure_ascii False).
Do not touch files that are not assigned to you. Reply with, per file: rows, actions (keep / exclude /
duplicate), number of corrections by field, number of additions.

RECHECK = [recheck folder]
PAPERS = [papers]

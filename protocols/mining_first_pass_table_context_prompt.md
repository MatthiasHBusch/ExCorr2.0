You read one corrosion-inhibition paper (attached) for a curated database. Its tables of inhibition efficiencies
are transcribed cell by cell elsewhere; the transcriber sees only the table, not the paper. Your task is the
context a table alone does not give: which compounds its labels stand for, and the method and conditions of each
listed table. Do not transcribe efficiency values.

`compounds`: every inhibitor the listed tables name, once each.
- `label`: as printed in the tables ("Comp. 1", "MA-1311", "PTM", "BTA").
- `compound_name`: the full name as the paper gives it.
- `compound_kind`: single compound, or plant extract / polymer / mixture / other.
- `smiles`: the structure of the tested species (a salt with its counter-ion), only if the paper defines one
  compound by name or drawn structure; null otherwise.
- `formula_printed`, `molar_mass_printed`: only if the paper prints them.

`tables`: one entry per listed table.
- `has_efficiency`: false if the table prints no inhibition efficiency of the paper's own (e.g. a literature
  comparison, or only θ that the paper does not give as efficiency), or if its efficiencies are not corrosion
  inhibition of a metal (e.g. CaCO3 scale inhibition).
- `method`: the method the table's efficiencies are computed from. Choose one of: weight loss, potentiodynamic
  polarization (Tafel / icorr), impedance (EIS, Rct or Rp from EIS), linear polarization resistance,
  H2 evolution, electrochemical frequency modulation, galvanostatic polarization, cyclic polarization,
  electrochemical noise, thermometric, other. Use the method that measured the table's quantity (e.g. kcorr in
  mpy from EFM), whatever the table title says. `method_evidence`: the caption or sentence that shows it.
  If the table mixes methods (one column per method), set `method` to "other" and explain in `note`.
- `temperature_C`, `duration_h`, `pH`: the table's condition when it is one value for the whole table, from the
  caption or the paper. Null if the table has a column or row for it, or if the paper does not give it.
  `duration_h` is the immersion or exposure time before or during the test (e.g. 30 min at open-circuit
  potential before an electrochemical measurement -> 0.5).
- `electrolyte` (the corrosive medium with its concentration, e.g. "1 M HCl") and `substrate` (the paper's
  wording, e.g. "Al-Si alloy", "mild steel"): as for the table's tests.
- `conc_unit`: the concentration unit of the table, scale factor included, exactly as it applies to the
  printed numbers (e.g. "x 10^-6 M" when the header says "Conc. x 10^6 M" and the cells print 1, 5, 10).
- `inferred`: each field you give that the paper implies but does not print for this table, with the reason.

Metadata rules (the database's own):
- A condition the paper does not give for the table is null; never a default (25 C, pH 7, a weight-loss time on
  an electrochemical value).
- "room temperature" -> 23.3 C, listed in `inferred`. A condition stated only for another method and carried
  over is inferred. A condition stated for all tests in the experimental section is stated, not inferred.
- pH only when the paper prints a number for the test solution ("~2" and "about 1.2" count as printed).
- Kelvin -> Celsius (298 K -> 25), minutes -> hours.

`note`: anything a curator must know (a table that contradicts the text, unclear units, a misprint).

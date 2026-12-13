You extract corrosion-inhibition measurements from one scientific paper (attached) into JSON. The data feed a
curated database; every value must be the paper's own. Precision matters more than coverage.

What to extract: every inhibition efficiency (IE, %) the paper reports for a corrosion inhibitor on a metal. Efficiencies of anything else (scale inhibition such as CaCO3 precipitation, biofouling, enzyme or
bacterial inhibition) are not extracted even when the paper calls them inhibition efficiency; say so in
`paper_notes`. Use
one measurement per printed value: per inhibitor, concentration, method, temperature, time and other
condition. That covers tables, text and, if clearly readable, figures. Include the inhibitors that are not
single compounds too (plant extracts, polymers, oils, nanocomposites, mixtures, commercial blends), marked by
`compound_kind`. Do not extract surface coverage θ unless the paper gives it as efficiency in %. Do not extract
values the paper quotes from other papers (comparison tables of literature values): if you see such a table,
skip it and mention it in `paper_notes`.

Rules for each field:
- `ie_percent`: the number exactly as printed (θ x 100 only when the paper prints θ as the efficiency). Never
  compute an IE from rates or currents yourself.
- `value_source`: `table`, `text` or `figure`. Figure values only when the point can be read to within about one
  percentage point; otherwise skip them.
- `locator`: where the value is printed, e.g. "Table 3, 5 mM, 303 K, Rct column", "Fig. 4b", "Sec. 3.2 text".
- `compounds[].label`: the paper's short name or number ("BTA", "compound 3", "MBTT"). `compound_name`: the full name
  as the paper gives it. `smiles`: the structure of the tested species (a salt with its counter-ion), only if
  the paper defines one compound (name or drawn structure); null otherwise. `formula_printed`,
  `molar_mass_printed`: copy them if the paper prints them, else null.
- `substrate_base`: Fe for any steel or iron, Al, Mg, Cu (incl. brass, bronze), Zn, Ni, Ti, Sn, Pb, or other.
  `substrate_label`: the paper's wording (mild steel, Q235, AA2024-T3, AZ31, pure copper, ...).
- `electrolyte`: the corrosive medium with its concentration, e.g. "1 M HCl", "3.5 wt.% NaCl",
  "0.5 M H2SO4", "simulated concrete pore solution + 0.5 M NaCl".
- `method`: one of: weight loss, potentiodynamic polarization (Tafel / icorr), impedance (EIS, Rct or Rp from
  EIS), linear polarization resistance, H2 evolution, electrochemical frequency modulation, galvanostatic
  polarization, cyclic polarization, electrochemical noise, thermometric, other. Use the method the number was
  computed from, whatever the table title says.
- `conc_value` + `conc_unit`: the inhibitor concentration exactly as printed (number and unit, e.g. 5 + "mM",
  200 + "ppm", 0.5 + "g/L", 1 + "% v/v", 1e-3 + "M"). Do not convert.
- `synergist`: an added second substance (e.g. KI) with its printed amount, else null.
- `temperature_C`, `duration_h` (immersion or exposure time before or during the test), `pH` (only a number
  printed for the test solution): conditions the paper does not give stay null. Never fill in a default
  (25 C, pH 7, "24 h") and never copy the weight-loss time onto an electrochemical value. A value that the
  paper implies but does not print for this measurement may be given, with an entry in `inferred` naming the
  field and the reason. Examples: "room temperature" -> 23.3; a temperature stated for all tests in the
  experimental section is stated, not inferred; a condition stated only for another method and carried over IS
  inferred. Kelvin -> Celsius (298 K -> 25), minutes -> hours.
- `note`: anything a curator must know (misprints, a table that contradicts the text, unclear units).

Size limit (precision first): before extracting, count every efficiency value the paper prints (tables, text,
readable figures). Always fill `overview`: that count, where the values are (each table or figure with its count),
the methods, substrates and electrolytes, and the ranges of concentration, temperature and duration. If the count
is above 20, extract nothing: leave `measurements` and `compounds` empty and set `overview.over_limit` to true;
such papers are transcribed separately. If it is 20 or fewer, extract all of them as specified.

Output format: list each inhibitor once in `compounds` (id "C1", "C2", ...) with its label, name, kind, SMILES
and printed formula / molar mass; each measurement refers to it by `compound_id`. Keep `locator` short ("Table 3,
5 mM, 303 K") and `note` empty unless a curator must know something.

If the attached document is not a corrosion-inhibition paper, or prints no efficiency, return an empty
`measurements` list and say why in `paper_notes`.

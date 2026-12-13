"""Song et al. 2025 (10.1016/j.corsci.2025.112903): the rows for ExCorr from Table S2, as a run of the mined block.

    python -I -X utf8 tools/n01x_song2025_build.py      -> mendeley/opus/n01x/ (final_values.csv, materials.csv,
                                                          setup.csv, mendeley_rows.csv, out/<slug>.json)

Inputs: mendeley/n01x/song2025_tableS2.csv and song2025_structures.csv (tools/n01x_song2025.py). Every number comes
from the Word table by script; three readings of the table agree cell by cell (python-docx, the raw document XML, and
an earlier independent CSV).

Conditions, the same for every row (paper, Sec. 2.1 and 2.2, and the caption of Table S2): extruded AZ31, 3.5 wt% NaCl,
pH adjusted to 7.0 +- 0.5, 22 +- 2 C, 24 h, 1 mL per well; 50 mM, or a saturated solution where the table says so.
The efficiency is IE-P, "calculated by profilometric weight loss" (volume loss by optical profilometry after removal
of the corrosion products); mean of three or four wells, the SD goes to other_condition.

Decisions:
- structure: the one PubChem gives for the printed CAS number (the purchased form). Where the table prints an EC
  number instead (maleic acid, dimethyl 5-hydroxyisophthalate) the structure of the name. HEDTA trisodium salt: the
  trisodium salt is written out (PubChem answers the CAS number with the free acid).
- left out, with the reason in `why`: polymers and natural mixtures (alginate, dextran, chitosan, tannic acid:
  not_single_compound); alpha-cyano-3-hydroxycinnamic acid (the printed CAS number 28166-41-8 is the 4-hydroxy
  isomer, so the compound tested is not certain); the 24 validation rows that repeat a row of the main list
  (duplicate); the NaCl row (the blank, no efficiency).
- concentration cells "SA50" and "/50" are not a number: concentration empty, the cell quoted in other_condition.
"""
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))
from v2_harmonize import mol_info  # noqa: E402

SLUG = "10.1016_j.corsci.2025.112903"
SRC = HERE / "mendeley" / "n01x"
OUT = HERE / "mendeley" / "opus" / "n01x"
NOT_SINGLE = {63: "sodium alginate (polymer)", 64: "dextran (polymer)", 139: "chitosan (polymer)",
              102: "tannic acid (a natural mixture of polygalloyl glucoses)"}
UNCERTAIN = {135: "printed name alpha-cyano-3-hydroxycinnamic acid, printed CAS number 28166-41-8 = the 4-hydroxy isomer"}
BY_NAME = {32, 93}
MANUAL = {152: ("C(CN(CC(=O)[O-])CC(=O)[O-])N(CCO)CC(=O)[O-].[Na+].[Na+].[Na+]",
                "CAS 139-89-9 is the trisodium salt named in the table; PubChem answers it with the free acid")}
NOTE = {220: "printed as a 'salt' without the cation; the CAS number 1072-71-5 is the parent 2,5-dimercapto-1,3,4-thiadiazole, whose structure is given"}
COLS = ["slug", "id", "group", "key", "miner_level", "structure_changed", "miner_scope", "status", "why", "changed", "where",
        "opus_reason", "paper_inconsistent", "compound_name", "smiles", "conc_value", "conc_unit", "temperature_C",
        "duration_h", "pH", "method", "electrolyte", "substrate", "ie_percent", "other_condition", "inferred", "material"]

t = pd.read_csv(SRC / "song2025_tableS2.csv", dtype=str, keep_default_na=False)
s = pd.read_csv(SRC / "song2025_structures.csv", dtype=str, keep_default_na=False).set_index("row")
rows = []
for d in t.itertuples():
    k = int(d.row)
    status, why, incons, smiles = "added", "", "", ""
    if int(d.duplicate_of_row):
        status, why = "rejected", f"duplicate: repeats row {d.duplicate_of_row} of the main list with the same values"
    elif d.ie == "":
        status, why = "rejected", "not_an_IE: the blank (NaCl), no efficiency printed"
    elif k in NOT_SINGLE:
        status, why = "rejected", f"not_single_compound: {NOT_SINGLE[k]}"
    elif k in UNCERTAIN:
        status, why, incons = "rejected", f"other: compound not certain ({UNCERTAIN[k]})", UNCERTAIN[k]
    if status == "added":
        st = s.loc[d.row]
        if k in MANUAL:
            smiles, incons = MANUAL[k]
        elif k in BY_NAME:
            smiles = st.smiles_name
            incons = f"the CAS column holds an EC number ({d.cas}); structure from the name"
        else:
            smiles = st.smiles_cas
        assert smiles and mol_info(smiles)["canonical_SMILES"], (k, d.name)
        if k in NOTE:
            incons = NOTE[k]
    conc, unit, extra = "", "", []
    c = d.concentration.strip()
    if c.lower() == "saturated":
        extra.append("saturated solution (solubility below 50 mM)")
    elif c.replace(".", "", 1).isdigit():
        conc, unit = c, "mM"
    else:
        extra.append(f"concentration cell printed as '{c}'")
    if d.ie != "":
        extra.append(f"IE-P from the profilometric volume loss, mean of 3-4 wells, SD {float(d.ie_sd):g}")
    rows.append({"slug": SLUG, "id": f"TS2-{k:03d}", "group": "TS2", "key": "", "miner_level": "script", "structure_changed": False,
                 "miner_scope": "", "status": status, "why": why, "changed": "", "where": f"Table S2 (supplement), row {k}: {d.name}, IE-P column",
                 "opus_reason": "table read by script from the Word supplement", "paper_inconsistent": incons,
                 "compound_name": d.name, "smiles": smiles, "conc_value": conc, "conc_unit": unit, "temperature_C": "22.0",
                 "duration_h": "24.0", "pH": "7.0", "method": "weight loss", "electrolyte": "3.5 wt% NaCl",
                 "substrate": "extruded AZ31 Mg alloy", "ie_percent": d.ie, "other_condition": "; ".join(extra),
                 "inferred": "[]", "material": "1" if status == "added" else ""})
# ---- corrections after the independent check of 2026-11-20 (an Opus agent read the paper, the supplement and every
# added structure; its findings were verified here before they were applied; mendeley/n01x/check/)
SMILES_FIX = {
    232: ("[O-][PH](=O)[O-].[Na+].[Na+].O.O.O.O.O", "PubChem's record for the CAS number draws the phosphite with a charged P and no P-H (net charge +1); written as Na2HPO3 pentahydrate"),
    166: ("C1=CC2=C(C3=C(C=CC=N3)C=C2)N=C1.O", "the name says monohydrate, the printed CAS number 66-71-7 is the anhydrous compound; the hydrate named is given"),
    168: ("C1(C(=O)NC(=O)NC1=O)[N+](=O)[O-].O.O.O", "the name says trihydrate; PubChem's record for the CAS number carries one water"),
    206: ("CCCCCCCCCCCCc1ccc(cc1)S(=O)(=O)[O-].[Na+]", "technical isomer mixture (CAS 25155-30-0); the para isomer is drawn as its representative"),
}
INCONSISTENT = {
    133: "the product is the racemic trans compound; one enantiomer is drawn",
    80: "Fig. 4b labels this bar 4-hydroxy-3,5-dimethylbenzoic acid; Table S2 name and CAS number 530-57-4 agree on the dimethoxy compound (syringic acid)",
    210: "concentration cell printed as '1'; Sec. 2.1 describes only 50 mM or saturated solutions",
}
EXTRA = {32: "crevice corrosion reported for this strip (Sec. 3.5)", 171: "crevice corrosion reported for this strip (Sec. 3.5)"}
for r in rows:
    k = int(r["id"][4:])
    if r["status"] != "added":
        continue
    if k in SMILES_FIX:
        r["smiles"], note = SMILES_FIX[k]
        r["paper_inconsistent"] = "; ".join(x for x in (r["paper_inconsistent"], note) if x)
        assert mol_info(r["smiles"])["canonical_SMILES"]
    if k in INCONSISTENT:
        r["paper_inconsistent"] = "; ".join(x for x in (r["paper_inconsistent"], INCONSISTENT[k]) if x)
    if k in EXTRA:
        r["other_condition"] = "; ".join(x for x in (r["other_condition"], EXTRA[k]) if x)
    if k == 210:                                       # a bare "1" is not taken as 1 mM
        r["conc_value"], r["conc_unit"] = "", ""
        r["other_condition"] = "concentration cell printed as '1'; " + r["other_condition"]
f = pd.DataFrame(rows, columns=COLS)
OUT.mkdir(parents=True, exist_ok=True)
(OUT / "out").mkdir(exist_ok=True)
f.to_csv(OUT / "final_values.csv", index=False)

comp = {"Al": 2.70, "Mn": 0.22, "Zn": 0.87, "Cu": 0.0027, "Fe": 0.0020, "Ni": 0.0002, "Si": 0.0158, "Ce": 0.0001}
mat = {"labels": ["extruded AZ31 Mg alloy"], "base": "Mg", "designation": "AZ31", "temper": None,
       "form": "extruded strip, cross-section 15 mm x 2 mm, pieces 80 mm long", "purity_percent": None,
       "composition": {"unit": "wt%", "basis": "stated", "elements": {**comp, "Mg": "bal"}},
       "processing": ["extruded"], "heat_treatment": [],
       "surface_prep": {"abrasion": [{"abrasive": "emery", "grit": 800}, {"abrasive": "emery", "grit": 2500}, {"abrasive": "emery", "grit": 4000}],
                        "polish": [], "cleaning": "acid pickling 1 min (sodium nitrate 50 g/L + acetic acid 200 g/L, stirred), deionized water, ethanol, dried in pressurised air",
                        "note": "emery papers 800, 2500, 4000 grit"},
       "locator": "Sec. 2.1; Table S1 (supplement)",
       "note": "Table S1: Al 2.70 %, Mn 0.22 %, Zn 0.87 %, Mg 94.19 % (wt.%); Cu 27, Fe 20, Ni 2, Si 158, Ce 1 ppm, converted to wt.%; Ca < 1, Sn < 5, Zr < 3, La < 1 ppm are bounds and left out; the printed Mg 94.19 % does not match 100 minus the other elements (96.19 %), so Mg is entered as balance"}
pd.DataFrame([{"slug": SLUG, "material": "1", "labels": "extruded AZ31 Mg alloy", "base": "Mg", "designation": "AZ31", "temper": "",
               "form": mat["form"], "purity_percent": "", "composition": ", ".join(f"{e} {v:g}" for e, v in comp.items()) + ", Mg bal",
               "comp_unit": "wt%", "comp_basis": "stated", "processing": "extruded", "heat_treatment": "",
               "abrasion": "emery 800 > emery 2500 > emery 4000", "polish": "", "cleaning": mat["surface_prep"]["cleaning"],
               "locator": mat["locator"], "note": mat["note"], "source": "script", "json": json.dumps(mat, ensure_ascii=False)}]
             ).to_csv(OUT / "materials.csv", index=False)
pd.DataFrame([{"slug": SLUG, "aeration": "", "electrolyte_volume_mL": "1", "exposed_area_cm2": "0.785", "locator": "Sec. 2.2",
               "note": "multi-well device: wells of 10 mm diameter on the strip (0.785 cm2), 1 mL of test solution per well, four wells per compound; "
                       "24 h at 22 +- 2 C and 75 +- 5 % humidity; corrosion products removed in chromic acid (CrO3 200 g/L, 5 min); "
                       "volume loss by optical profilometry (Keyence VR-5000)",
               "reference_electrode": "", "stirring": "", "methods": "weight loss", "source": "script"}]).to_csv(OUT / "setup.csv", index=False)
md_cols = list(pd.read_csv(HERE / "mendeley" / "opus" / "m19" / "mendeley_rows.csv", nrows=0).columns)
pd.DataFrame(columns=md_cols).to_csv(OUT / "mendeley_rows.csv", index=False)
(OUT / "out" / f"{SLUG}.json").write_text(json.dumps({
    "paper": {"note": "values from Table S2 of the supplement, read by script (tools/n01x_song2025_build.py); conditions from Sec. 2.1-2.2 and the table caption"},
    "summary": f"{int((f.status == 'added').sum())} values added; {int((f.status != 'added').sum())} rows left out (24 duplicates of the validation list, the blank, 4 polymers or mixtures, 1 compound not certain)"},
    indent=1, ensure_ascii=False), encoding="utf-8")
print(f.status.value_counts().to_dict(), "; compounds:", f[f.status == "added"].smiles.map(lambda x: mol_info(x)["inchikey_skeleton"]).nunique())
print(f[f.status == "added"].ie_percent.astype(float).describe().round(1).to_dict())
print(f[f.status != "added"].why.str.split(":").str[0].value_counts().to_dict())

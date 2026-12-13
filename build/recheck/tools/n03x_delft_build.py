"""The Delft AA2024-T3 screen as a run of the block mined_search: mendeley/opus/n03x/.

    python -I -X utf8 tools/n03x_delft_build.py

Inputs: mendeley/n03x/delft_compounds.csv, delft_structures.csv, delft_names_fixed.json, blank.json
(tools/n03x_delft.py). One value per organic compound of the dataset (107): the efficiency computed from the mean
polarisation resistance, IE = 100 * (1 - <Rp>_blank / <Rp>), see tools/n03x_delft.py. The value is marked as
inferred (`ie_percent`): it is not printed anywhere, it follows from the Rp values of the dataset.

Conditions (Özkan et al. 2024, Methods; the dataset README): AA2024-T3, 0.1 M NaCl open to air, 1 mM, room
temperature, pH not adjusted (the blank solution has pH 5.9; the pH of the single solutions is not in the processed
tables), LPR from 0.5 to 25 h.

Structures: the SMILES of the dataset, each confirmed by PubChem under the name (20 names are misspelt in the dataset
and were asked again in the right spelling: delft_names_fixed.json). Where the name fixes a stereo form the dataset
draws flat, PubChem's structure is taken (STEREO). Two structures are rewritten (FIX).
"""
import json
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(Path(__file__).resolve().parent))
from v2_harmonize import mol_info  # noqa: E402

SLUG = "10.4121_4de7f57f-b694-4cf1-b8a5-69c10e865568.v1"
SRC = HERE / "mendeley" / "n03x"
OUT = HERE / "mendeley" / "opus" / "n03x"
STEREO = {52: "name", 60: "name", 70: "name", 71: "name", 59: "fixed", 77: "fixed"}   # ampicillin, carbocysteine, L-cysteine, L-tryptophan, Ca gluconate, Rochelle salt
FIX = {
    66: ("C([C@H]([C@H]([C@@H]([C@H](C(=O)[O-])O)O)O)O)O.C([C@H]([C@H]([C@@H]([C@H](C(=O)[O-])O)O)O)O)O.O.[Fe+2]",
         "the dataset draws two gluconic acids beside an uncharged Fe; written as iron(II) gluconate with the one water of the name"),
    87: ("CCCCCCCCCCCCc1ccc(cc1)S(=O)(=O)[O-].[Na+]",
         "technical isomer mixture; the dataset draws the 3-dodecyl isomer, here the linear para isomer stands for it as in the other rows of ExCorr"),
}
# Özkan et al. 2024, Methods: "Almost all inhibitors dissolved fully in 1 mM concentrations, with the exception of ..."
NOT_DISSOLVED = {"Thiosalycylic acid", "2-mercaptobenzothiazole", "Alpha-benzoin oxime", "2-2'-dithiobenzoic acid", "4-mercaptobenzoic acid",
                 "2-2-hydroxyphenyl benzothiazole", "Quercetin hydrate", "Berberine chloride", "2-(2-hydroxyphenyl)-benzoxazole"}
COLS = ["slug", "id", "group", "key", "miner_level", "structure_changed", "miner_scope", "status", "why", "changed", "where",
        "opus_reason", "paper_inconsistent", "compound_name", "smiles", "conc_value", "conc_unit", "temperature_C",
        "duration_h", "pH", "method", "electrolyte", "substrate", "ie_percent", "other_condition", "inferred", "material"]

t = pd.read_csv(SRC / "delft_compounds.csv", dtype=str, keep_default_na=False)
s = pd.read_csv(SRC / "delft_structures.csv", dtype=str, keep_default_na=False).set_index("row")
fixed = json.loads((SRC / "delft_names_fixed.json").read_text(encoding="utf-8"))
blank = json.loads((SRC / "blank.json").read_text(encoding="utf-8"))
r0 = blank["rp_blank_kOhm_cm2"]
assert NOT_DISSOLVED <= set(t.name), NOT_DISSOLVED - set(t.name)
rows = []
for d in t.itertuples():
    k = int(d.row)
    st = s.loc[d.row]
    confirmed = st.status == "agree" or (str(k) in fixed and fixed[str(k)]["agree"]) or k in FIX
    assert confirmed, (k, d.name)
    smiles, incons = d.smiles, ""
    if k in STEREO:
        smiles = st.smiles_name if STEREO[k] == "name" else fixed[str(k)]["smiles"]
        assert mol_info(smiles)["inchikey_skeleton"] == mol_info(d.smiles)["inchikey_skeleton"], k
        incons = "the dataset draws the structure without stereo centres; the form the name states is given"
    if k in FIX:
        smiles, incons = FIX[k]
    assert mol_info(smiles)["canonical_SMILES"], k
    if str(k) in fixed and d.name.lower() != fixed[str(k)]["asked"].lower() and k != 87:
        incons = "; ".join(x for x in (incons, f"name misspelt in the dataset; the compound is {fixed[str(k)]['asked']}") if x)
    n, mean = int(d.n_runs), float(d.rp_mean)
    ie = 100 * (1 - r0 / mean)
    assert abs(ie - float(d.ie)) < 1e-9
    extra = [f"IE computed from the dataset: 100*(1 - <Rp>blank/<Rp>), <Rp> = mean polarisation resistance from 0.5 to 25 h, "
             f"mean of {n} runs {mean:.3g} kOhm cm2 (runs {float(d.rp_min):.3g} to {float(d.rp_max):.3g}), blank {r0:.2f} kOhm cm2 (8 runs)",
             f"IE of the single runs {float(d.ie_run_min):.0f} to {float(d.ie_run_max):.0f} %", "open to air", "pH not adjusted"]
    if d.name in NOT_DISSOLVED:
        extra.append("did not dissolve fully at 1 mM (Özkan et al. 2024, Methods): nominal concentration")
    inferred = [{"field": "temperature_C", "reason": "room temperature (Özkan et al. 2024, Methods)"},
                {"field": "ie_percent", "reason": "not printed: computed from the polarisation resistances of the dataset"}]
    rows.append({"slug": SLUG, "id": f"D-{k:03d}", "group": "D", "key": "", "miner_level": "script", "structure_changed": False,
                 "miner_scope": "", "status": "added", "why": "", "changed": "",
                 "where": f"dataset, processed/time_dependent_polarisation/time_dependent_polarisation.csv, column <Rp>, runs: {d.experiments}",
                 "opus_reason": "computed by script from the processed table of the dataset", "paper_inconsistent": incons,
                 "compound_name": d.name, "smiles": smiles, "conc_value": "1", "conc_unit": "mM", "temperature_C": "23.3",
                 "duration_h": "25.0", "pH": "", "method": "linear polarization resistance", "electrolyte": "0.1 M NaCl",
                 "substrate": "AA2024-T3", "ie_percent": f"{ie:.1f}", "other_condition": "; ".join(extra),
                 "inferred": json.dumps(inferred, ensure_ascii=False), "material": "1"})
f = pd.DataFrame(rows, columns=COLS)
OUT.mkdir(parents=True, exist_ok=True)
(OUT / "out").mkdir(exist_ok=True)
f.to_csv(OUT / "final_values.csv", index=False)

clean = "isopropanol in an ultrasonic bath 15 min, dried with compressed air"
mat = {"labels": ["AA2024-T3"], "base": "Al", "designation": "AA2024", "temper": "T3", "form": "sheet, samples 20 mm x 20 mm",
       "purity_percent": None, "composition": None, "processing": [], "heat_treatment": [],
       "surface_prep": {"abrasion": [{"abrasive": "SiC", "grit": g} for g in (320, 800, 1200, 2000, 4000)],
                        "polish": [{"abrasive": "diamond", "size_um": 3}, {"abrasive": "diamond", "size_um": 1}],
                        "cleaning": clean, "note": "mirror-like surface finish"},
       "locator": "Özkan et al. 2024 (10.1038/s41529-024-00435-z), Methods",
       "note": "the composition is in Supplementary Table 1 of the paper, which is not in the cache"}
pd.DataFrame([{"slug": SLUG, "material": "1", "labels": "AA2024-T3", "base": "Al", "designation": "AA2024", "temper": "T3",
               "form": mat["form"], "purity_percent": "", "composition": "", "comp_unit": "", "comp_basis": "", "processing": "",
               "heat_treatment": "", "abrasion": "SiC 320 > SiC 800 > SiC 1200 > SiC 2000 > SiC 4000", "polish": "diamond 3 um > diamond 1 um",
               "cleaning": clean, "locator": mat["locator"], "note": mat["note"], "source": "script",
               "json": json.dumps(mat, ensure_ascii=False)}]).to_csv(OUT / "materials.csv", index=False)
pd.DataFrame([{"slug": SLUG, "aeration": "aerated", "electrolyte_volume_mL": "300", "exposed_area_cm2": "0.785",
               "locator": "Özkan et al. 2024 (10.1038/s41529-024-00435-z), Methods",
               "note": "flat corrosion cell, three electrodes, Pt mesh counter electrode; 10 min at OCP, then LPR (+-10 mV, 0.5 mV/s) for 24 h, "
                       "EIS at the 2nd and 24th hour, a polarisation curve at the end; at least three runs per compound",
               "reference_electrode": "Ag/AgCl (saturated KCl)", "stirring": "", "methods": "linear polarization resistance",
               "source": "script"}]).to_csv(OUT / "setup.csv", index=False)
md_cols = list(pd.read_csv(HERE / "mendeley" / "opus" / "m19" / "mendeley_rows.csv", nrows=0).columns)
pd.DataFrame(columns=md_cols).to_csv(OUT / "mendeley_rows.csv", index=False)
(OUT / "out" / f"{SLUG}.json").write_text(json.dumps({
    "paper": {"note": "values computed by script from the processed LPR table of the dataset (tools/n03x_delft.py, tools/n03x_delft_build.py); "
                      "conditions from Özkan et al. 2024, Methods"},
    "summary": f"{len(f)} values added, one per organic compound; the inorganic salts of the dataset carry no structure there and are left out"},
    indent=1, ensure_ascii=False), encoding="utf-8")
print(len(f), "values; compounds:", f.smiles.map(lambda x: mol_info(x)["inchikey_skeleton"]).nunique())
print(f.ie_percent.astype(float).describe().round(1).to_dict())

"""The Delft AA2024-T3 screen (Özkan, TU Delft; dataset 10.4121/4de7f57f-b694-4cf1-b8a5-69c10e865568.v1, CC BY 4.0;
paper of the first 78 compounds: Özkan et al., npj Mater. Degrad. 8 (2024) 21, 10.1038/s41529-024-00435-z).

    python -I -X utf8 tools/n03x_delft.py table      mendeley/n03x/delft_runs.csv, delft_compounds.csv
    python -I -X utf8 tools/n03x_delft.py pubchem    mendeley/n03x/delft_structures.csv

Source: external/4tu_ozkan2024/processed/time_dependent_polarisation/time_dependent_polarisation.csv (the
dataset's own processed table: one line per run, the polarisation resistance from LPR every half hour from 0.5 to
25 h, and `<Rp>`, which is the mean of these 50 values).

No paper prints efficiencies for this screen, so the efficiency is computed here, the way the dataset computes its
own IE column and Kokalj et al. 2021 (already in ExCorr) define it:

    IE = 100 * (1 - <Rp>_blank / <Rp>_compound)

<Rp>_blank is the mean <Rp> of the eight uninhibited runs (10.66 kOhm cm2; the paper prints 11 +- 1). <Rp>_compound
is the mean <Rp> over the runs of the compound (the paper's Table 1 also averages Rp over the runs). The dataset's
IE column is the same formula per run with the same blank (checked here to 1e-9). One value per compound.

Structures: the dataset gives a SMILES per chemical. PubChem is asked for the name (and for the CAS number where
the name carries one); agreement is by the first InChIKey block of the largest fragment. Only the query string goes
to PubChem.
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent.parent
OUT = HERE / "mendeley" / "n03x"
SRC = HERE.parent / "external" / "4tu_ozkan2024" / "processed" / "time_dependent_polarisation"
R = "<Rp> (kOhm cm2)"
CAS = re.compile(r"\s+(\d{2,7}-\d\d-\d)\s*$")


def table():
    OUT.mkdir(parents=True, exist_ok=True)
    rp = pd.read_csv(SRC / "time_dependent_polarisation.csv")
    ie = pd.read_csv(SRC / "IE.csv")
    tc = [c for c in rp.columns if c.endswith("h")]
    assert tc[0] == "0.5h" and tc[-1] == "25.0h" and len(tc) == 50 and not rp[tc].isna().any().any()
    assert np.allclose(rp[tc].mean(axis=1), rp[R], rtol=1e-12), "<Rp> is the mean of the 50 time steps"
    rp[["chem", "smiles"]] = rp["Chemical Name"].str.split("|", n=1, expand=True)
    blank = rp[rp.chem == "Uninhibited"]
    assert len(blank) == 8
    r0 = float(blank[R].mean())
    # the dataset's IE column: the same formula, per run, with this blank
    m = rp.merge(ie[["Chemical Name", "Experiment Name", "IE (%)"]], on=["Chemical Name", "Experiment Name"], validate="1:1")
    assert np.allclose(100 * (1 - r0 / m[R]), m["IE (%)"], atol=1e-9)
    runs = m[m.chem != "Uninhibited"].rename(columns={R: "rp_mean", "IE (%)": "ie_run", "Experiment Name": "experiment"})
    runs[["chem", "smiles", "experiment", "rp_mean", "ie_run"]].to_csv(OUT / "delft_runs.csv", index=False)
    rows = []
    for (chem, smi), g in runs.groupby(["chem", "smiles"], sort=True):
        c = CAS.search(chem)
        mean = float(g.rp_mean.mean())
        rows.append({"chem": chem, "name": CAS.sub("", chem).strip(), "cas_in_name": c.group(1) if c else "", "smiles": smi,
                     "n_runs": len(g), "rp_mean": mean, "rp_min": float(g.rp_mean.min()), "rp_max": float(g.rp_mean.max()),
                     "ie": 100 * (1 - r0 / mean), "ie_run_min": float(g.ie_run.min()), "ie_run_max": float(g.ie_run.max()),
                     "experiments": "; ".join(g.experiment)})
    f = pd.DataFrame(rows)
    assert f.chem.is_unique
    f.insert(0, "row", range(1, len(f) + 1))
    f.to_csv(OUT / "delft_compounds.csv", index=False)
    (OUT / "blank.json").write_text(json.dumps({"rp_blank_kOhm_cm2": r0, "blank_runs": list(blank["Experiment Name"]),
                                                "blank_rp": [float(x) for x in blank[R]]}, indent=1), encoding="utf-8")
    print(len(f), "chemicals,", len(runs), "runs; blank <Rp>", round(r0, 3), "kOhm cm2 from", len(blank), "runs")
    print("runs per chemical:", f.n_runs.value_counts().sort_index().to_dict())
    print("IE:", f.ie.describe().round(1).to_dict(), "| below 0:", int((f.ie < 0).sum()))


def pubchem():
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import requests
    from n01x_song2025 import ask
    from v2_harmonize import mol_info
    f = pd.read_csv(OUT / "delft_compounds.csv", dtype=str, keep_default_na=False)
    cf = OUT / "pubchem_cache.json"
    cache = json.loads(cf.read_text(encoding="utf-8")) if cf.exists() else {}
    s = requests.Session()
    rows = []

    def smi(a):
        return (a[0].get("IsomericSMILES") or a[0].get("SMILES") or a[0].get("ConnectivitySMILES") or "") if a else ""

    def key(x):
        try:
            return mol_info(x)["inchikey_skeleton"] if x else ""
        except Exception:  # noqa: BLE001
            return ""
    for d in f.itertuples():
        by_name = ask(s, d.name.replace("′", "'"), cache)
        by_cas = ask(s, d.cas_in_name, cache) if d.cas_in_name else []
        sn, sc = smi(by_name), smi(by_cas)
        kd, kn, kc = key(d.smiles), key(sn), key(sc)
        info = mol_info(d.smiles)
        status = ("agree" if kd and kd in (kn, kc) else "no answer" if not (kn or kc) else "differ")
        rows.append({"row": d.row, "name": d.name, "cas_in_name": d.cas_in_name, "status": status, "smiles_dataset": d.smiles,
                     "canonical_dataset": info["canonical_SMILES"], "full_key_equal": bool(sn) and mol_info(sn)["inchikey"] == info["inchikey"],
                     "smiles_name": sn, "title_name": by_name[0].get("Title") if by_name else "",
                     "smiles_cas": sc, "title_cas": by_cas[0].get("Title") if by_cas else ""})
    cf.write_text(json.dumps(cache), encoding="utf-8")
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "delft_structures.csv", index=False)
    print(r.status.value_counts().to_dict(), "| skeleton agrees but the full key differs (salt form, stereo, tautomer):",
          int(((r.status == "agree") & ~r.full_key_equal).sum()))


if __name__ == "__main__":
    {"table": table, "pubchem": pubchem}[sys.argv[1]]()

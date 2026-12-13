"""PubChem records with the connectivity of a dataset structure, with their titles (to pick the natural product
by its name where the name lookup fails).

    python stereo_pubchem.py <entry> [<entry> ...]      entries of stereo_entries.csv
"""
import sys
import time
import urllib.parse
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import pandas as pd  # noqa: E402
from rdkit import Chem  # noqa: E402

import stereo_lib as L  # noqa: E402


def largest(smiles):
    m = Chem.MolFromSmiles(smiles)
    fr = sorted(Chem.GetMolFrags(m, asMols=True), key=lambda x: x.GetNumHeavyAtoms(), reverse=True)
    return Chem.MolToSmiles(fr[0])


def same_connectivity(smiles):
    """[(cid, title, isomeric SMILES)] of the PubChem compounds with the same connectivity as the largest fragment."""
    c = L._cache()
    k = "pcsame:" + smiles
    if k not in c:
        q = urllib.parse.quote(L.strip(largest(smiles)), safe="")
        r = L._get("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/fastidentity/smiles/" + q
                   + "/property/Title,IsomericSMILES,SMILES/JSON?identity_type=same_connectivity")
        out = []
        if r is not None and r.status_code == 200:
            try:
                for p in r.json()["PropertyTable"]["Properties"]:
                    out.append([p.get("CID"), p.get("Title", ""), p.get("IsomericSMILES") or p.get("SMILES") or ""])
            except Exception:
                out = []
        c[k] = out
        time.sleep(0.4)
        L.save_cache()
    return c[k]


if __name__ == "__main__":
    e = pd.read_csv(HERE / "stereo_entries.csv", keep_default_na=False, dtype=str).set_index("entry")
    for ent in sys.argv[1:]:
        r = e.loc[ent]
        print(f"== {ent} {r['name'][:70]} | {r.smiles_now[:90]}")
        recs = same_connectivity(r.smiles_now)
        for cid, title, smi in recs[:40]:
            new, why = L.transfer(r.smiles_now, smi) if smi else (None, "")
            left = L.elements(new) if new else None
            print(f"   CID {cid} | {title[:60]} | {'fits, open left ' + str(left[1] + left[3]) if new else why[:60]}")
        if not recs:
            print("   no record")

"""Stereo markers for ExCorr 2.0 (read-only on the release; writes two side tables next to this script).

    python stereo_flags.py <excorr_v2_0.parquet>

Per row (stereo_rows_v2_0.csv, key sample_id) and per structure (stereo_structures_v2_0.csv, key canonical_SMILES).

stereo_status, set here from the structure alone:
    no_structure      the row has no structure that can be parsed
    none_possible     the structure has no stereocentre and no double bond with two arrangements: nothing to state
    specified         every stereocentre and every such double bond is assigned in the SMILES
    partly_specified  some are assigned, some are not                                   (interim, to be resolved)
    unclear           none is assigned                                                  (interim, to be resolved)
Values that only a look into the paper can set (none assigned yet; they replace the two interim values):
    not_stated        the paper gives no configuration
    mixture           the paper states a racemate or a mixture of isomers

Which stereo elements count:
  Tetrahedral centres (C, N+, S of a sulfoxide, P, ...) are those the InChI algorithm lists (option /SUU, which
    also prints the undefined ones). It does not list the bridgeheads of hexamine or a phosphorus or sulfur atom
    with two exchangeable oxygens. Where a ring cage leaves a single arrangement (1-adamantyl), the centres are
    not counted either (note cage_single_form; tested by building every assignment in 3D). Structures without an
    InChI (dative bonds to a metal) fall back on RDKit's centres (note no_inchi).
  Double bonds (C=C, C=N, N=N) are those RDKit flags (FindPotentialStereo). InChI is not used here: it drops the
    double bond of a cation that also carries an acidic hydrogen (a Schiff base on a pyridinium salt). An
    unassigned bond is not counted if it lies in a ring (porphyrins), if one of its atoms carries two double bonds
    (azide, isothiocyanate), if the two substituents at one end have the same constitution, if it is C=N-H, or if
    the carbon of a C=N carries an N-H, O-H or S-H (amidine, guanidine: a tautomer moves the bond). A bond that
    the SMILES assigns always counts.
  Not perceived at all: axial chirality, the arrangement of ligands around a metal, nitrogen that inverts.
"""
import sys
from collections import Counter
from pathlib import Path

import pandas as pd
from rdkit import RDLogger

from stereo_lib import elements, name_hint, status

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent
TEXT = ["sample_id", "source_block", "IUPAC", "SMILES", "canonical_SMILES", "inchikey", "compound_key", "DOI"]


def main(parquet):
    d = pd.read_parquet(parquet, columns=TEXT + ["value_ok", "default_filter"]).astype({c: object for c in TEXT})
    for c in TEXT:
        d[c] = d[c].fillna("")
    rows = []
    for smi in sorted(set(d.canonical_SMILES) - {""}):
        e = elements(smi)
        if e is None:
            continue
        rows.append((smi, status(*e[:4])) + e)
    s = pd.DataFrame(rows, columns=["canonical_SMILES", "stereo_status", "stereo_centres", "stereo_centres_unassigned",
                                    "stereo_bonds", "stereo_bonds_unassigned", "unassigned_kinds", "stereo_note"])

    # the same connectivity with another stereo layer elsewhere in the dataset
    ik = d.loc[d.inchikey != "", ["canonical_SMILES", "inchikey"]].drop_duplicates()
    ik["block1"] = ik.inchikey.str.split("-").str[0]
    forms = ik.groupby("block1").inchikey.nunique()
    ik["other_stereo_forms"] = ik.block1.map(forms) - 1
    s = s.merge(ik.drop_duplicates("canonical_SMILES")[["canonical_SMILES", "inchikey", "other_stereo_forms"]],
                on="canonical_SMILES", how="left")
    s["other_stereo_forms"] = s.other_stereo_forms.fillna(0).astype(int)

    r = d.merge(s.drop(columns=["inchikey"]), on="canonical_SMILES", how="left")
    r["stereo_status"] = r.stereo_status.fillna("no_structure")
    for c in ("stereo_centres", "stereo_centres_unassigned", "stereo_bonds", "stereo_bonds_unassigned", "other_stereo_forms"):
        r[c] = r[c].fillna(0).astype(int)
    r["unassigned_kinds"] = r.unassigned_kinds.fillna("")
    r["stereo_note"] = r.stereo_note.fillna("")
    r["stereo_name_hint"] = r.IUPAC.map(name_hint)
    assert len(r) == len(d) and r.sample_id.is_unique
    r[["sample_id", "stereo_status", "stereo_centres", "stereo_centres_unassigned", "stereo_bonds",
       "stereo_bonds_unassigned", "unassigned_kinds", "stereo_note", "stereo_name_hint", "other_stereo_forms"]].to_csv(
        HERE / "stereo_rows_v2_0.csv", index=False, lineterminator="\n")

    g = r[r.canonical_SMILES != ""].groupby("canonical_SMILES")
    a = pd.DataFrame({
        "rows": g.size(), "rows_valid": g.value_ok.sum(), "rows_default_filter": g.default_filter.sum(),
        "papers": g.DOI.nunique(),
        "blocks": g.source_block.agg(lambda x: ";".join(sorted(set(x)))),
        "name": g.IUPAC.agg(lambda x: Counter(v for v in x if v).most_common(1)[0][0] if any(x) else ""),
        "name_hint": g.stereo_name_hint.agg(lambda x: ";".join(sorted(set(x) - {""}))),
        "compound_key": g.compound_key.first(),
        "dois": g.DOI.agg(lambda x: ";".join(sorted(set(v for v in x if v))[:5])),
    }).reset_index()
    s = s.merge(a, on="canonical_SMILES", how="left")
    order = {"unclear": 0, "partly_specified": 1, "specified": 2, "none_possible": 3}
    s = s.sort_values(["stereo_status", "rows_default_filter"], key=lambda c: c.map(order) if c.name == "stereo_status" else -c)
    s.to_csv(HERE / "stereo_structures_v2_0.csv", index=False, lineterminator="\n")

    # ---- summary ---------------------------------------------------------------------------------------
    print("rows", len(r), "| structures", len(s))
    print("notes:", s.stereo_note.replace("", "(none)").value_counts().to_dict())
    t = pd.DataFrame({"rows": r.stereo_status.value_counts(), "valid": r[r.value_ok].stereo_status.value_counts(),
                      "default_filter": r[r.default_filter].stereo_status.value_counts(),
                      "structures": s.stereo_status.value_counts(),
                      "papers": r.groupby("stereo_status").DOI.nunique()}).fillna(0).astype(int)
    print(t.to_string())
    print("\nrows by block and status")
    print(pd.crosstab(r.source_block, r.stereo_status).to_string())
    open_ = s[s.stereo_status.isin(["unclear", "partly_specified"])]
    r_open = r[r.stereo_status.isin(["unclear", "partly_specified"])]

    def what(k):
        c = any(x.startswith("centre") or x.startswith("Atom") or x.startswith("Bond") for x in k)
        b = [x for x in k if "=" in x]
        if c and b:
            return "centres and double bonds"
        if c:
            return "centres only"
        return "double bonds only: " + "+".join(sorted(b))

    kind = lambda u: what([x.split(":")[0] for x in u.split(";") if x])
    print("\nopen structures by what is unassigned (structures | rows | default-filter rows)")
    k = pd.DataFrame({"structures": open_.unassigned_kinds.map(kind).value_counts(),
                      "rows": r_open.unassigned_kinds.map(kind).value_counts(),
                      "default_filter": r_open[r_open.default_filter].unassigned_kinds.map(kind).value_counts()})
    print(k.fillna(0).astype(int).sort_values("rows", ascending=False).to_string())
    print("\nopen rows by hint in the name:")
    print(r_open.stereo_name_hint.replace("", "(none)").value_counts().to_string())
    print("open structures by hint in a name:")
    print(open_.name_hint.replace("", "(none)").value_counts().to_string())
    print("open structures whose connectivity occurs with another stereo layer in the dataset:",
          int((open_.other_stereo_forms > 0).sum()), "| rows", int((r_open.other_stereo_forms > 0).sum()))
    print("\nlargest open structures:")
    print(open_[["rows_default_filter", "papers", "unassigned_kinds", "name_hint", "name", "canonical_SMILES"]].head(25).to_string(
        index=False, max_colwidth=58))


if __name__ == "__main__":
    main(sys.argv[1])

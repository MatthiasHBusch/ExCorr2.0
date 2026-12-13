"""Decisions on single entries, taken by the coordinating language model (2026-12-02), on entries the reading
agents left unsure and on papers without a file in the cache. Applied to stereo_entries.csv; run after `stereo_run.py merge`. Running it twice changes nothing.

    python stereo_manual.py
"""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import stereo_lib as L  # noqa: E402
import stereo_resolve as R  # noqa: E402
from stereo_pubchem import same_connectivity  # noqa: E402

MYO = "O=P(O)(O)O[C@H]1[C@H](OP(=O)(O)O)[C@@H](OP(=O)(O)O)[C@H](OP(=O)(O)O)[C@@H](OP(=O)(O)O)[C@H]1OP(=O)(O)O"
PHYTIC = ("phytic acid is myo-inositol hexakisphosphate, one meso stereoisomer; structure checked against the "
          "InChIKey IMQLKJBTEOYOSI-GPIVLXJGSA-N")
AMINO = ('cache/elsevier XML, section 2.1: "Amino acids (L-Cysteine (L-Cys), L-Methionine (L-Met), L-Proline (L-Pro), '
         'L-Phenylalanine (L-Phe), L-Arginase (L-Arg), L-Alanine (L-Ala) and L-Leucine (L-Leu)) used in this work were '
         'purchased from Macklin Biochemical Co., Ltd."')

# PubChem's record of streptomycin (InChIKey UCSJYZPVAKXKNQ-HZYVHMACSA-N) with the
# guanidines written as in the dataset (R-NH-C(=NH)-NH2); the InChIKey of this string is the same
STREPTOMYCIN = R.STREPTOMYCIN

# entry: (action, argument, basis, evidence)
#   cid      PubChem record with the same connectivity (its configuration is put on the dataset structure)
#   ref      a reference SMILES;  name  a name for OPSIN / PubChem
#   mixture  "1" centres / "all";  not_stated  the natural form or ""
DECISIONS = {
    **{k: ("ref", MYO, "paper (trivial_name)", PHYTIC) for k in
       ("E00420", "E00446", "E00594", "E00599", "E00639", "E00640", "E01413")},
    "E00367": ("cid", 41774, "paper (trivial_name)", "acarbose: PubChem record Acarbose (CID 41774); the anomeric centre stays open"),
    "E00744": ("cid", 101072391, "paper (name)", "named in the paper as a 5,6-anhydro-1,2-O-isopropylidene-alpha-D-glucofuranose; PubChem CID 101072391"),
    "E00745": ("cid", 101072391, "paper (name)", "named in the paper as a 5,6-anhydro-1,2-O-isopropylidene-alpha-D-glucofuranose; PubChem CID 101072391"),
    "E00746": ("analogue", ("E00744", "CCCCCCCCCCCCO", "CCCCCCO"), "paper (name)",
               "named in the paper as a 5,6-anhydro-1,2-O-isopropylidene-alpha-D-glucofuranose; configuration of the "
               "dodecyl analogue (PubChem CID 101072391) with the hexyl chain"),
    "E00756": ("cid", 131676084, "paper (trivial_name)", "ethyl ester of baicalin: PubChem record baicalein 7-O-beta-D-ethylglucuronide (CID 131676084)"),
    "E00755": ("analogue", ("E00756", "CCOC(=O)", "CCCOC(=O)"), "paper (trivial_name)",
               "propyl ester of baicalin: configuration of the ethyl ester (PubChem CID 131676084) with the propyl group"),
    "E01074": ("cid", 5701855, "paper (trivial_name)", "derivative of dehydroabietylamine, the natural (1R,4aS,10aR) amine (leelamine); PubChem CID 5701855"),
    "E00067": ("cid", 12966810, "paper (text)", 'printed as "rechtsdrehend": PubChem record (+)-camphorcarboxylic acid (CID 12966810); the centre next to the carboxyl group stays open'),
    "E01570": ("cid", 1069017, "paper (text)", "the paper gives (11S,15R) for the same ring system of the precursor; the cis-fused Diels-Alder adduct (PubChem CID 1069017)"),
    "E00223": ("mixture", "1", "paper: mixture of diastereomers",
               "itraconazole: the paper's name carries only rel- descriptors; the INN denotes the mixture of four stereoisomers"),
    "E01579": ("mixture", "1", "paper: mixture of diastereomers", "the paper calls the compound a 1:1 diastereomeric mixture"),
    "E00597": ("mixture", "1", "name: common name of the racemate", 'name of the row: "(Uniconazole)", the common name of the racemate (the S form is uniconazole-P); paper not in the cache'),
    "E01687": ("mixture", "1", "name: name of the racemate", 'name in the screening dataset: "Tetramisole hydrochloride", the racemate (the S form is levamisole)'),
    **{k: ("name", n, "paper (supplier)", AMINO) for k, n in
       (("E00668", "L-leucine"), ("E00669", "L-alanine"), ("E00670", "L-methionine"), ("E00671", "L-arginine"),
        ("E00672", "L-cysteine"), ("E00673", "L-phenylalanine"), ("E00674", "L-proline"))},
    "E00667": ("not_stated", "L-(+)", "", 'cache/elsevier XML: named only "tartaric acid (TA)" (5 mentions, none with a descriptor); no supplier line found'),
    **{k: ("not_stated", n, "", "screening dataset (10.4121/...): compounds are listed by name only; the name has no descriptor")
       for k, n in (("E01684", ""), ("E01685", ""), ("E01686", ""), ("E01688", ""), ("E01689", ""), ("E01690", "E"))},
}

# after the independent check of 45 answers and the look into the provenance of the rows
DECISIONS.update({
    "E01136": ("labels", {"b9": "Z"}, "paper (text)",
               'the paper names the compound "3-(4-((Z)-indolin-3-ylideneamino)phenylimino)indolin-2-one": one C=N is Z, '
               "the other has no descriptor; the reading agent had built the E isomer (found by the check). The name is "
               "also at odds with the synthesis (o-phenylenediamine, two isatin units)"),
    "E01164": ("revert", "", "",
               "eq. (1) draws both ring-fusion hydrogens on wedges: the cis fusion, a relative configuration only; made by "
               "thermal cyclisation of an achiral aniline, no chiral reagent"),
    "E00884": ("ref", STREPTOMYCIN, "paper (trivial_name)",
               "streptomycin, one stereoisomer: PubChem record of the name (InChIKey UCSJYZPVAKXKNQ-HZYVHMACSA-N), the "
               "guanidines written as in the dataset"),
    "E00641": ("not_stated", "", "",
               'Table 3 lists the compound by name only ("2,3-Dimercapto-1-propanole", 0,05M); the table is not in the text '
               "layer of the PDF, which is why the reading agent did not find it"),
})

# entries left open (status unclear in the data): (category, note)
FOLLOWUPS = {
    "E00034": ("known: not a valid value", "the compound is not in the paper of this DOI (a photocatalysis paper): wrong DOI in the dataset"),
    "E00082": ("known: not a valid value", "the dataset structure (caffeic acid) is not the compound of the paper's row (no double bond there)"),
    "E00712": ("known: not a valid value", "glutamic acid is not in this paper; the row belongs to 10.1016/j.electacta.2011.04.031"),
    "E00841": ("known: not a valid value", "the compound is not in the paper of this DOI (a paper on hexamethylenetetramine)"),
    "E00842": ("known: not a valid value", "the compound is not in the paper of this DOI (a paper on hexamethylenetetramine)"),
    "E00997": ("known: not a valid value", "the compound does not occur in the paper; the SMILES also has an aminal carbon unlike a 4H-pyran"),
    "E01045": ("known: not a valid value", "the dataset structure is not the aminothiazole the paper names"),
    "E01386": ("known: paper_inconsistent", "the paper's drawing contradicts its name (meta/ortho, a missing methyl)"),
    "E01387": ("known: paper_inconsistent", "the paper's drawing contradicts its name (meta/ortho, a missing methyl)"),
    "E00635": ("chemist", "quinic acid: the structure is PubChem's record of the name, which itself leaves two ring centres open; two isomers are possible"),
    "E00680": ("chemist", "quinic acid: the structure is PubChem's record of the name, which itself leaves two ring centres open; two isomers are possible"),
    "E00677": ("chemist", "D-pinitol: the structure is PubChem's record of the name, which itself leaves two ring centres open; two isomers are possible"),
    "E00143": ("chemist", "3-oxocostusic acid: one natural stereoisomer; candidates PubChem CID 11054003 (pterodonoic acid) and 163016097"),
    "E00307": ("chemist", "isocostic acid (alpha-costic acid), drawn with wedges; candidates PubChem CID 168796, 89043384"),
    "E00308": ("chemist", "isocostic acid (alpha-costic acid), drawn with wedges; candidates PubChem CID 168796, 89043384"),
    "E00441": ("chemist", "ervatinine: a natural alkaloid, no PubChem record with this connectivity"),
    "E01103": ("chemist", "sugar centres from D-glucose, two new CH(SO3Na) centres: nothing assigned (the reading agent's 'racemic by synthesis' does not hold for the sugar part)"),
    "E01104": ("chemist", "sugar centres from sucrose, two new CH(SO3Na) centres: nothing assigned (the reading agent's 'racemic by synthesis' does not hold for the sugar part)"),
    "E00209": ("chemist", "dehydroabietic acid amide: the drawing seems to differ from natural dehydroabietic acid"),
    "E00210": ("chemist", "dehydroabietic acid amide: the drawing seems to differ from natural dehydroabietic acid"),
    "E00215": ("chemist", "wedges at two of three epoxide centres in the drawing, made from epichlorohydrin of unstated configuration"),
    "E00455": ("chemist", "chair drawing with four centres (Fig. 1, p. 5); ten PubChem records with this connectivity"),
    "E00578": ("known: paper_inconsistent", "the paper says L-threonine in the text and (2R) in the names; C3 has no descriptor"),
    "E00579": ("known: paper_inconsistent", "the paper says L-threonine in the text and (2R) in the names; C3 has no descriptor"),
    "E00580": ("known: paper_inconsistent", "the paper says L-threonine in the text and (2R) in the names; C3 has no descriptor"),
    "E00581": ("known: paper_inconsistent", "the paper says L-threonine in the text and (2R) in the names; C3 has no descriptor"),
    "E00582": ("known: paper_inconsistent", "the paper says L-threonine in the text and (2R) in the names; C3 has no descriptor"),
    "E00625": ("chemist", "chitosan drawn as a polymer in a chair form: 45 open centres of the fragment"),
    "E00626": ("chemist", "alginic acid drawn as a polymer: 10 open centres of the fragment"),
    "E00638": ("chemist", "dextran drawn as a polymer: 14 open centres of the fragment"),
    "E00632": ("chemist", "tartaric acid drawn with hashed bonds at both centres, no descriptor in the name"),
    "E00749": ("chemist", "konjac glucomannan fragment: one open centre (C4 of the reducing-end ring)"),
    "E01211": ("chemist", "trimebutine: the INN is the racemate, the paper's drawing shows one enantiomer"),
    "E01263": ("chemist", "osazone drawn as a Fischer projection with three centres"),
    "E01264": ("chemist", "osazone drawn as a Fischer projection with three centres"),
    "E01265": ("chemist", "osazone drawn as a Fischer projection with three centres"),
    "E01266": ("chemist", "osazone drawn as a Fischer projection with three centres"),
    "E01260": ("chemist", "C=N set to E by the convention; the paper's drawing looks Z (aryl and alpha carbon on the same side)"),
    "E01261": ("chemist", "C=N set to E by the convention; the paper's drawing looks Z (aryl and alpha carbon on the same side)"),
    "E00053": ("no source read", "Horner & Meisel 1978 (part with DOI ...0803): only page images in the cache, not read"),
    "E00054": ("no source read", "Horner & Meisel 1978 (part with DOI ...0803): only page images in the cache, not read"),
}


def main():
    e = R.load()
    for c in ("natural_form", "racemic_by_synthesis", "agent_comment", "convention_check", "verdict", "by_hand"):
        if c not in e.columns:
            e[c] = ""
    idx = {x: i for i, x in enumerate(e.entry)}
    # phytic acid that an agent left as not_stated with the remark "myo": the same decision as for the others
    for r in e.itertuples():
        if r.verdict == "not_stated" and r.natural_form.lower().startswith("myo") and "hytic" in r.name and not r.by_hand:
            DECISIONS[r.entry] = ("ref", MYO, "paper (trivial_name)", PHYTIC)
            e.at[idx[r.entry], "not_stated"] = ""
    done = failed = 0
    for ent, (action, arg, basis, evidence) in DECISIONS.items():
        i = idx[ent]
        if e.at[i, "by_hand"]:
            continue
        smi = e.at[i, "smiles_now"]
        new = None
        if action == "cid":
            ref = next((s for cid, _, s in same_connectivity(smi) if cid == arg), None)
            new, why = L.transfer(smi, ref) if ref else (None, "record not found")
        elif action == "ref":
            new, why = L.transfer(smi, arg)
        elif action == "analogue":
            other, a, b = arg
            src = e.at[idx[other], "smiles_now"]
            assert src.count(a) == 1, (ent, src)
            new, why = L.transfer(smi, src.replace(a, b))
        elif action == "name":
            for src in ("OPSIN", "PubChem"):
                ref, why = L.resolve_name(arg, source=src)
                if ref:
                    new, why = L.transfer(smi, ref)
                    if new:
                        break
        elif action == "labels":
            iso, why = L.isomers(e.at[i, "canonical_SMILES"], which=set(arg), cap=4096)
            hit = [s for s, lab in iso or [] if all(lab.get(k) == v for k, v in arg.items())]
            new, why = (hit[0], "") if len(hit) == 1 else (None, f"{len(hit)} isomers with these labels")
        elif action == "revert":
            e.at[i, "smiles_now"] = e.at[i, "canonical_SMILES"]
            e.at[i, "basis"] = ""
            e.at[i, "not_stated"] = "1"
            e.at[i, "racemic_by_synthesis"] = "True"
            e.at[i, "verdict"] = "not_stated"
        if action == "labels":
            e.at[i, "basis"] = ""
        if action in ("cid", "ref", "analogue", "name", "labels"):
            if not new:
                print("FAILED", ent, action, arg if not isinstance(arg, str) or len(arg) < 30 else arg[:30], "|", why)
                failed += 1
                continue
            e.at[i, "smiles_now"] = new
            e.at[i, "verdict"] = "stated"
            left = L.elements(new)
            if left[1] + left[3]:
                if R.only_anomers_open(new):
                    e.at[i, "mixture"] = "1"
                    basis += " | anomers: the open centre is the hemiacetal carbon of a reducing sugar, both forms in solution"
                else:
                    e.at[i, "not_stated"] = "1"
        elif action == "mixture":
            e.at[i, "mixture"] = arg
            e.at[i, "verdict"] = "mixture"
        elif action == "not_stated":
            e.at[i, "not_stated"] = "1"
            e.at[i, "natural_form"] = arg
            e.at[i, "verdict"] = "not_stated"
        if basis:
            e.at[i, "basis"] = R.add_basis(e.at[i, "basis"], basis)
        e.at[i, "evidence"] = evidence
        e.at[i, "by_hand"] = "Fable 2026-12-02"
        done += 1
    L.save_cache()
    R.save(e)
    print("decisions applied:", done, "| failed:", failed)

    e["final"] = [R.final_status(r) for r in e.itertuples()]
    rows = []
    for r in e.itertuples():
        cat, note = FOLLOWUPS.get(r.entry, ("", ""))
        if not cat and r.final in R.OPEN:
            cat = "no DOI" if not r.DOI else "open"
            note = "ExCorr 1 row without a DOI: no paper to read" if not r.DOI else (r.agent_comment or r.evidence)
        if cat:
            rows.append({"entry": r.entry, "category": cat, "stereo_status": r.final, "rows": r.rows, "doi": r.DOI,
                         "name": r.name, "smiles": r.smiles_now, "note": note, "agent_comment": r.agent_comment})
    import pandas as pd
    f = pd.DataFrame(rows).sort_values(["category", "doi"])
    f.to_csv(HERE / "stereo_followups.csv", index=False, lineterminator="\n")
    print(f.groupby("category").agg(entries=("entry", "size"), rows=("rows", lambda s: s.astype(int).sum())).to_string())


if __name__ == "__main__":
    main()

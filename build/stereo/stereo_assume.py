"""Assumptions for entries whose paper states no configuration: "assumed" is set wherever one isomer
is probably the right or the clearly more frequent one, so that the information helps the training of a model.

    python stereo_assume.py            apply to stereo_entries.csv (run after stereo_manual.py); running twice changes nothing

Rules, in this order, for entries that are not closed and for which the paper states no mixture:
  A1  racemic by synthesis (recorded by the reading agent): the centres stay open, mixture = "assumed"
  A2  the natural form the reading agent recorded: L for amino acids and their derivatives, D for sugars, the usual
      form of a named natural product; R/S/E/Z where the agent gave the label
  A3  the same natural forms where the agent recorded none: the name is an amino acid or a named natural product
      (tartaric acid, gluconate, menthol, ...) and the reference has the connectivity of the dataset structure
  A4  open double bonds: the larger substituents on opposite sides; an isolated CH=CH inside an alkyl chain (fatty
      chains) is cis. Not applied where a ring holds both substituents of one end, where the two substituents of one
      end are of similar size, or to a hydrazone or oxime carbon that carries a carbonyl group (a hydrogen bond can
      favour the other form)
  A5  the same connectivity occurs elsewhere in the dataset with exactly one configuration that a paper or a name
      gives: that configuration
Every assignment gets a basis that starts with "assumed:".
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import pandas as pd  # noqa: E402
from rdkit import Chem  # noqa: E402

import stereo_lib as L  # noqa: E402
import stereo_resolve as R  # noqa: E402
import stereo_run  # noqa: E402

AMINO = ["alanine", "arginine", "asparagine", "aspartic acid", "cysteine", "cystine", "glutamic acid", "glutamine",
         "histidine", "isoleucine", "leucine", "lysine", "methionine", "phenylalanine", "proline", "serine", "threonine",
         "tryptophan", "tyrosine", "valine", "ornithine", "citrulline", "homocysteine", "penicillamine", "glutathione",
         "carnosine", "ascorbic acid"]
# not in the list: malic acid and lactic acid. Malic acid without a descriptor is mostly
# the synthetic racemate (PRESUMED_RACEMIC); for lactic acid neither form is clearly the usual one, it stays open.
NATURAL = [(r"tartar|tartrate", "L-(+)-tartaric acid"), (r"menthol", "(-)-menthol"), (r"glucon", "D-gluconic acid"),
           (r"glucosamine", "D-glucosamine"), (r"\bglucose", "D-glucose"), (r"inositol", "myo-inositol"),
           (r"tannic", "tannic acid"), (r"ascorb", "L-ascorbic acid"), (r"perillaldehyde", "(S)-perillaldehyde")]
L_ALPHA = Chem.MolFromSmarts("[#7][C@@H]([CX4,c])[CX3]=[OX1]")       # an L-alpha-amino acid unit
ALPHA = Chem.MolFromSmarts("[#7][CX4H1]([CX4,c])[CX3]=[OX1]")
BY_HAND = {   # entry: (reference SMILES, basis)
    "E00635": ("O=C(O)[C@@]1(O)C[C@@H](O)[C@H](O)[C@H](O)C1",
               "assumed: natural (-)-quinic acid, (1S,3R,4S,5R); the dataset gives 3R,5R"),
    "E00680": ("O=C(O)[C@@]1(O)C[C@@H](O)[C@H](O)[C@H](O)C1",
               "assumed: natural (-)-quinic acid, (1S,3R,4S,5R); the dataset gives 3R,5R"),
}
RACEMIC_DRUG = {  # entries whose paper draws one form of a drug whose INN names a mixture: entry -> basis
    "E00267": "name: hydroxychloroquine is the INN of the racemate (the paper's drawing shows one enantiomer)",
    "E01211": "name: trimebutine is the INN of the racemate (the paper's drawing shows one enantiomer)",
    # the reading agent's "mixture of diastereomers" is not in the paper, whose
    # drawing has hashed bonds at two centres; the mixture follows from the name
    "E01330": "name: itraconazole is the INN of a mixture of four stereoisomers (the paper's drawing has hashed bonds at two centres)",
}
# compounds sold as the racemate where no form is named. They are taken as a mixture,
# the centres stay open. entry -> basis
_SOLD = "assumed: sold as the racemate where no form is named"
PRESUMED_RACEMIC = {
    "E00085": _SOLD + " (malic acid)", "E00637": _SOLD + " (malic acid)", "E00661": _SOLD + " (malic acid)",
    "E01363": _SOLD + ' (amide of lipoic acid; the paper names the supplier\'s "thioctic acid" without a descriptor)',
    "E00066": _SOLD + " (isoborneol, made from camphene)",
}
# the reading agent recorded "racemic by synthesis" although its own comment says that the
# sugar centres come from D-glucose and sucrose; only the two CH(SO3Na) centres are new. Nothing is assumed.
NOT_RACEMIC = {"E01103", "E01104"}
ANOMERS = "anomers: the open centre is the hemiacetal carbon of a reducing sugar, both forms in solution"


def by_reference(smiles, names):
    for n in names:
        for src in ("OPSIN", "PubChem"):
            ref, _ = L.resolve_name(n, source=src)
            if ref:
                new, _ = L.transfer(smiles, ref)
                if new:
                    return new, n
    return None, ""


def by_labels(smiles, letter):
    m = Chem.MolFromSmiles(smiles)
    e = L.open_elements(m)
    if any(i is None for i in e["centres_open"]):
        return None
    ids = [f"c{i}" for i in e["centres_open"]] if letter in "RS" else [f"b{i}" for i in e["bonds_open"]]
    if not ids:
        return None
    iso, _ = L.isomers(smiles, which=set(ids), cap=1024)
    hit = [s for s, lab in iso or [] if all(lab.get(k) == letter for k in ids)]
    return hit[0] if len(hit) == 1 else None


def l_alpha(smiles):
    """Set the open alpha carbons of amino-acid units to L. Returns the new SMILES or None."""
    m = Chem.MolFromSmiles(smiles)
    e = L.open_elements(m)
    alphas = {mt[1] for mt in m.GetSubstructMatches(ALPHA)}
    todo = [i for i in e["centres_open"] if i in alphas]
    if not todo:
        return None
    w = Chem.Mol(m)
    for i in todo:
        ok = False
        for tag in (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW):
            w.GetAtomWithIdx(i).SetChiralTag(tag)
            t = Chem.MolFromSmiles(Chem.MolToSmiles(w))
            # the atom is L if an L pattern sits on it: compare the number of L units before and after
            if t is not None and len(t.GetSubstructMatches(L_ALPHA, useChirality=True)) > \
                    len(Chem.MolFromSmiles(Chem.MolToSmiles(_without(w, i))).GetSubstructMatches(L_ALPHA, useChirality=True)):
                ok = True
                break
        if not ok:
            w.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    out = Chem.MolToSmiles(w)
    return out if L.more_assigned(smiles, out) else None


def _without(w, i):
    x = Chem.Mol(w)
    x.GetAtomWithIdx(i).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    return x


# ---- A4: double bonds -----------------------------------------------------------------------------------------

def _branch(m, start, block):
    """Heavy atoms reachable from start without passing through the atoms in block; None if the walk meets `stop`."""
    seen, todo = {start}, [start]
    while todo:
        a = todo.pop()
        for n in m.GetAtomWithIdx(a).GetNeighbors():
            j = n.GetIdx()
            if j in block or j in seen:
                continue
            seen.add(j)
            todo.append(j)
    return seen


def _big(m, a, other):
    """The larger substituent of a double-bond end (atom index), or None if it cannot be told."""
    subs = [n.GetIdx() for n in a.GetNeighbors() if n.GetIdx() != other.GetIdx()]
    if len(subs) == 1:
        return subs[0], True
    if len(subs) != 2:
        return None, False
    br = [_branch(m, s, {a.GetIdx(), other.GetIdx()}) for s in subs]
    if subs[1] in br[0]:
        return None, False                              # a ring holds both substituents
    n0, n1 = len(br[0]), len(br[1])
    if min(n0, n1) > 2 or max(n0, n1) < 5:
        return None, False                              # no small partner, or both small
    return (subs[0] if n0 > n1 else subs[1]), False


def bonds_by_size(smiles, ene=False):
    """(new SMILES, text) with the open double bonds set by the size rule, or (None, why). ene: the chain is that of
    an alkenylsuccinic acid (ene reaction of an olefin with maleic anhydride, mainly the trans double bond), so the
    cis rule for fatty chains does not apply."""
    m = Chem.MolFromSmiles(smiles)
    e = L.open_elements(m)
    if not e["bonds_open"]:
        return None, ""
    w = Chem.Mol(m)
    done = []
    for bi in e["bonds_open"]:
        b = w.GetBondWithIdx(bi)
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        g1, single1 = _big(w, a1, a2)
        g2, single2 = _big(w, a2, a1)
        if g1 is None or g2 is None:
            continue
        sym = sorted((a1.GetSymbol(), a2.GetSymbol()))
        fatty = (sym == ["C", "C"] and single1 and single2
                 and all(w.GetAtomWithIdx(g).GetSymbol() == "C" and w.GetAtomWithIdx(g).GetHybridization() == Chem.HybridizationType.SP3
                         and not w.GetAtomWithIdx(g).IsInRing() for g in (g1, g2))
                 and all(len(_branch(w, g, {a1.GetIdx(), a2.GetIdx()})) >= 3 for g in (g1, g2)))
        if sym == ["C", "N"]:
            c, n = (a1, a2) if a1.GetSymbol() == "C" else (a2, a1)
            hetero = [x for x in n.GetNeighbors() if x.GetIdx() != c.GetIdx() and x.GetSymbol() in ("N", "O")]
            carbonyl = any(any(bb.GetBondTypeAsDouble() == 2.0 and bb.GetOtherAtom(x).GetSymbol() in ("O", "S")
                               for bb in x.GetBonds()) for x in c.GetNeighbors() if x.GetIdx() != n.GetIdx())
            if hetero and carbonyl and c.GetTotalNumHs() == 0:
                continue                                # hydrazone or oxime next to a carbonyl: not assumed
        b.SetStereoAtoms(g1, g2)
        b.SetStereo(Chem.BondStereo.STEREOCIS if fatty and not ene else Chem.BondStereo.STEREOTRANS)
        done.append(("trans in an alkenylsuccinic chain (ene reaction)" if fatty and ene else
                     "cis in an alkyl chain" if fatty else "larger groups trans") + f" ({'='.join(sym)})")
    if not done:
        return None, "no bond the rule covers"
    Chem.SetDoubleBondNeighborDirections(w)
    out = Chem.MolToSmiles(w)
    if Chem.MolFromSmiles(out) is None or not L.more_assigned(smiles, out):
        return None, "the bonds could not be written"
    kinds = sorted(set(done))
    return out, "; ".join(f"{done.count(k)} x {k}" for k in kinds)


# ---- main -----------------------------------------------------------------------------------------------------

def main():
    e = R.load()
    for c in ("natural_form", "racemic_by_synthesis", "agent_comment", "convention_check", "verdict", "by_hand", "assumed"):
        if c not in e.columns:
            e[c] = ""
    idx = {x: i for i, x in enumerate(e.entry)}
    count = dict.fromkeys(("A1 racemic by synthesis", "A2 natural form", "A3 natural form by the name", "A4 double bonds",
                           "A5 same compound elsewhere", "by hand", "racemic drug", "presumed racemic"), 0)

    def put(i, new, basis):
        e.at[i, "smiles_now"] = new
        e.at[i, "basis"] = R.add_basis(e.at[i, "basis"], basis)
        e.at[i, "assumed"] = "1"
        # a reducing sugar whose anomeric carbon alone is left open: a mixture of the anomers, as in the convention
        # step and in stereo_manual.py
        if e.at[i, "mixture"] == "" and R.only_anomers_open(new):
            e.at[i, "mixture"], e.at[i, "not_stated"] = "1", ""
            e.at[i, "basis"] = R.add_basis(e.at[i, "basis"], ANOMERS)

    def open_now(i):
        r = e.loc[i]
        return R.final_status(r) in ("not_stated", "unclear", "partly_specified") and r.mixture in ("", "assumed")

    # drugs sold as racemates whose paper shows a stock drawing of one enantiomer
    for ent, basis in RACEMIC_DRUG.items():
        i = idx[ent]
        if "INN" in e.at[i, "basis"]:
            continue
        e.at[i, "smiles_now"] = e.at[i, "canonical_SMILES"]
        e.at[i, "basis"] = basis
        e.at[i, "mixture"], e.at[i, "not_stated"], e.at[i, "verdict"] = "1", "", "mixture"
        count["racemic drug"] += 1
    for ent, basis in PRESUMED_RACEMIC.items():
        i = idx[ent]
        if e.at[i, "mixture"] == "assumed":
            continue
        assert open_now(i) and e.at[i, "smiles_now"] == e.at[i, "canonical_SMILES"], ent
        e.at[i, "mixture"] = "assumed"
        e.at[i, "basis"] = R.add_basis(e.at[i, "basis"], basis)
        count["presumed racemic"] += 1
    for ent, (ref, basis) in BY_HAND.items():
        i = idx[ent]
        if e.at[i, "assumed"]:
            continue
        new, why = L.transfer(e.at[i, "smiles_now"], ref)
        if new:
            put(i, new, basis)
            count["by hand"] += 1
        else:
            print("BY_HAND failed", ent, why)

    # A1
    for i in e.index:
        if e.at[i, "entry"] in NOT_RACEMIC:
            continue
        if e.at[i, "racemic_by_synthesis"] == "True" and e.at[i, "mixture"] == "" and open_now(i):
            e.at[i, "mixture"] = "assumed"
            e.at[i, "basis"] = R.add_basis(e.at[i, "basis"], "assumed: racemic, made from achiral starting materials without a chiral reagent")
            count["A1 racemic by synthesis"] += 1

    # A2
    for i in e.index:
        nf = e.at[i, "natural_form"].strip()
        if not nf or not open_now(i) or e.at[i, "mixture"] == "assumed":
            continue
        name, smi = e.at[i, "name"], e.at[i, "smiles_now"]
        new, how = None, ""
        first = re.split(r"[\s(,;]", nf)[0]
        if first in ("R", "S", "E", "Z"):
            new, how = by_labels(smi, first), f"the usual form ({first})"
        else:
            cands = [ref for pat, ref in NATURAL if re.search(pat, name, re.I)]
            if nf.startswith("L"):
                low = name.lower()
                for w in AMINO:
                    if w in low:
                        cands.append("L-" + w)
                        for c in stereo_run.plain_candidates(name):
                            j = c.lower().find(w)
                            cands.append(c[:j] + "L-" + c[j:])
            new, used = by_reference(smi, cands)
            how = f'the natural form, "{used}"' if new else ""
            if not new and nf.startswith("L"):
                new, how = l_alpha(smi), "L at the alpha carbon of the amino-acid unit"
        if new:
            put(i, new, "assumed: " + how)
            count["A2 natural form"] += 1
    L.save_cache()

    # A3: the same natural forms where the reading agent recorded none (an amino acid or a named natural product)
    for i in e.index:
        if not open_now(i) or e.at[i, "mixture"] == "assumed" or not e.at[i, "name"] or e.at[i, "natural_form"].strip():
            continue
        name, smi = e.at[i, "name"], e.at[i, "smiles_now"]
        if L.elements(smi)[1] == 0:
            continue
        cands = [ref for pat, ref in NATURAL if re.search(pat, name, re.I)]
        low = name.lower()
        for w in AMINO:
            if w in low:
                cands.append("L-" + w)
        new, used = by_reference(smi, cands)
        if new:
            put(i, new, f'assumed: the natural form, "{used}"')
            count["A3 natural form by the name"] += 1
    L.save_cache()

    # A4
    cache = {}
    for i in e.index:
        r = e.loc[i]
        if R.final_status(r) not in ("not_stated", "unclear", "partly_specified") or r.mixture == "all":
            continue
        s = (r.smiles_now, bool(re.search("succin", str(r["name"]), re.I)))
        if s not in cache:
            cache[s] = bonds_by_size(*s)
        new, what = cache[s]
        if new:
            put(i, new, "assumed: " + what)
            count["A4 double bonds"] += 1

    # A5
    forms = {}
    st = pd.read_csv(HERE / "stereo_structures_v2_0.csv", keep_default_na=False)
    for s in st[st.stereo_status == "specified"].canonical_SMILES:
        forms.setdefault(L.strip(s), set()).add(s)
    e["_f"] = [R.final_status(r) for r in e.itertuples()]
    for r in e[(e["_f"] == "specified")].itertuples():
        forms.setdefault(L.strip(r.smiles_now), set()).add(r.smiles_now)
    mixed = {L.strip(s) for s in e[e.mixture.isin(["1", "all"])].canonical_SMILES}
    for i in e.index:
        if not open_now(i) or e.at[i, "mixture"] == "assumed":
            continue
        smi = e.at[i, "smiles_now"]
        k = L.strip(smi)
        if k in mixed or len(forms.get(k, ())) != 1:
            continue
        ref = next(iter(forms[k]))
        new, _ = L.transfer(smi, ref)
        if new:
            put(i, new, "assumed: the configuration this compound has elsewhere in the dataset")
            count["A5 same compound elsewhere"] += 1
    e = e.drop(columns=["_f"])
    R.save(e)
    for k, v in count.items():
        print(f"{k}: {v} entries")


if __name__ == "__main__":
    main()

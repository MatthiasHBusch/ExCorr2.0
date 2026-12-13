"""Shared functions of the stereo work on ExCorr 2.0: which stereo elements a structure has, its stereoisomers with
their CIP labels, a name turned into a structure (OPSIN, PubChem), and the transfer of a configuration onto the
structure of the dataset. The rules for what counts are described in stereo_flags.py.
"""
import json
import re
import time
import urllib.parse
from collections import Counter
from itertools import product
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdCIPLabeler
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions

RDLogger.DisableLog("rdApp.*")
HERE = Path(__file__).resolve().parent
WORK = HERE.parent / "cache" / "stereo"            # working folder: lookups, page images, text of the papers

# a configuration written in a name
CONFIG = re.compile(
    r"\((?:\d*[a-z]?[RSEZ]\*?,?\s*)+\)"            # (R), (2S,3R), (E), (1E,2Z)
    r"|(?<![A-Za-z])(?:cis|trans|syn|anti|endo|exo|meso)-"
    r"|(?<![A-Za-z])[DL]-(?=[A-Za-z(])"            # D-glucose, L-(+)-...
    r"|\([+−–-]\)-"                      # (+)-, (-)-
    r"|(?<![A-Za-z])[EZ]-(?=[A-Za-z0-9(])")
RACEMIC = re.compile(r"(?<![A-Za-z])DL-|(?<![A-Za-z])rac-|\(±\)|\(\+/-\)|\(RS\)|racem", re.I)


def name_hint(name):
    if not isinstance(name, str) or not name:
        return ""
    if RACEMIC.search(name):
        return "racemic_or_mixture"
    if CONFIG.search(name):
        return "configuration"
    return ""


# ---- perception -------------------------------------------------------------------------------------------

def _layer(inchi, prefix):
    """Items of one stereo layer of an InChI, per component (multipliers such as 2* written out)."""
    for seg in inchi.split("/")[2:]:
        if seg[:1] == prefix:
            out = []
            for part in seg[1:].split(";"):
                mult = re.match(r"(\d+)\*(.*)$", part)
                n, body = (int(mult.group(1)), mult.group(2)) if mult else (1, part)
                out += [[x for x in body.split(",") if x]] * n
            return out
    return []


def _cage_single_form(m):
    """True if a ring cage leaves only one arrangement for the centres InChI lists as undefined
    (1-adamantyl, the bridgeheads of an anthracene adduct). Tested by building every assignment in 3D."""
    ri = m.GetRingInfo()
    if not any(ri.NumAtomRings(a.GetIdx()) >= 3 for a in m.GetAtoms()) or m.GetNumHeavyAtoms() > 60:
        return False
    iso = list(EnumerateStereoisomers(m, options=StereoEnumerationOptions(unique=True, onlyUnassigned=True, maxIsomers=17)))
    if len(iso) > 16:
        return False
    keys = set()
    for x in iso:
        xh = Chem.AddHs(x)
        if AllChem.EmbedMolecule(xh, maxAttempts=30, randomSeed=11, useRandomCoords=True) < 0:
            continue
        Chem.AssignStereochemistryFrom3D(xh)
        k = Chem.MolToInchi(Chem.RemoveHs(xh))
        keys.add("/".join(s for s in k.split("/") if s[:1] not in "b"))      # the centres only
    return len(keys) == 1


def _centres(m):
    """Tetrahedral centres as InChI lists them: (atom indices, unassigned atom indices), or None without an InChI.
    An index is None where the atom could not be mapped back."""
    inchi, aux = Chem.MolToInchiAndAuxInfo(m, options="/SUU")
    if not inchi:
        return None
    nmap = []
    for seg in aux.split("/"):
        if seg.startswith("N:"):
            nmap = [[int(v) for v in comp.split(",") if v] for comp in seg[2:].split(";")]
            break
    every, un = [], []
    for ci, items in enumerate(_layer(inchi, "t")):
        for it in items:
            try:
                idx = nmap[ci][int(it[:-1]) - 1] - 1
                m.GetAtomWithIdx(idx)
            except (IndexError, ValueError, RuntimeError):
                idx = None
            every.append(idx)
            if it[-1] in "?u":
                un.append(idx)
    return every, un


def _centres_rdkit(m):
    """Fallback where InChI gives nothing (dative bonds): RDKit's tetrahedral centres on non-metals."""
    every, un = [], []
    for s in Chem.FindPotentialStereo(m, cleanIt=False, flagPossible=True):
        if s.type != Chem.StereoType.Atom_Tetrahedral:
            continue
        if m.GetAtomWithIdx(s.centeredOn).GetSymbol() not in ("C", "N", "S", "P", "Si"):
            continue
        every.append(s.centeredOn)
        if s.specified != Chem.StereoSpecified.Specified:
            un.append(s.centeredOn)
    return every, un


def _bond_counts(m, b, rank):
    """Does an unassigned double bond that RDKit flags have two arrangements that can be told apart?"""
    if b.IsInRing():
        return False                               # macrocycles (porphyrins): the ring fixes it
    ends = (b.GetBeginAtom(), b.GetEndAtom())
    for a, o in (ends, ends[::-1]):
        if sum(1 for x in a.GetBonds() if x.GetBondTypeAsDouble() == 2.0) >= 2:
            return False                           # azide, isothiocyanate, allene
        subs = [x.GetIdx() for x in a.GetNeighbors() if x.GetIdx() != o.GetIdx()]
        if len(subs) == 2 and rank[subs[0]] == rank[subs[1]]:
            return False                           # two substituents of the same constitution
    sym = sorted(a.GetSymbol() for a in ends)
    if sym == ["C", "N"]:
        n, c = (ends[0], ends[1]) if ends[0].GetSymbol() == "N" else (ends[1], ends[0])
        if n.GetTotalNumHs() > 0:
            return False                           # C=N-H: the hydrogen exchanges
        if any(x.GetSymbol() in ("N", "O", "S") and x.GetTotalNumHs() > 0
               for x in c.GetNeighbors() if x.GetIdx() != n.GetIdx()):
            return False                           # amidine, guanidine, imidic acid: a tautomer moves the bond
    return True


def open_elements(m):
    """Stereo elements of a molecule: dict with the atom indices of the centres (all, open), the bond indices of
    the double bonds (all, open) and a note."""
    note = ""
    c = _centres(m)
    if c is None:
        c, note = _centres_rdkit(m), "no_inchi"
    every, un = c
    if un and _cage_single_form(m):
        every, un, note = [i for i in every if i not in un], [], "cage_single_form"
    rank = list(Chem.CanonicalRankAtoms(m, breakTies=False, includeChirality=False))
    bonds, bopen = [], []
    for s in Chem.FindPotentialStereo(m, cleanIt=False, flagPossible=True):
        if s.type != Chem.StereoType.Bond_Double:
            continue
        b = m.GetBondWithIdx(s.centeredOn)
        if s.specified == Chem.StereoSpecified.Specified:
            bonds.append(b.GetIdx())
        elif _bond_counts(m, b, rank):
            bonds.append(b.GetIdx())
            bopen.append(b.GetIdx())
    return {"centres": every, "centres_open": un, "bonds": bonds, "bonds_open": bopen, "note": note}


def bond_kind(m, bidx):
    b = m.GetBondWithIdx(bidx)
    return "=".join(sorted((b.GetBeginAtom().GetSymbol(), b.GetEndAtom().GetSymbol())))


def elements(smiles):
    """(centres, centres unassigned, bonds, bonds unassigned, kinds of the unassigned elements, note) or None."""
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return None
    e = open_elements(m)
    kinds = Counter()
    for i in e["centres_open"]:
        kinds["centre_" + (m.GetAtomWithIdx(i).GetSymbol() if i is not None else "?")] += 1
    for i in e["bonds_open"]:
        kinds[bond_kind(m, i)] += 1
    return (len(e["centres"]), len(e["centres_open"]), len(e["bonds"]), len(e["bonds_open"]),
            ";".join(f"{k}:{v}" for k, v in sorted(kinds.items())), e["note"])


def status(nc, ncu, nb, nbu):
    tot, un = nc + nb, ncu + nbu
    if tot == 0:
        return "none_possible"
    if un == 0:
        return "specified"
    return "unclear" if un == tot else "partly_specified"


def status_of(smiles):
    e = elements(smiles)
    return None if e is None else status(*e[:4])


# ---- stereoisomers ----------------------------------------------------------------------------------------

def _environment(m, idx, radius=2):
    env = {idx}
    for _ in range(radius):
        env |= {n.GetIdx() for i in list(env) for n in m.GetAtomWithIdx(i).GetNeighbors()}
    try:
        return Chem.MolFragmentToSmiles(m, atomsToUse=sorted(env), isomericSmiles=False)
    except Exception:
        return ""


def describe(m, e=None):
    """One line per open element: id (c<atom> or b<bond>), what it is and the atoms around it."""
    e = e or open_elements(m)
    out = []
    for i in e["centres_open"]:
        if i is None:
            out.append(("c?", "centre that could not be located"))
            continue
        a = m.GetAtomWithIdx(i)
        nb = ",".join(sorted(x.GetSymbol() for x in a.GetNeighbors())) + (",H" * a.GetTotalNumHs())
        out.append((f"c{i}", f"centre {a.GetSymbol()} bonded to ({nb}), in the fragment {_environment(m, i)}"))
    for i in e["bonds_open"]:
        b = m.GetBondWithIdx(i)
        out.append((f"b{i}", f"double bond {bond_kind(m, i)}, in the fragment {_bond_env(m, b)}"))
    return out


def _bond_env(m, b):
    env = {b.GetBeginAtomIdx(), b.GetEndAtomIdx()}
    for _ in range(2):
        env |= {n.GetIdx() for i in list(env) for n in m.GetAtomWithIdx(i).GetNeighbors()}
    try:
        return Chem.MolFragmentToSmiles(m, atomsToUse=sorted(env), isomericSmiles=False)
    except Exception:
        return ""


def _assign(m, centres, bonds, combo):
    w = Chem.Mol(m)
    for idx, v in zip(centres, combo[:len(centres)]):
        w.GetAtomWithIdx(idx).SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW if v else Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
    for bidx, v in zip(bonds, combo[len(centres):]):
        b = w.GetBondWithIdx(bidx)
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        n1 = [x.GetIdx() for x in a1.GetNeighbors() if x.GetIdx() != a2.GetIdx()]
        n2 = [x.GetIdx() for x in a2.GetNeighbors() if x.GetIdx() != a1.GetIdx()]
        if not n1 or not n2:
            continue
        b.SetStereoAtoms(n1[0], n2[0])
        b.SetStereo(Chem.BondStereo.STEREOCIS if v else Chem.BondStereo.STEREOTRANS)
    if bonds:
        # without the directions RDKit drops a configuration set in code when the molecule has several fragments
        Chem.SetDoubleBondNeighborDirections(w)
    return w


def _smiles(w):
    return Chem.MolToSmiles(w)


def labels(w, centres, bonds):
    """CIP labels of the given atoms and bonds of a molecule with assigned stereo: {id: R/S/E/Z/...}."""
    try:
        Chem.AssignStereochemistry(w, cleanIt=False, force=True)
        rdCIPLabeler.AssignCIPLabels(w)
    except Exception:
        pass
    out = {}
    for i in centres:
        a = w.GetAtomWithIdx(i)
        out[f"c{i}"] = a.GetProp("_CIPCode") if a.HasProp("_CIPCode") else "?"
    for i in bonds:
        b = w.GetBondWithIdx(i)
        out[f"b{i}"] = b.GetProp("_CIPCode") if b.HasProp("_CIPCode") else "?"
    return out


def isomers(smiles, cap=256, which=None):
    """Stereoisomers over the open elements of a structure (or over `which`, a subset of their ids).
    Returns (list of (isomeric SMILES, {id: label}), reason); the list is None if there are too many or an
    element cannot be located."""
    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return None, "the SMILES cannot be parsed"
    e = open_elements(m)
    if any(i is None for i in e["centres_open"]):
        return None, "a centre cannot be located"
    centres, bonds = list(e["centres_open"]), list(e["bonds_open"])
    if which is not None:
        centres = [i for i in centres if f"c{i}" in which]
        bonds = [i for i in bonds if f"b{i}" in which]
    n = len(centres) + len(bonds)
    if n == 0:
        return [], "nothing open"
    if 2 ** n > cap:
        return None, f"{n} open elements: too many to list (2^{n})"
    seen, out = set(), []
    for combo in product((0, 1), repeat=n):
        w = _assign(m, centres, bonds, combo)
        smi = _smiles(w)
        if not smi or smi in seen or Chem.MolFromSmiles(smi) is None:
            continue
        seen.add(smi)
        out.append((smi, labels(w, centres, bonds)))
    return out, ""


def strip(smiles_or_mol):
    """Canonical SMILES without any stereo."""
    m = Chem.MolFromSmiles(smiles_or_mol) if isinstance(smiles_or_mol, str) else Chem.Mol(smiles_or_mol)
    if m is None:
        return None
    Chem.RemoveStereochemistry(m)
    return Chem.MolToSmiles(m)


def same_connectivity(a, b):
    return strip(a) is not None and strip(a) == strip(b)


def more_assigned(old, new):
    """True if `new` is `old` with further elements assigned and none changed (checked through the isomers of
    `old` where they can be listed, through the counts otherwise)."""
    if not same_connectivity(old, new):
        return False
    eo, en = elements(old), elements(new)
    if en[1] + en[3] >= eo[1] + eo[3]:
        return False
    return True


# ---- names ------------------------------------------------------------------------------------------------

_CACHE = None
UA = {"User-Agent": "python-requests (name lookup)"}


def _read_cache():
    p = WORK / "name_cache.json"
    try:
        return json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}
    except Exception:
        return {}


def _cache():
    global _CACHE
    if _CACHE is None:
        _CACHE = _read_cache()
    return _CACHE


def save_cache():
    """Several processes may write: merge with what is on disk and replace the file in one step."""
    if _CACHE is None:
        return
    import os
    import tempfile
    WORK.mkdir(parents=True, exist_ok=True)
    merged = _read_cache()
    merged.update(_CACHE)
    fd, tmp = tempfile.mkstemp(dir=WORK, suffix=".tmp")
    with os.fdopen(fd, "w", encoding="utf-8") as f:
        json.dump(merged, f, ensure_ascii=False, indent=0)
    try:
        os.replace(tmp, WORK / "name_cache.json")
    except OSError:
        os.unlink(tmp)


def _get(url):
    import requests
    for attempt in range(3):
        try:
            r = requests.get(url, headers=UA, timeout=30)
            if r.status_code in (200, 400, 404):
                return r
        except Exception:
            pass
        time.sleep(1.5 * (attempt + 1))
    return None


def resolve_name(name, source="OPSIN"):
    """A name as a structure, from OPSIN or from PubChem: (SMILES, source) or (None, why)."""
    name = " ".join(name.split())
    c = _cache()
    if source == "OPSIN":
        k = "opsin:" + name
        if k not in c:
            r = _get("https://opsin.ch.cam.ac.uk/opsin/" + urllib.parse.quote(name, safe="") + ".json")
            if r is None:
                return None, "OPSIN not reachable"
            try:
                c[k] = r.json().get("smiles", "") if r.status_code == 200 else ""
            except Exception:
                c[k] = ""
            time.sleep(0.15)
        return (c[k], "OPSIN") if c[k] else (None, "OPSIN cannot read the name")
    k = "pubchem:" + name
    if k not in c:
        r = _get("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/" + urllib.parse.quote(name, safe="")
                 + "/property/IsomericSMILES,SMILES/JSON")
        if r is None:
            return None, "PubChem not reachable"
        smi = ""
        if r.status_code == 200:
            try:
                props = r.json()["PropertyTable"]["Properties"]
                if len({p.get("CID") for p in props}) == 1:
                    smi = props[0].get("IsomericSMILES") or props[0].get("SMILES") or ""
            except Exception:
                smi = ""
        c[k] = smi
        time.sleep(0.25)
    return (c[k], "PubChem") if c[k] else (None, "PubChem does not know the name")


def _key25(m):
    try:
        return Chem.MolToInchiKey(m)[:25]
    except Exception:
        return ""


def transfer(dataset_smiles, reference_smiles):
    """Put the configuration of a reference structure onto the structure of the dataset (which keeps its salt form
    and its charges). Returns (new SMILES, "") or (None, why)."""
    d = Chem.MolFromSmiles(dataset_smiles)
    r = Chem.MolFromSmiles(reference_smiles)
    if d is None or r is None:
        return None, "a SMILES cannot be parsed"
    dfr = list(Chem.GetMolFrags(d, asMols=True))
    rfr = [x for x in Chem.GetMolFrags(r, asMols=True) if status(*elements(Chem.MolToSmiles(x))[:4]) in ("specified", "partly_specified")]
    if not rfr:
        return None, "the reference carries no configuration"
    new, used = [], 0
    for f in dfr:
        fs = Chem.MolToSmiles(f)
        ef = elements(fs)
        if ef[1] + ef[3] == 0:
            new.append(fs)
            continue
        hit = None
        for x in rfr:
            if _key25(x)[:14] != _key25(f)[:14]:
                continue
            xs = Chem.MolToSmiles(x)
            if ef[0] - ef[1] + ef[2] - ef[3] == 0 and strip(f) == strip(x):
                hit = xs                                         # same form, nothing assigned before
                break
            iso, why = isomers(fs, cap=4096)
            if iso is None:
                return None, "same compound in another form, and " + why
            cand = [s for s, _ in iso if _key25(Chem.MolFromSmiles(s)) == _key25(x)]
            if len(cand) == 1:
                hit = cand[0]
                break
            return None, ("no isomer of the dataset structure equals the reference" if not cand
                          else "several isomers equal the reference (InChI does not tell them apart)")
        if hit is None:
            new.append(fs)
        else:
            new.append(hit)
            used += 1
    if not used:
        return None, "the reference is another compound (connectivity differs)"
    out = Chem.MolToSmiles(Chem.MolFromSmiles(".".join(new)))
    if not same_connectivity(out, dataset_smiles):
        return None, "the result is not the dataset structure"
    if not more_assigned(dataset_smiles, out):
        return None, "the reference assigns nothing that was open"
    return out, ""

"""Lenient rating of the entries of the Gong collection (count as an error only what is clearly
one; everything else is unclear or not verified).

    python -I -X utf8 tools/gong_lenient.py      statistics on release/v2_0/mendeley_rows_all.csv

`lenient(rows, inferred)` adds three columns to the table of entries (mendeley_rows.csv of the runs, as the build
joins them):

    outcome_lenient   right | wrong | not verified | unclear | out of scope | ...
    fields_lenient    the fields that still count as wrong
    lenient_dropped   the fields that no longer count, each with the reason

An entry that was `wrong` stays wrong only in the fields that are clear errors. A field stops counting when

- temperature: the paper states none for this value (the entry's number cannot be checked), or our own value is
  inferred (room temperature stored as 23.3 C, a temperature of another test of the paper) and the entry's number is
  within 5 C of it;
- duration: the paper states none for this value, or our own value is inferred (a time carried over from another
  test, a stabilisation time);
- method: the collection has four method labels. A label counts as wrong when it names one of weight loss,
  polarisation and impedance and the value was measured by a method of another kind. A combined label, an LPR, EFM
  or galvanostatic value under "Polarization curve" and a hydrogen-evolution value under "Weight loss" do not count;
  an impedance label on an EFM, noise or LPR value does;
- medium: the agent's note says a component was left out (a gas saturation, a co-solvent, a pH adjustment, a minor
  salt). A medium of another kind does count: a pore solution or cement extract, a second liquid phase, a culture
  medium;
- smiles: the largest fragments have the same constitution and one structure only lacks fragments of the other (a
  salt written without its counter-ion, another charge state, another stereo label). Two different counter-ions of
  two or more heavy atoms are two compounds;
- ie, conc, temperature, duration: the agent's note says the paper contradicts itself there;
- ie: the entry is a surface coverage (theta) taken as the efficiency (decision B2: unclear, not an error).

Not touched: not_in_paper, not_measured, not_corrosion, duplicate, compound, conc, substrate.

Further: the medium rule does not drop media of another kind (culture broth, produced water or an aqueous phase, gas
under pressure, humid air, oil or fuel, an oxidant, a buffer or base solution keep the medium field wrong); the
method rule counts impedance against EFM/noise/LPR and weight loss against LPR/EFM/noise/thermometric; the structure
rule compares all fragments and requires the same metals (active_metal); an inferred temperature or time of ours
does not make the entry wrong; the self-contradiction rule needs the paper as the subject; theta entries are
unclear. A CO2 or H2S saturation at ambient pressure left out counts as a component left out.
"""
import ast
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent.parent
NOT_STATED = re.compile(r"not (in the paper|printed|stated|given|named)|no (temperature|time|duration)|"
                        r"is not (in|printed|stated)|nowhere|other test|another test|stabili[sz]ation", re.I)
LEFT_OUT = re.compile(r"dropped|missing|omitted|left out|incomplete|only the|not mentioned|co-?solvent|saturat|"
                      r"component|lacks|without the|is missing", re.I)
# a medium of another kind, not a medium with a component left out
OTHER_MEDIUM = re.compile(r"pore|Ca\(OH\)2|calcium hydroxide|cement|concrete|mortar|toluene|kerosene|white spirit|"
                          r"diesel|oil phase|bacteri|\bSRB\b|culture|"
                          # a culture broth, a produced water or aqueous phase left
                          # out, a pressurised gas, humid air, an oil or fuel, an oxidant, a buffer or base solution
                          r"broth|nutrient|produced water|aqueous phase|\d\s*MPa|\d\s*bar\b|\bpsi\b|humid|\bRH\b|"
                          r"gasoline|\boil\b|Fe\(III\)|ferric|oxidant|buffer|base solution", re.I)
SELF = re.compile(r"paper contradicts itself|contradicted within the paper|inconsistent in the paper|"
                  r"the paper is inconsistent|paper (itself )?(prints|gives|states) both|text and (the )?table", re.I)
THETA = re.compile(r"\btheta\b|θ|surface coverage", re.I)
FAM_MD = {"polarization curve": "pol", "weight loss method": "wl", "electrochemical impedance spectroscopy": "eis"}
FAM_OURS = {"potentiodynamic polarization": "pol", "cyclic polarization": "pol", "linear polarization resistance": "lpr",
            "galvanostatic polarization": "galv", "electrochemical frequency modulation": "efm",
            "weight loss": "wl", "H2 evolution": "h2", "thermometric": "thermo", "impedance": "eis",
            "electrochemical noise": "en", "other": "", "": ""}
# what a label of the collection may cover without being another kind of measurement
COVERS = {"pol": {"pol", "lpr", "efm", "galv"}, "wl": {"wl", "h2"}, "eis": {"eis"}}
T_WINDOW = 5.0      # C: an entry's temperature this close to our inferred one is not an error


def frag_keys(smiles, cache={}):
    """(key of the largest fragment, keys of all fragments with two or more heavy atoms); each key is the first
    block of the InChIKey of the uncharged fragment. ('', frozenset()) if the SMILES does not parse."""
    if smiles in cache:
        return cache[smiles]
    from rdkit import Chem, RDLogger
    from rdkit.Chem.MolStandardize import rdMolStandardize
    RDLogger.DisableLog("rdApp.*")
    res = ("", frozenset())
    try:
        m = Chem.MolFromSmiles(smiles) if smiles else None
        if m is not None:
            un = rdMolStandardize.Uncharger()
            big = Chem.MolToInchiKey(un.uncharge(rdMolStandardize.LargestFragmentChooser().choose(m))).split("-")[0]
            keys = set()
            for f in Chem.GetMolFrags(m, asMols=True):
                if f.GetNumHeavyAtoms() >= 2:
                    keys.add(Chem.MolToInchiKey(un.uncharge(f)).split("-")[0])
            res = (big, frozenset(keys))
    except Exception:
        res = ("", frozenset())
    cache[smiles] = res
    return res


def same_parent(a, b):
    """True if the two structures differ at most by fragments one of them lacks (and by charge or stereo), and name
    the same metals other than the alkali metals (KMgCl3 is not KCl, a Zn complex
    is not its free ligand)."""
    (ka, fa), (kb, fb) = frag_keys(a), frag_keys(b)
    return bool(ka) and ka == kb and (fa <= fb or fb <= fa) and metals_of(a) == metals_of(b)


def metals_of(smiles, cache={}):
    """active_metal of a SMILES (tools/v2_harmonize.compound_identity)."""
    if smiles not in cache:
        from v2_harmonize import compound_identity
        cache[smiles] = compound_identity(smiles)[1]
    return cache[smiles]


def parent_key(smiles):
    """Constitution of the largest fragment, uncharged (kept for callers of the first version)."""
    return frag_keys(smiles)[0]


def fnum(s):
    """A temperature in C from our number or from the collection's text ('25 °C', '298 K', 'room temperature')."""
    s = str(s).strip()
    if re.search(r"room|ambient|\bRT\b", s, re.I):
        return 23.3
    m = re.search(r"-?\d+(\.\d+)?", s)
    if not m:
        return None
    v = float(m.group(0))
    return v - 273.15 if re.search(r"\d\s*K\b", s) and v > 200 else v


def inferred_map(fv):
    """{(slug, value id): set of inferred fields} from the final values of the runs."""
    out = {}
    for r in fv[fv.inferred.astype(str).str.len() > 2].itertuples():
        try:
            out[(r.slug, r.id)] = {i["field"] for i in ast.literal_eval(r.inferred)}
        except (ValueError, SyntaxError, TypeError, KeyError):
            pass
    return out


def lenient(rows, inferred=None):
    inferred = inferred or {}
    out, fl, why = [], [], []
    for r in rows.itertuples():
        if r.outcome != "wrong":
            out.append(r.outcome)
            fl.append("")
            why.append("")
            continue
        f = [x for x in r.fields.split(",") if x]
        drop = {}
        note = r.note or ""
        matched = bool(r.value)
        inf = inferred.get((r.slug, r.value), set()) if matched else set()
        for x in f:
            if x == "temperature":
                ours, theirs = fnum(r.checked_temperature_C), fnum(r.md_T)
                if (matched and not r.checked_temperature_C) or (not matched and NOT_STATED.search(note)) \
                        or (r.source == "derived" and not r.checked_temperature_C):
                    drop[x] = "the paper states no temperature for this value"
                elif matched and ours is not None and theirs is not None and abs(ours - theirs) <= T_WINDOW \
                        and ("temperature_C" in inf or abs(ours - 23.3) < 0.05):
                    drop[x] = "the paper prints no temperature for this value; ours is inferred and close to the entry's"
                elif SELF.search(note):
                    drop[x] = "the paper contradicts itself here"
            elif x == "duration":
                if (matched and not r.checked_duration_h) or (not matched and NOT_STATED.search(note)):
                    drop[x] = "the paper states no time for this value"
                elif matched and "duration_h" in inf:
                    drop[x] = "the paper prints no time for this value; ours is inferred"
                elif SELF.search(note):
                    drop[x] = "the paper contradicts itself here"
            elif x == "method":
                a = FAM_MD.get(r.md_method.strip().lower(), "")
                b = FAM_OURS.get(r.checked_method, "")
                if not (a and b and b not in COVERS[a]):
                    drop[x] = "label of another granularity, not another kind of measurement"
            elif x == "medium":
                if LEFT_OUT.search(note) and not OTHER_MEDIUM.search(note + " " + (r.checked_electrolyte or "")):
                    drop[x] = "a component of the medium left out"
            elif x == "smiles":
                if r.md_smiles and r.checked_smiles and same_parent(r.md_smiles, r.checked_smiles):
                    drop[x] = "same parent structure (salt form, charge or stereo label differs)"
            elif x == "ie":
                if THETA.search(note):
                    drop[x] = "a surface coverage taken as the efficiency (unclear, not counted)"
                elif SELF.search(note):
                    drop[x] = "the paper contradicts itself here"
            elif x == "conc" and SELF.search(note):
                drop[x] = "the paper contradicts itself here"
        left = [x for x in f if x not in drop]
        out.append("wrong" if left else "not verified")
        fl.append(",".join(left))
        why.append("; ".join(f"{k}: {v}" for k, v in drop.items()))
    return rows.assign(outcome_lenient=out, fields_lenient=fl, lenient_dropped=why)


def stats(m):
    L = [f"entries {len(m)}", f"as rated by the agents: {m.outcome.value_counts().to_dict()}",
         f"lenient: {m.outcome_lenient.value_counts().to_dict()}"]
    w0 = m[m.outcome == "wrong"].fields.str.split(",").explode().value_counts()
    w1 = m[m.outcome_lenient == "wrong"].fields_lenient.str.split(",").explode().value_counts()
    t = pd.DataFrame({"before": w0, "lenient": w1}).fillna(0).astype(int).sort_values("before", ascending=False)
    L.append(t.to_string())
    return "\n".join(L)


if __name__ == "__main__":
    mr = pd.read_csv(HERE / "release" / "v2_0" / "mendeley_rows_all.csv", dtype=str, keep_default_na=False)
    mr = mr.drop(columns=[c for c in ("outcome_lenient", "fields_lenient", "lenient_dropped") if c in mr.columns])
    fv = pd.concat([pd.read_csv(p, dtype=str, keep_default_na=False, usecols=["slug", "id", "inferred"]).assign(run=p.parent.name)
                    for p in sorted((HERE / "mendeley" / "opus").glob("*/final_values.csv"))], ignore_index=True)
    later = set(fv[fv.run != "b1-5"].slug)      # as in the build: a pilot paper checked again counts by the later run
    fv = fv[~((fv.run == "b1-5") & fv.slug.isin(later))]
    m = lenient(mr, inferred_map(fv))
    print(stats(m))
    d = m[(m.outcome == "wrong") & (m.outcome_lenient == "not verified")]
    print("\nturned 'not verified':", len(d))
    print(d.lenient_dropped.str.replace(r": [^;]*", "", regex=True).value_counts().head(15).to_string())
    if "--sample" in sys.argv:
        for r in m[m.lenient_dropped != ""].sample(25, random_state=1).itertuples():
            print(f"\n[{r.data_id}] {r.fields} -> {r.fields_lenient or '-'} | {r.lenient_dropped}\n   md_T {r.md_T} ours {r.checked_temperature_C}"
                  f" | md {r.md_method} ours {r.checked_method}\n   {r.note[:300]}")

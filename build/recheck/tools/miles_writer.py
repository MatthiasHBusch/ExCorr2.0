"""Column `MILES` of ExCorr 2.0: one MILES string per row, built only from the row's own columns.

MILES ("Material Input Line Entry System", Gupta et al., preprint doi 10.21203/rs.3.rs-10871829) is a line notation
for a material and a corrosion test. The authority on the format is the authors' package `milescoder` 0.1.3
(`models.py`, `converter.py`); this module writes the strings the way its `MILESCoder.encode` does: version prefix
`0.1A`, layers `L0ME/L1<metal>/L2.../L3.../L4...` joined by `/`, a layer without content left out, inside a layer the
fields in the order of the pydantic models, two-letter codes, text in double quotes, a true flag as the code alone,
a list of numbers with the code before every item (`PH7.0`), element compositions with the package's element codes
(one-letter symbols doubled: `Cc`, `Ss`, `Nn`, ...), compounds as `CN"name"SM"smiles"[molarity]`, surface
treatments as `AB"SiC"1200`. `miles_writer_test.py` checks this against the package.

Deliberate differences from the package's encoder (each one is a place where the package would write a wrong or
unreadable string for our rows):

1. SMILES are written in full. The package cuts a SMILES after 50 characters and removes every character outside
   letters, digits and `- _ . ( ) = + [ ] # @ / :`, which takes out the backslash of double-bond stereo and `%` of
   ring closures above 9.
2. Numbers are written as plain decimals (`0.00001`), never in scientific notation (`1e-05`, as Python's float text
   would give and the package writes); the package's own decoder cannot read scientific notation and stops there.
   Otherwise a number is Python's float text, as in the package (`25.0`, `0.001`).
3. An element content of exactly 1 is written `1.0`. The package writes the element code alone (`Si`), which its
   decoder reads back as the integer 1 but which reads like "no content given"; the decoder reads `Si1.0` back as
   1.0 (checked).
4. A compound without a molarity is written with empty brackets (`SM"CCO"[]`, `CN"seawater"[]`). The format has no
   form for it: the package writes `[0]` (read back as 0 mol/L, i.e. a false value), and if the first compound of
   the electrolyte has neither SMILES nor molarity it drops the whole electrolyte list. The package's decoder skips
   a compound written with `[]` and reads the rest of the string normally. `missing_molarity="zero"` gives the
   package's form, `"omit"` leaves such compounds out.

Everything else follows the package: material ID, temper code and compound names keep only letters, digits, `-`,
`_`, `.` (spaces, slashes, commas, brackets, `%` removed) and are cut at 50 characters (the package's validators);
the reference electrode is written as printed (the package does not clean it) but only if it has at most 50
characters (the package rejects longer ones) and no double quote.

Decisions (options of `miles_strings` / `miles_records` where cheap):

- Rows: a string for every row with `value_ok` whose `BaseMaterial` is a metal element (so not `other`: glass,
  pyrite, unclear substrates). Other rows get an empty string. (`only_value_ok`)
- L1: `BaseMaterial` (the balance metal, as the package defines it).
- L2 `ID`: `material_designation`, cleaned as the package does. `TC`: `material_temper` only where it is a temper
  designation (F, O, W, H<digits>, T<digits>; "T-6" written T6); words such as "annealed", "as received",
  "T-6, over-aged" are not temper codes and are left out.
- L2 `EC`: `material_composition` converted to atomic percent (the field is in at% by the model). Unit `wt%` and `%`
  (the paper does not say; metal analyses are weight percent by convention, `percent_unstated_as_wt`) and `ppm`
  (taken as by weight, divided by 10^4) are converted with standard atomic weights; `at%` is kept. Values: a number
  (also `~x`, scientific notation) as printed; a range `a-b` its midpoint (`ranges="mid"`, or `"omit"`); an upper
  bound `<x`, `<=x`, `max x` and a lower bound `>x`, `min x` are left out for an alloying element (`bounds="omit"`,
  or `"half"` / `"limit"` for an upper bound), the notation having no form for a bound; `-`, nil, trace, n.d. and 0
  are left out (MILES contents cannot be 0). The base metal is the balance when the composition gives `bal`/`rest`,
  a bound or nothing for it (another element given as `bal`, Zn in a brass, is the balance instead when the base
  metal has a number); when no element is the balance, the printed numbers are used, a remainder up to 100 % is counted
  with the base metal's atomic mass and not written, and a total above 100 % (up to 103 %) is scaled to 100 %.
  The base metal comes first, then the elements in printed order; contents are rounded to 4 significant digits.
  The composition is left out entirely (note says why) if any value is `null` or cannot be read, an element is not
  a chemical element (`RE` for rare earths), the total exceeds 103 %, or the base metal is not the largest element.
- L3 `HT`, `TI`, `TE`: only a single-step heat treatment of a type in the package's list (annealing, quenching,
  tempering, aging), with its time (h) and temperature (C) where given; several steps, normalizing, stress relief,
  solution treatment and "other" are left out (one heat treatment per string in the model). A temper "annealed"
  without a heat-treatment entry gives `HT"annealing"`.
- L3 `AB`: the last (finest) step of `surface_abrasion` where its abrasive maps onto the package's list: SiC (also
  "carborundum", "SiC emery", "carbide"), Al2O3 ("alumina"), diamond; the grade is the grit number. "emery" is left
  out (`emery_as=None`): emery is by definition a natural corundum abrasive, but the papers use the word for any
  abrasive paper, mostly SiC, so neither SiC nor Al2O3 can be written with certainty. Sand paper, unspecified and
  similar entries are left out.
- L3 `PO`: the last step of `surface_polish` if it is Al2O3/alumina, diamond or SiC; the grade is the particle size
  in micrometres where it is an integer (the model's grade is an integer: "1 um" gives 1, "0.3 um" no grade).
- L3 flags: `CA`, `EX`, `WR`, `DR`, `FO`, `CD` from `material_processing` (cast, extruded, wrought, drawn, forged,
  cold drawn); `CA`, `EX`, `WR` also from explicit words in `material_form` ("die-cast", "ingot-cast", "as-cast",
  "cast ingot", "remelted and cast", "extruded", "extrusion", "wrought"; not "cast in resin"). "rolled" sets no flag
  (`rolled_as_wrought=False`): the model has no rolled flag.
- L4 `EL`, the medium first, then the compound. The medium gets a SMILES only if `AggressiveComponent` is a single
  component (with or without a concentration, e.g. "1 M HCl", "3.5 wt.% NaCl", "hydrochloric acid 1 mol/L") from a
  small table of common acids, bases and salts that is also the row's `medium_family`; its molarity is
  `medium_conc_M` when `medium_conc_basis` is `molar` or `normal` (normality converted by the build), else `[]`.
  Any other medium (mixtures, solvents added, brines, seawater, "15% HCl + formaldehyde") is written by name
  (`CN"<AggressiveComponent, cleaned>"[]`), without SMILES and molarity. The compound: `isomeric_SMILES` with molarity
  `conc_mM / 1000` (6 significant digits), `[]` where `conc_mM` is missing; no name (the SMILES carries the
  structure; the package would mangle IUPAC names). The compound is in `EL` only if `application == "in_solution"`;
  for a pre-formed film, a coating additive, a vapour-phase test or a matrix additive it is not in the electrolyte
  and the notation has no field for it: left out, the note says so.
- L4 `VO` electrolyte_volume_mL, `PH` (one value; by the model a single value means the final pH, while ExCorr's pH
  is the solution's pH as printed, normally the initial one: the notation cannot say so), `IE`, `ET`
  `Temperatue_Celsius` (inferred room temperature included: the row's `inferred_fields` carries the mark),
  `IM` duration_h, `RE`, `AN` only for `aeration == "deaerated"`, `SE` exposed_area_cm2. Not written: `VA` (follows
  from VO and SE, which may come from different tests), `ED` (IM holds the immersion time), `IS`, `IP`, `CR` (not
  printed by the papers as such), `NC` (no nominal composition from grade names).

Notes (second return value, one row per input row): `written` (bool), `fields` (space-separated tokens of what was
written: ID EC TC HT AB PO CA EX WR DR FO CD VO ELm ELm_smiles ELm_M ELi ELi_M PH IE ET IM RE AN SE) and `note`
(what the string leaves out and why).

Command line: `python -I -X utf8 tools/miles_writer.py PARQUET --out DIR` writes `miles_v2_0.csv` (sample_id, MILES)
and `miles_coverage_v2_0.csv` (rows per field and source block).
"""
import argparse
import math
import os
import re
import sys
from decimal import Decimal

import numpy as np
import pandas as pd

VERSION = "0.1A"

# element codes of milescoder 0.1.3 (converter.py, _get_element_codes): one-letter symbols doubled
ELEMENT_CODES = {
    "H": "Hh", "B": "Bb", "C": "Cc", "N": "Nn", "O": "Oo", "F": "Ff", "P": "Pp", "S": "Ss", "K": "Kk", "V": "Vv",
    "Y": "Yy", "I": "Ii", "W": "Ww", "U": "Uu",
}

# standard atomic weights (IUPAC, abridged to 3-5 significant digits; enough for a composition in at%)
ATOMIC_MASS = {
    "H": 1.008, "He": 4.0026, "Li": 6.94, "Be": 9.0122, "B": 10.81, "C": 12.011, "N": 14.007, "O": 15.999,
    "F": 18.998, "Ne": 20.180, "Na": 22.990, "Mg": 24.305, "Al": 26.982, "Si": 28.085, "P": 30.974, "S": 32.06,
    "Cl": 35.45, "Ar": 39.95, "K": 39.098, "Ca": 40.078, "Sc": 44.956, "Ti": 47.867, "V": 50.942, "Cr": 51.996,
    "Mn": 54.938, "Fe": 55.845, "Co": 58.933, "Ni": 58.693, "Cu": 63.546, "Zn": 65.38, "Ga": 69.723, "Ge": 72.630,
    "As": 74.922, "Se": 78.971, "Br": 79.904, "Kr": 83.798, "Rb": 85.468, "Sr": 87.62, "Y": 88.906, "Zr": 91.224,
    "Nb": 92.906, "Mo": 95.95, "Ru": 101.07, "Rh": 102.91, "Pd": 106.42, "Ag": 107.87, "Cd": 112.41,
    "In": 114.82, "Sn": 118.71, "Sb": 121.76, "Te": 127.60, "I": 126.90, "Xe": 131.29, "Cs": 132.91, "Ba": 137.33,
    "La": 138.91, "Ce": 140.12, "Pr": 140.91, "Nd": 144.24, "Sm": 150.36, "Eu": 151.96, "Gd": 157.25, "Tb": 158.93,
    "Dy": 162.50, "Ho": 164.93, "Er": 167.26, "Tm": 168.93, "Yb": 173.05, "Lu": 174.97, "Hf": 178.49, "Ta": 180.95,
    "W": 183.84, "Re": 186.21, "Os": 190.23, "Ir": 192.22, "Pt": 195.08, "Au": 196.97, "Hg": 200.59, "Tl": 204.38,
    "Pb": 207.2, "Bi": 208.98, "Th": 232.04, "Pa": 231.04, "U": 238.03,
}
# metals that can be a base metal
NONMETALS = {"H", "He", "B", "C", "N", "O", "F", "Ne", "Si", "P", "S", "Cl", "Ar", "As", "Se", "Br", "Kr", "Te", "I",
             "Xe"}
METALS = set(ATOMIC_MASS) - NONMETALS

# media mapped with certainty: medium_family -> (SMILES as RDKit writes it, words that name the component)
MEDIA = {
    "HCl": ("Cl", ["HCl", "hydrochloric acid"]),
    "H2SO4": ("O=S(=O)(O)O", ["H2SO4", "sulfuric acid", "sulphuric acid"]),
    "HNO3": ("O=[N+]([O-])O", ["HNO3", "nitric acid"]),
    "H3PO4": ("O=P(O)(O)O", ["H3PO4", "phosphoric acid", "orthophosphoric acid"]),
    "HClO4": ("[O-][Cl+3]([O-])([O-])O", ["HClO4", "perchloric acid"]),
    "HF": ("F", ["HF", "hydrofluoric acid"]),
    "NaCl": ("[Cl-].[Na+]", ["NaCl", "sodium chloride"]),
    "KCl": ("[Cl-].[K+]", ["KCl", "potassium chloride"]),
    "Na2SO4": ("O=S(=O)([O-])[O-].[Na+].[Na+]", ["Na2SO4", "sodium sulfate", "sodium sulphate"]),
    "NaOH": ("[Na+].[OH-]", ["NaOH", "sodium hydroxide"]),
    "KOH": ("[K+].[OH-]", ["KOH", "potassium hydroxide"]),
    "NH4Cl": ("[Cl-].[NH4+]", ["NH4Cl", "ammonium chloride"]),
    "acetic acid": ("CC(=O)O", ["acetic acid", "CH3COOH"]),
    "formic acid": ("O=CO", ["formic acid", "HCOOH"]),
    "citric acid": ("O=C(O)CC(O)(CC(=O)O)C(=O)O", ["citric acid"]),
    "sulfamic acid": ("NS(=O)(=O)O", ["sulfamic acid", "sulphamic acid", "NH2SO3H"]),
    "oxalic acid": ("O=C(O)C(=O)O", ["oxalic acid"]),
}
_NUM = r"\d+(?:\.\d+)?"
_UNIT = (r"(?:M|mM|N|mol\s*/\s*[lL]|mol\s*[·.]?\s*[lL]\s*\^?[-−–]1|mol\s*/\s*dm3|mol\s*dm\s*\^?[-−–]3|"
         r"(?:wt\.?\s*|w/v\s*|w/w\s*)?%(?:\s*\(?w/[vw]\)?)?|wt\.?\s*%|%\s*wt\.?|per\s*cent|percent|ppm|"
         r"m?g\s*/\s*[lL]|m?g\s*[lL]\s*\^?[-−–]1)")
_CONC = rf"{_NUM}\s*{_UNIT}"
_SOLUTION = r"(?:\s+(?:aqueous\s+)?solution)?"
MEDIUM_SIMPLE = {fam: re.compile(
    rf"^\s*(?:(?:{_CONC})\s*)?(?:{'|'.join(re.escape(w) for w in words)}){_SOLUTION}(?:\s*,?\s*{_CONC})?\s*$",
    re.I) for fam, (_, words) in MEDIA.items()}

ID_CLEAN = re.compile(r"[^\w\-_.]")            # models.py AlloyInfo.sanitize_string, Compound.sanitize_compound_name
TEMPER = re.compile(r"^(F|O|W|H\d{1,3}|T\d{1,4})$")
HT_STEP = re.compile(r"^(annealing|quenching|tempering|aging)(?:\s+(\d+(?:\.\d+)?)\s*h)?(?:\s+(-?\d+(?:\.\d+)?)\s*C)?$")
FORM_CAST = re.compile(r"\b(?:die|ingot|as)-cast\b|\bcast ingot|\bremelted and cast\b", re.I)
FORM_EXTR = re.compile(r"\bextruded\b|\bextrusions?\b", re.I)
FORM_WROUGHT = re.compile(r"\bwrought\b", re.I)
PROC_FLAGS = {"cast": "cast", "extruded": "extruded", "wrought": "wrought", "drawn": "drawn", "forged": "forged",
              "cold drawn": "coldDrawing", "cold-drawn": "coldDrawing"}
FLAG_TOKEN = {"cast": "CA", "coldDrawing": "CD", "drawn": "DR", "extruded": "EX", "forged": "FO", "wrought": "WR"}
ABRASIVE = [(re.compile(r"^(?:SiC(?:\s+emery)?|carborundum|carbide(?:\s+paper)?|silicon carbide(?:\s+paper)?)"
                        r"(?:\s+(?:paper\s+)?(?:P\s?)?(\d+))?$", re.I), "SiC"),
            (re.compile(r"^(?:Al2O3|alumina)(?:\s+paper)?(?:\s+(?:P\s?)?(\d+))?$", re.I), "Al2O3"),
            (re.compile(r"^diamond(?:\s+(\d+))?$", re.I), "diamond")]
EMERY = re.compile(r"^emery(?:\s+paper)?(?:\s+(?:P\s?)?(\d+))?$", re.I)
POLISH = [(re.compile(r"^(?:Al2O3|alumina|levigated alumina)\b", re.I), "Al2O3"),
          (re.compile(r"^diamond\b", re.I), "diamond"), (re.compile(r"^SiC\b", re.I), "SiC")]
POLISH_SIZE = re.compile(r"(\d+(?:\.\d+)?)\s*um\b")
COMP_UNIT = re.compile(r"\(([^()]*)\)\s*$")
COMP_PART = re.compile(r"^([A-Z][a-zA-Z]?)\s+(.+)$")


# ----------------------------------------------------------------------------------------------------------------
# formatting
# ----------------------------------------------------------------------------------------------------------------
def fmt_num(x, compat=False):
    """Python's float text (as the package writes it), but never scientific notation unless compat."""
    r = str(float(x))
    if compat or ("e" not in r and "E" not in r):
        return r
    s = format(Decimal(r), "f")
    return s if "." in s else s + ".0"


def _sig(x, n):
    return float(f"{x:.{n}g}")


def clean_text(v):
    """The package's cleaning of material ID, temper code and compound name: only \\w - _ . kept, 50 characters."""
    if v is None:
        return None
    s = ID_CLEAN.sub("", str(v))[:50]
    return s or None


def encode_record(rec, compat=False, missing_molarity="empty"):
    """MILES string of a record in the package's data model (dict as MILESData.model_dump(exclude_none=True)).
    compat=True reproduces the package's encoder for numbers, contents of 1 and missing molarities."""
    if rec is None:
        return ""
    f = lambda x: fmt_num(x, compat)
    layers = []
    if rec.get("l0"):
        layers.append("L0ME")
    if rec.get("l1"):
        layers.append("L1" + rec["l1"]["metal"])
    l2 = (rec.get("l2") or {}).get("alloy") or {}
    if l2:
        p = ["L2"]
        if l2.get("materialID"):
            p.append(f'ID"{l2["materialID"]}"')
        if l2.get("elementalComposition"):
            ec = []
            for part in l2["elementalComposition"]:
                c = part["content"]
                ec.append(ELEMENT_CODES.get(part["element"], part["element"])
                          + ("" if (compat and c == 1) else f(c)))
            p.append("EC" + "".join(ec))
        if l2.get("temperCode"):
            p.append(f'TC"{l2["temperCode"]}"')
        layers.append("".join(p))
    l3 = rec.get("l3") or {}
    if l3:
        p = ["L3"]
        ht = l3.get("heatTreatment") or {}
        if ht.get("heatTreatmentType"):
            p.append(f'HT"{ht["heatTreatmentType"]}"')
        if ht.get("heatTreatmentTime") is not None:
            p.append("TI" + f(ht["heatTreatmentTime"]))
        if ht.get("heatTreatmentTemperature") is not None:
            p.append("TE" + f(ht["heatTreatmentTemperature"]))
        if l3.get("abraded"):
            a = l3["abraded"]
            p.append(f'AB"{a["type"]}"' + (str(int(a["grade"])) if a.get("grade") is not None else ""))
        for k in ("cast", "coldDrawing", "drawn", "extruded", "forged", "wrought"):
            if l3.get(k):
                p.append(FLAG_TOKEN[k])
        if l3.get("polished"):
            a = l3["polished"]
            p.append(f'PO"{a["type"]}"' + (str(int(a["grade"])) if a.get("grade") is not None else ""))
        layers.append("".join(p))
    l4 = rec.get("l4") or {}
    if l4:
        p = ["L4"]
        el = l4.get("electrolyte") or {}
        if el.get("electrolyteVolume") is not None:
            p.append("VO" + f(el["electrolyteVolume"]))
        if el.get("electrolyteComposition"):
            comps = []
            for c in el["electrolyteComposition"]:
                s = (f'CN"{c["name"]}"' if c.get("name") else "") + (f'SM"{c["smilesString"]}"' if c.get("smilesString") else "")
                m = c.get("molarity")
                if m is None:
                    if missing_molarity == "omit":
                        continue
                    s += "[0]" if (compat or missing_molarity == "zero") else "[]"
                else:
                    s += f"[{f(m)}]"
                comps.append(s)
            if comps:
                p.append("EL" + "".join(comps))
        for v in el.get("pH") or []:
            p.append("PH" + f(v))
        if el.get("inhibitionEfficiency") is not None:
            p.append("IE" + f(el["inhibitionEfficiency"]))
        if l4.get("corrosionTemperature") is not None:
            p.append("ET" + f(l4["corrosionTemperature"]))
        if l4.get("immersionTime") is not None:
            p.append("IM" + f(l4["immersionTime"]))
        if l4.get("referenceElectrode"):
            p.append(f'RE"{l4["referenceElectrode"]}"')
        if l4.get("anaerobicEnvironment"):
            p.append("AN")
        if l4.get("electrodeSurfaceArea") is not None:
            p.append("SE" + f(l4["electrodeSurfaceArea"]))
        layers.append("".join(p))
    return f"{VERSION}/" + "/".join(layers) if layers else ""


# ----------------------------------------------------------------------------------------------------------------
# parsing of the row's columns
# ----------------------------------------------------------------------------------------------------------------
def _s(v):
    """Text of a cell, '' for missing."""
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return ""
    return str(v).strip()


def _f(v):
    """Finite float of a cell or None."""
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


def _comp_value(v):
    """(kind, value) of a printed content: num, upper, lower, range, balance, absent, null, bad."""
    s = v.strip().replace("–", "-").replace("−", "-")
    low = s.lower()
    if low.startswith("bal") or low == "rest":
        return "balance", None
    if low == "null":
        return "null", None
    if s == "-" or re.match(r"^(nil|n\.?\s?d\.?|tr(ace)?s?|not detected)$", low):
        return "absent", None
    num = r"(\d+(?:\.\d+)?(?:[eE]-?\d+)?|\.\d+)"
    m = re.match(rf"^~?\s*{num}$", s)
    if m:
        x = float(m.group(1))
        return ("absent", None) if x == 0 else ("num", x)
    m = re.match(rf"^(?:<=?|≤|max\.?)\s*{num}$|^{num}\s*max\.?$", s, re.I)
    if m:
        return "upper", float(m.group(1) or m.group(2))
    m = re.match(rf"^(?:>=?|≥|min\.?)\s*{num}$", s, re.I)
    if m:
        return "lower", float(m.group(1))
    m = re.match(rf"^{num}\s*-\s*{num}$", s)
    if m:
        return "range", (float(m.group(1)), float(m.group(2)))
    return "bad", None


def composition_at(text, base, bounds="omit", ranges="mid", percent_unstated_as_wt=True):
    """[(element, at%)] with the base metal first, or (None, reason)."""
    if not text:
        return None, ""
    m = COMP_UNIT.search(text)
    unit = m.group(1).split(",")[0].strip().lower() if m else ""
    body = text[:m.start()] if m else text
    if unit in ("wt%", "wt.%", "mass%"):
        scale, atomic = 1.0, False
    elif unit == "%":
        if not percent_unstated_as_wt:
            return None, "composition: unit % not stated as wt% or at%"
        scale, atomic = 1.0, False
    elif unit == "ppm":
        scale, atomic = 1e-4, False
    elif unit in ("at%", "at.%"):
        scale, atomic = 1.0, True
    else:
        return None, f"composition: unit '{unit}' not convertible"
    vals, order, bal_el = {}, [], None
    for part in [p.strip() for p in body.split(",") if p.strip()]:
        pm = COMP_PART.match(part)
        if not pm:
            return None, f"composition: cannot read '{part}'"
        el, raw = pm.group(1), pm.group(2)
        if el not in ATOMIC_MASS:
            return None, f"composition: '{el}' is not an element"
        kind, x = _comp_value(raw)
        if kind in ("null", "bad"):
            return None, f"composition: value '{raw}' of {el} not readable"
        if kind == "balance" or (el == base and kind in ("upper", "lower", "absent")):
            if bal_el is not None:
                return None, "composition: two balance elements"
            bal_el = el
            order.append(el)
            continue
        if kind == "absent" or kind == "lower":
            continue
        if kind == "upper":
            if bounds == "omit":
                continue
            x = x / 2 if bounds == "half" else x
        if kind == "range":
            if ranges != "mid":
                continue
            x = (x[0] + x[1]) / 2
        if x <= 0:
            continue
        if el in vals:
            return None, f"composition: {el} given twice"
        vals[el] = x * scale
        order.append(el)
    if not vals and bal_el is None:
        return None, "composition: no usable content"
    if bal_el is None and base not in vals:
        bal_el = base                       # base metal not printed: balance
    if bal_el is not None and bal_el != base and base not in vals:
        return None, f"composition: balance given for {bal_el} and no content for the base metal {base}"
    if bal_el is None:
        total = sum(vals.values())
        if total > 103.0:
            return None, f"composition: total {total:.1f} % above 100"
        rest = max(0.0, 100.0 - total)
        if total > 100.0:
            vals = {k: v * 100.0 / total for k, v in vals.items()}
    else:
        given = sum(vals.values())
        if given >= 100.0:
            return None, "composition: printed contents add up to 100 % or more besides the balance"
        vals[bal_el] = 100.0 - given
        rest = 0.0
    if max(vals, key=vals.get) != base:
        return None, f"composition: base metal {base} is not the main element"
    if atomic:
        at = dict(vals)          # at% kept as printed; a remainder stays unwritten
    else:
        n = {k: v / ATOMIC_MASS[k] for k, v in vals.items()}
        den = sum(n.values()) + rest / ATOMIC_MASS[base]
        at = {k: 100.0 * v / den for k, v in n.items()}
    seq = [base] + [e for e in order if e != base]
    return [(e, _sig(at[e], 4)) for e in seq if at[e] > 0], ""


def medium_entry(ac, family, conc_m, basis, molar_bases=("molar", "normal")):
    """(compound dict, tokens, note) of the medium."""
    if not ac:
        return None, [], "no medium printed"
    if family in MEDIA and MEDIUM_SIMPLE[family].match(ac):
        smi = MEDIA[family][0]
        x = _f(conc_m)
        if x is not None and x > 0 and basis in molar_bases:
            return {"smilesString": smi, "molarity": _sig(x, 6)}, ["ELm", "ELm_smiles", "ELm_M"], ""
        return {"smilesString": smi}, ["ELm", "ELm_smiles"], "medium concentration not a molarity"
    name = clean_text(ac)
    if not name:
        return None, [], "medium name empty after cleaning"
    note = "medium by name (not a single mapped component)"
    if len(ID_CLEAN.sub("", ac)) > 50:
        note += ", name cut at 50 characters"
    return {"name": name}, ["ELm"], note


def abrasion_entry(text, emery_as=None):
    if not text or text.lower().startswith("unspecified"):
        return None
    last = text.split(">")[-1].strip()
    for pat, typ in ABRASIVE:
        m = pat.match(last)
        if m:
            d = {"type": typ}
            if m.group(1):
                d["grade"] = int(m.group(1))
            return d
    m = EMERY.match(last)
    if m and emery_as:
        d = {"type": emery_as}
        if m.group(1):
            d["grade"] = int(m.group(1))
        return d
    return None


def polish_entry(text):
    if not text or text.lower().startswith("unspecified"):
        return None
    last = text.split(">")[-1].strip()
    for pat, typ in POLISH:
        if pat.match(last):
            d = {"type": typ}
            m = POLISH_SIZE.search(last)
            if m and float(m.group(1)).is_integer():
                d["grade"] = int(float(m.group(1)))
            return d
    return None


def heat_treatment_entry(ht, temper):
    if ht:
        steps = [s.strip() for s in ht.split(";") if s.strip()]
        if len(steps) != 1:
            return None, "heat treatment of several steps not held (one per string)"
        m = HT_STEP.match(steps[0])
        if not m:
            return None, f"heat treatment '{steps[0]}' not a type of the model"
        d = {"heatTreatmentType": m.group(1)}
        if m.group(2):
            d["heatTreatmentTime"] = float(m.group(2))
        if m.group(3):
            d["heatTreatmentTemperature"] = float(m.group(3))
        return d, ""
    if temper.lower() == "annealed":
        return {"heatTreatmentType": "annealing"}, ""
    return None, ""


def temper_code(temper):
    if not temper:
        return None, ""
    t = re.sub(r"[\s-]", "", temper)
    if TEMPER.match(t):
        return t, ""
    if temper.lower() == "annealed":
        return None, ""
    return None, f"temper '{temper}' not a temper code"


# ----------------------------------------------------------------------------------------------------------------
# rows
# ----------------------------------------------------------------------------------------------------------------
def row_record(r, bounds="omit", ranges="mid", percent_unstated_as_wt=True, emery_as=None, rolled_as_wrought=False,
               medium_molar_bases=("molar", "normal"), compound_only_in_solution=True):
    """(record dict in the package's model, tokens, notes) for one row (a dict of its columns)."""
    notes, tok = [], []
    base = _s(r.get("BaseMaterial"))
    rec = {"l0": {"material": "metal"}, "l1": {"metal": base}}
    # L2
    alloy = {}
    mid = clean_text(_s(r.get("material_designation")))
    if mid:
        alloy["materialID"] = mid
        tok.append("ID")
    comp, why = composition_at(_s(r.get("material_composition")), base, bounds, ranges, percent_unstated_as_wt)
    if comp:
        alloy["elementalComposition"] = [{"element": e, "content": c} for e, c in comp]
        tok.append("EC")
    elif why:
        notes.append(why)
    tc, why = temper_code(_s(r.get("material_temper")))
    if tc:
        alloy["temperCode"] = tc
        tok.append("TC")
    elif why:
        notes.append(why)
    if alloy:
        rec["l2"] = {"alloy": alloy}
    # L3
    l3 = {}
    ht, why = heat_treatment_entry(_s(r.get("material_heat_treatment")), _s(r.get("material_temper")))
    if ht:
        l3["heatTreatment"] = ht
        tok.append("HT")
    elif why:
        notes.append(why)
    ab_text = _s(r.get("surface_abrasion"))
    ab = abrasion_entry(ab_text, emery_as)
    if ab:
        l3["abraded"] = ab
        tok.append("AB")
    elif ab_text and not ab_text.lower().startswith("unspecified"):
        notes.append("abrasion: abrasive not of the model's types")
    proc = [p.strip().lower() for p in _s(r.get("material_processing")).split(",") if p.strip()]
    form = _s(r.get("material_form"))
    flags = {PROC_FLAGS[p] for p in proc if p in PROC_FLAGS}
    if rolled_as_wrought and "rolled" in proc:
        flags.add("wrought")
    if FORM_CAST.search(form):
        flags.add("cast")
    if FORM_EXTR.search(form):
        flags.add("extruded")
    if FORM_WROUGHT.search(form):
        flags.add("wrought")
    for k in ("cast", "coldDrawing", "drawn", "extruded", "forged", "wrought"):
        if k in flags:
            l3[k] = True
            tok.append(FLAG_TOKEN[k])
    if "rolled" in proc and not rolled_as_wrought:
        notes.append("rolled: no flag in the model")
    po_text = _s(r.get("surface_polish"))
    po = polish_entry(po_text)
    if po:
        l3["polished"] = po
        tok.append("PO")
    elif po_text and not po_text.lower().startswith("unspecified"):
        notes.append("polish: agent not of the model's types")
    if l3:
        rec["l3"] = l3
    # L4
    l4, el = {}, {}
    vo = _f(r.get("electrolyte_volume_mL"))
    if vo is not None:
        el["electrolyteVolume"] = vo
        tok.append("VO")
    comps = []
    med, mtok, why = medium_entry(_s(r.get("AggressiveComponent")), _s(r.get("medium_family")),
                                  r.get("medium_conc_M"), _s(r.get("medium_conc_basis")), medium_molar_bases)
    if med:
        comps.append(med)
        tok += mtok
    if why:
        notes.append(why)
    app = _s(r.get("application"))
    smi = _s(r.get("isomeric_SMILES"))
    if smi and (app == "in_solution" or not compound_only_in_solution):
        c = {"smilesString": smi}
        tok.append("ELi")
        mm = _f(r.get("conc_mM"))
        if mm is not None and mm > 0:
            c["molarity"] = _sig(mm / 1000.0, 6)
            tok.append("ELi_M")
        else:
            notes.append("compound without molarity")
        comps.append(c)
    elif smi:
        notes.append(f"compound applied as {app}: not in the electrolyte, no field in the model")
    if comps:
        el["electrolyteComposition"] = comps
    ph = _f(r.get("pH"))
    if ph is not None:
        el["pH"] = [ph]
        tok.append("PH")
    ie = _f(r.get("IE"))
    if ie is not None:
        el["inhibitionEfficiency"] = ie
        tok.append("IE")
    if el:
        l4["electrolyte"] = el
    et = _f(r.get("Temperatue_Celsius"))
    if et is not None:
        l4["corrosionTemperature"] = et
        tok.append("ET")
    im = _f(r.get("duration_h"))
    if im is not None:
        l4["immersionTime"] = im
        tok.append("IM")
    re_ = _s(r.get("reference_electrode"))
    if re_:
        if len(re_) <= 50 and '"' not in re_:
            l4["referenceElectrode"] = re_
            tok.append("RE")
        else:
            notes.append("reference electrode longer than 50 characters (model limit)")
    if _s(r.get("aeration")) == "deaerated":
        l4["anaerobicEnvironment"] = True
        tok.append("AN")
    se = _f(r.get("exposed_area_cm2"))
    if se is not None:
        l4["electrodeSurfaceArea"] = se
        tok.append("SE")
    if l4:
        rec["l4"] = l4
    sk = _s(r.get("substrate_kind"))
    if sk and sk != "bare_metal":
        notes.append(f"substrate {sk} ({_s(r.get('coating'))[:60]}): not held")
    if "second_additive" in _s(r.get("scope_flags")):
        notes.append("second additive in the medium: not held")
    return rec, tok, notes


COLUMNS = ["BaseMaterial", "material_designation", "material_temper", "material_form", "material_composition",
           "material_processing", "material_heat_treatment", "surface_abrasion", "surface_polish", "aeration",
           "reference_electrode", "electrolyte_volume_mL", "exposed_area_cm2", "AggressiveComponent", "medium_family",
           "medium_conc_M", "medium_conc_basis", "pH", "Temperatue_Celsius", "duration_h", "isomeric_SMILES",
           "conc_mM", "IE", "application", "substrate_kind", "coating", "scope_flags", "value_ok"]


def miles_records(df, only_value_ok=True, **opts):
    """(list of record dicts or None, DataFrame of notes), aligned with df."""
    recs, written, fields, notes = [], [], [], []
    cols = [c for c in COLUMNS if c in df.columns]
    for r in df[cols].to_dict("records"):
        base = _s(r.get("BaseMaterial"))
        ok = bool(r.get("value_ok")) if only_value_ok else True
        if not ok or base not in METALS:
            recs.append(None)
            written.append(False)
            fields.append("")
            notes.append("not value_ok" if not ok else f"base material '{base}' not a metal element")
            continue
        rec, tok, nt = row_record(r, **opts)
        recs.append(rec)
        written.append(True)
        fields.append(" ".join(tok))
        notes.append("; ".join(nt))
    return recs, pd.DataFrame({"written": written, "fields": fields, "note": notes}, index=df.index)


def miles_strings(df, only_value_ok=True, missing_molarity="empty", **opts):
    """(Series of MILES strings, '' where none; DataFrame of notes), aligned with df. No side effects.

    Options: only_value_ok, missing_molarity ('empty' -> [], 'zero' -> [0] as the package, 'omit'), bounds ('omit',
    'half', 'limit'), ranges ('mid', 'omit'), percent_unstated_as_wt, emery_as (None, 'SiC', 'Al2O3'),
    rolled_as_wrought, medium_molar_bases, compound_only_in_solution. See the module docstring."""
    recs, notes = miles_records(df, only_value_ok=only_value_ok, **opts)
    s = pd.Series([encode_record(r, missing_molarity=missing_molarity) for r in recs], index=df.index, name="MILES")
    return s, notes


FIELD_ORDER = ["string", "ID", "EC", "TC", "HT", "AB", "PO", "CA", "EX", "WR", "DR", "FO", "CD", "VO", "ELm",
               "ELm_smiles", "ELm_M", "ELi", "ELi_M", "PH", "IE", "ET", "IM", "RE", "AN", "SE"]


def coverage(notes, blocks):
    """Rows per field and source block (and the share of the rows with a string)."""
    toks = notes["fields"].str.split()
    out = {}
    for b in ["all"] + sorted(blocks.dropna().unique()):
        m = notes.index if b == "all" else notes.index[blocks == b]
        sub, t = notes.loc[m], toks.loc[m]
        n = int(sub["written"].sum())
        row = {"rows": len(sub), "string": n}
        for f in FIELD_ORDER[1:]:
            row[f] = int(t.apply(lambda x: f in x).sum())
        out[b] = row
    cov = pd.DataFrame(out)
    share = (cov.loc[FIELD_ORDER] / cov.loc["string"]).round(3)
    share.index = [f"{i}_share" for i in share.index]
    return pd.concat([cov, share.drop(index="string_share")])


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("parquet")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    df = pd.read_parquet(a.parquet)
    s, notes = miles_strings(df)
    os.makedirs(a.out, exist_ok=True)
    pd.DataFrame({"sample_id": df["sample_id"], "MILES": s}).to_csv(os.path.join(a.out, "miles_v2_0.csv"),
                                                                     index=False, encoding="utf-8")
    cov = coverage(notes, df["source_block"])
    cov.to_csv(os.path.join(a.out, "miles_coverage_v2_0.csv"), encoding="utf-8")
    print(f"{int(notes['written'].sum())} of {len(df)} rows with a string")
    print(cov.to_string())


if __name__ == "__main__":
    sys.exit(main())

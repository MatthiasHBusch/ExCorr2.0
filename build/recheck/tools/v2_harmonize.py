"""Derived, harmonised columns of ExCorr 2.0: concentration in mM and ppm, medium family and strength, alloy family.

Everything here is computed from the values as printed (which stay in their own columns) and is marked as derived
in the README. Nothing here changes a printed value.
"""
import re
import unicodedata

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors

RDLogger.DisableLog("rdApp.*")

# ---------------------------------------------------------------- structures
INORG_C = [Chem.MolFromSmarts(s) for s in ("[CX2]#[NX1]", "[CX3](=O)([OX2,OX1-])[OX2,OX1-]")]


def mol_info(smiles):
    """canonical SMILES, InChIKey, skeleton key (first InChIKey block of the largest fragment), molar mass of the
    whole formula (counter-ions and hydrate water included), net charge, organic/inorganic. Empty for no SMILES."""
    out = {"canonical_SMILES": "", "inchikey": "", "inchikey_skeleton": "", "MW": None, "net_charge": None,
           "inhibitor_class": ""}
    m = Chem.MolFromSmiles(str(smiles)) if smiles else None
    if m is None:
        return out
    frags = Chem.GetMolFrags(m, asMols=True)
    top = max(frags, key=lambda x: (x.GetNumHeavyAtoms(), Descriptors.MolWt(x)))
    cs = {a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "C"}
    ok = {mt[0] for p in INORG_C for mt in m.GetSubstructMatches(p)}
    out.update(canonical_SMILES=Chem.MolToSmiles(m), inchikey=Chem.MolToInchiKey(m),
               inchikey_skeleton=Chem.MolToInchiKey(top).split("-")[0], MW=round(Descriptors.MolWt(m), 3),
               net_charge=sum(a.GetFormalCharge() for a in m.GetAtoms()),
               inhibitor_class="inorganic" if cs <= ok else "organic")
    return out


# ---------------------------------------------------------------- compound identity
ALKALI = {"Li", "Na", "K", "Rb", "Cs", "Fr"}
# metals: alkali, alkaline earth, transition metals, lanthanides, actinides and the post-transition metals. The
# metalloids (B, Si, Ge, As, Sb, Te) are not metals here.
METALS = ALKALI | {"Be", "Mg", "Ca", "Sr", "Ba", "Ra", "Al", "Ga", "In", "Sn", "Tl", "Pb", "Bi", "Po"} | {
    Chem.GetPeriodicTable().GetElementSymbol(z) for z in list(range(21, 31)) + list(range(39, 49)) + list(range(57, 81))
    + list(range(89, 104))}
DONORS = {"N", "O", "F", "P", "S", "Cl", "Se", "Br", "I"}


def _disconnect_metals(m):
    """Break the bonds between a metal and N, O, F, P, S, Se or a halogen, so that a salt or a complex written
    covalently gives the same fragments as when written as ions. A metal with a double or triple bond to O, N or S
    (chromate, molybdate, tungstate, permanganate, vanadate, an oxide written with double bonds) is an oxoanion or
    an oxide: it keeps all its bonds. Metal-carbon bonds (organotin, ferrocene written with bonds) stay."""
    rw = Chem.RWMol(m)
    cut = []
    for b in rw.GetBonds():
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        for met, x in ((a1, a2), (a2, a1)):
            if met.GetSymbol() in METALS and x.GetSymbol() in DONORS:
                if any(o.GetBondType() in (Chem.BondType.DOUBLE, Chem.BondType.TRIPLE)
                       and o.GetOtherAtom(met).GetSymbol() in ("O", "N", "S") for o in met.GetBonds()):
                    continue
                cut.append((met.GetIdx(), x.GetIdx(), b.GetBondType() == Chem.BondType.DATIVE))
    if not cut:
        return m
    for i, j, dative in cut:
        rw.RemoveBond(i, j)
        met, x = rw.GetAtomWithIdx(i), rw.GetAtomWithIdx(j)
        if dative:
            continue
        if x.GetFormalCharge() > 0:          # a donor drawn as a cation ([n+]-M, [NH3+]-M): it gave the pair
            x.SetFormalCharge(x.GetFormalCharge() - 1)
        else:
            x.SetFormalCharge(x.GetFormalCharge() - 1)
            met.SetFormalCharge(met.GetFormalCharge() + 1)
        x.SetNoImplicit(False)
    try:
        out = rw.GetMol()
        Chem.SanitizeMol(out)
        return out
    except Exception:  # noqa: BLE001  (an odd drawing: the key is then taken from the structure as written)
        return m


def _block(smiles):
    return Chem.MolToInchiKey(Chem.MolFromSmiles(smiles)).split("-")[0]


# counter-ions that never make a compound of their own inorganic anions of four or
# more heavy atoms (smaller pieces, halides, nitrite, thiocyanate, are dropped by size anyway)
SPECTATORS = {_block(s) for s in ("[O-][N+](=O)[O-]", "[O-]S(=O)(=O)[O-]", "[O-]Cl(=O)(=O)=O", "[O-]P(=O)([O-])[O-]",
                                  "F[B-](F)(F)F", "F[P-](F)(F)(F)(F)F", "[O-]C([O-])=O", "[O-]S([O-])=O")}
MIN_PIECE = 4      # heavy atoms of a piece that counts as a component of the compound


def compound_identity(smiles):
    """(compound_key, active_metal) of a SMILES.

    active_metal: the metals of the compound other than the alkali metals, element symbols sorted and joined by ";".
    compound_key: the metals are disconnected (_disconnect_metals); the pieces that count are those of four or more
    heavy atoms that are not a common inorganic counter-ion (nitrate, sulfate, perchlorate, phosphate, carbonate,
    sulfite, BF4, PF6); the key is their first InChIKey blocks, sorted and joined by ".", followed by "+" and
    active_metal when that is not empty. If no piece counts (a metal halide, a metal nitrate, a bare ion), the
    largest piece that is not a lone metal atom or a lone oxygen decides, as in the first version; only if nothing
    else is left does a lone oxygen and then a lone metal count.

    So cerium chloride written as Cl[Ce](Cl)Cl and as [Ce+3].[Cl-].[Cl-].[Cl-] gets one key (chloride + Ce); cerium
    and zinc nitrate get keys of their own; sodium and ammonium nitrate keep the key of nitrate; a hydrochloride
    keeps the key of its base; an organic salt keeps both its ions (a pyridinium dodecylbenzenesulfonate is not
    sodium dodecylbenzenesulfonate); a complex keeps every ligand (Co-cyclam with acac is not Co-cyclam with a
    dithiocarbamate; a tin phthalocyanine keeps its axial carboxylates). The oxidation state of a metal is not part
    of the key (cerium(III) and cerium(IV) nitrate, FeCl2 and FeCl3 share one). Empty strings for no SMILES or one
    RDKit cannot read."""
    m = Chem.MolFromSmiles(str(smiles)) if smiles else None
    if m is None:
        return "", ""
    metals = sorted({a.GetSymbol() for a in m.GetAtoms() if a.GetSymbol() in METALS} - ALKALI)
    active = ";".join(metals)
    d = _disconnect_metals(m)
    frags = Chem.GetMolFrags(d, asMols=True)

    def lone(f, sym):
        return f.GetNumAtoms() == 1 and (f.GetAtomWithIdx(0).GetSymbol() in sym)
    blocks = set()
    for f in frags:
        if f.GetNumHeavyAtoms() >= MIN_PIECE and not lone(f, METALS):
            b = Chem.MolToInchiKey(f).split("-")[0]
            if b and b not in SPECTATORS:
                blocks.add(b)
    if not blocks:
        for pool in ([f for f in frags if not lone(f, METALS) and not lone(f, {"O"})],
                     [f for f in frags if not lone(f, METALS)], list(frags)):
            if pool:
                top = max(pool, key=lambda x: (x.GetNumHeavyAtoms(), Descriptors.MolWt(x)))
                break
        b = Chem.MolToInchiKey(top).split("-")[0]
        if not b:
            return "", active
        blocks = {b}
    key = ".".join(sorted(blocks))
    return (key + "+" + active) if active else key, active
# ---------------------------------------------------------------- concentration
VOL = r"(?:/l|l-1|/dm3|dm-3|/liter|liter-1)"
UNIT_RULES = [  # (pattern on the normalised unit, target, factor, basis)
    (rf"^(m|mole?{VOL})$", "mM", 1000.0, "molar"),
    (rf"^(mm|mmol{VOL})$", "mM", 1.0, "molar"),
    (rf"^(um|umol{VOL})$", "mM", 0.001, "molar"),
    (r"^mmol/cm3$", "mM", 1000.0, "molar"),  # printed so (maco.200704101); literal conversion
    (rf"^(ppm|ppm\(mgl-1\)|mg{VOL}|mg/kg|mgkg-1)$", "ppm", 1.0, "mass"),
    (rf"^(g{VOL}|mg/ml|kg/m3)$", "ppm", 1000.0, "mass"),
    (r"^(%\(w/v\)|%w/v|%g/v|g/100ml)$", "ppm", 10000.0, "percent_wv"),
    (r"^(wt%|%w/w|mass%|%\(massfraction\)|%wt)$", "ppm", 10000.0, "percent_w_density1"),
    (r"^%$", "ppm", 10000.0, "percent_unstated_density1"),
]


def norm_unit(u):
    """Normalised unit key and a power-of-ten multiplier written into the unit ("x10^-4 M", "1e-4 M")."""
    u = unicodedata.normalize("NFKC", str(u or "")).replace("−", "-").replace("×", "x")
    u = u.replace("μ", "u").replace("µ", "u").replace("·", ".").replace("⋅", ".")
    mult = 1.0
    m = re.search(r"(?:x\s*)?10\s*\^?\s*(-\d+)", u) or re.search(r"1e(-\d+)", u)
    if m:
        mult = 10.0 ** int(m.group(1))
        u = u.replace(m.group(0), " ")
    u = re.sub(r"(^|\s)x(\s|$)", " ", u)
    return re.sub(r"[\s.^]", "", u.lower()), mult


def conc_convert(value, unit, mw):
    """(mM, ppm, basis) from a printed concentration. ppm means mg per litre of solution. basis says what was
    printed (molar, mass, percent_*) or why nothing was converted (unit_not_convertible, no_value)."""
    try:
        x = float(value)
    except (TypeError, ValueError):
        return None, None, "no_value"
    key, mult = norm_unit(unit)
    for pat, target, fac, basis in UNIT_RULES:
        if re.match(pat, key):
            a = x * mult * fac
            if target == "mM":
                return a, (a * mw if mw else None), basis
            return ((a / mw) if mw else None), a, basis
    return None, None, "unit_not_convertible"


# ---------------------------------------------------------------- medium
MEDIA = [  # (family, pattern, molar mass, density slope per wt.%, equivalents per mole for "N")
    ("HCl", r"hcl(?!o)|hydrochloric|muriatic", 36.46, 0.0049, 1),
    ("H2SO4", r"h2so4|sulfuric|sulphuric", 98.08, 0.0068, 2),
    ("HNO3", r"hno3|nitric acid", 63.01, 0.0055, 1),
    ("H3PO4", r"h3po4|phosphoric", 98.00, 0.0055, 3),
    ("HClO4", r"hclo4|perchloric", 100.46, 0.0058, 1),
    ("NaOH", r"\bnaoh\b|sodium hydroxide", 40.00, 0.0110, 1),
    ("KOH", r"\bkoh\b|potassium hydroxide", 56.11, 0.0090, 1),
    ("NaCl", r"\bnacl\b|sodium chloride", 58.44, 0.0071, 1),
    ("Na2SO4", r"na2so4|sodium sulfate|sodium sulphate", 142.04, 0.0090, 2),
    ("acetic acid", r"ch3cooh|acetic acid|\bhac\b", 60.05, 0.0013, 1),
    ("sulfamic acid", r"sulfamic|sulphamic|nh2so3h|h3nso3", 97.09, 0.0050, 1),
    ("citric acid", r"citric", 192.12, 0.0040, 3),
    ("seawater", r"sea ?water|seawater", None, None, None),
    ("HF", r"(?<![a-z])hf(?![a-z])|hydrofluoric", 20.01, 0.0035, 1),
    ("ammonia", r"nh4oh|(?<![a-z])nh3(?![a-z0-9])|ammonia", None, None, 1),
    ("borate buffer", r"borate|h3bo3|na2b4o7", None, None, None),
    ("NH4Cl", r"nh4cl|ammonium chloride", 53.49, 0.0030, 1),
    ("KCl", r"\bkcl\b|potassium chloride", 74.55, 0.0064, 1),
    ("Na2CO3/NaHCO3", r"nahco3|na2co3|bicarbonate|carbonate", None, None, None),
    ("formic acid", r"hcooh|formic", 46.03, 0.0025, 1),
    ("oxalic acid", r"oxalic|h2c2o4", 90.03, 0.0045, 2),
    ("H2S/CO2 brine", r"\bco2\b|\bh2s\b|brine|produced water|formation water|oilfield", None, None, None),
    ("water", r"tap water|ground ?water|cooling water|distilled water|deionized|deionised|well water|river", None, None, None),
    ("concrete pore solution", r"pore solution|ca\(oh\)2|concrete|mortar", None, None, None),
    ("biodiesel/fuel", r"biodiesel|diesel|gasoline|ethanol fuel|fuel", None, None, None),
]
NUM = r"(\d+(?:[.,]\d+)?)"


def medium_parse(text):
    """(family, molarity, basis, mixed) of an electrolyte string as printed. The family is the first known
    component named in the string; molarity is that component's (from M, mol/L, N, or wt.% via an approximate
    density); mixed is True when a second family is named."""
    t = unicodedata.normalize("NFKC", str(text or "")).replace("−", "-")
    low = t.lower()
    hits = []
    for fam, pat, mw, slope, eq in MEDIA:
        m = re.search(pat, low)
        if m:
            hits.append((m.start(), fam, m, mw, slope, eq))
    if not hits:
        return ("other" if low.strip() else ""), None, "", False
    hits.sort(key=lambda h: h[0])
    _, fam, m, mw, slope, eq = hits[0]
    mixed = len({h[1] for h in hits}) > 1
    before = low[max(0, m.start() - 28):m.start()]
    after = low[m.end():m.end() + 28]
    mol, basis = None, ""
    # "1 M HCl", "1.0 mol/L HCl", "0.5 mol L^-1 H2SO4", "1 N HCl", "15% HCl", "3.5 wt.% NaCl"
    a = re.search(NUM + r"\s*(m|mol/l|mol\s*l\^?-?1|mol\s*dm\^?-?3|mol/dm3|mol\.l-1|molar)\s*(?:of\s*)?$", before)
    b = re.search(NUM + r"\s*(n|normal)\s*(?:of\s*)?$", before)
    c = re.search(NUM + r"\s*(?:wt\.?\s*%|%\s*\(?w/w\)?|mass\s*%|%\s*wt\.?|%|w/v\s*%|%\s*\(?w/v\)?)\s*(?:of\s*)?(?:aqueous\s*)?$", before)
    d = re.search(r"^\s*\(?\s*" + NUM + r"\s*(m|mol/l|mol\s*l\^?-?1|mol\s*dm\^?-?3)\b", after)
    if a:
        mol, basis = float(a.group(1).replace(",", ".")), "molar"
    elif b and eq:
        mol, basis = float(b.group(1).replace(",", ".")) / eq, "normal"
    elif c and mw:
        p = float(c.group(1).replace(",", "."))
        mol, basis = p * 10.0 * (1.0 + slope * p) / mw, "percent_approx"
    elif d:
        mol, basis = float(d.group(1).replace(",", ".")), "molar"
    return fam, (round(mol, 5) if mol is not None else None), basis, mixed


# ---------------------------------------------------------------- alloy family
def alloy_family(base, *labels):
    """A coarse, derived alloy family from the base metal and the substrate / alloy / designation strings.

    Mild and carbon steel stay apart as the papers name them; the class of a material for the experiments is its base
    metal (BaseMaterial)."""
    t = " ".join(str(x) for x in labels if x).lower()
    t = unicodedata.normalize("NFKC", t)
    b = str(base or "")
    if b == "Fe":
        # iron-base metallic glasses (Fe81B13.5Si3.5C2, Fe78B13Si9) are neither iron
        # nor steel
        if re.search(r"metallic glass|glassy alloy|amorphous alloy", t):
            return "Fe-base metallic glass"
        if re.search(r"\blafe\d", t):        # LaFe11Co0.7Si1.3, a magnetocaloric intermetallic
            return "Fe-base intermetallic"
        if re.search(r"stainless|(?<!\d)(30[124]|31[06]|32[01]|430|410|420|2205|2507|904)(l|h|ss|ln)?(?![\d#])|13cr|"
                     r"duplex|austenitic|ferritic|martensitic|\bs3\d{4}\b|\bs4\d{4}\b|\d*kh18n\d+t?\b", t):
            return "stainless steel"        # 12Kh18N9T / 1Kh18N9T: the Russian 18Cr-9Ni-Ti austenitic grade
        # Fe-1Ti-20C (at%, 20 at% C, about 5 wt% C) has the carbon content of a cast iron
        if ("cast iron" in t or "ductile iron" in t or "grey iron" in t or "gray iron" in t
                or re.search(r"\bfe-\d+ti-\d+c\b", t)):
            return "cast iron"
        if re.search(r"\b(api|x[- ]?(42|52|56|60|65|70|80|100|120)|n[- ]?80|p[- ]?110|j[- ]?55|l[- ]?80|k[- ]?55|"
                     r"t[- ]?95|q125|pipeline|tubing|casing)\b", t):
            return "pipeline / OCTG steel"
        if re.search(r"galvani[sz]ed", t):
            return "galvanized steel"
        # "iron" in the paper's words, but a steel grade named (a 1018 electrode "iron (electrode pattern
        # 44-1018MS)", the Chinese carbon steel grade "A3 iron"): the grade decides, as for the steels below
        if re.search(r"\b(pure iron|armco|iron|fe)\b", t) and "steel" not in t and not re.search(r"1018|44-?0?18\s?ms|\ba3\b", t):
            return "iron"
        if re.search(r"rebar|reinforc|\bhpb ?235\b", t):
            return "reinforcing steel"      # HPB235: hot-rolled plain bar for reinforcement (GB 1499.1)
        if re.search(r"mild|low[- ]carbon|soft steel|cold[- ]rolled|\bcrs\b|\bst[ .-]?3\b|ст3|\bct3\b|st[ -]?37|"
                     r"q-?235|\ba3\b|s235|10(08|10|18|20)|44-?0?18\s?ms|c38|\bms\b|08kp|\b20#|steel 20\b|st\.? ?20\b|\b20 steel|"
                     r"st[ -]?12\b|ordinary steel|\bsteel[- ]3\b", t):
            return "mild steel"
        if re.search(r"carbon|c[- ]steel|\bcs\b|1045|45#|xc48|a106|a36|q345|16mn", t):
            return "carbon steel"
        return "steel (other)"
    if b == "Cu":
        # copper-nickel before the ratio pattern "dd/dd" of brass: "Cu-Ni (90/10)", "CuNi 90/10" and
        # "Cu-5Ni", "Cu–5Ni" are copper, not brass
        if re.search(r"brass|\bcu\s?[-–]?\s?\d*\s?zn", t):
            return "brass"
        if re.search(r"cupronickel|\bcu\s?[-–]?\s?\d*\s?ni|copper[- ]nickel", t):
            return "copper-nickel"
        if re.search(r"bronze|\bcu\s?[-–]?\s?\d*\s?(sn|al)", t):
            return "bronze"
        if re.search(r"\d\d/\d\d", t):
            return "brass"
        return "copper"
    if b == "Al":
        # (?!\d) instead of \b: "6061Al-15 vol% SiC" is AA6061
        m = re.search(r"\b(?:aa|al|a|en aw[- ]?)?\s?([1-8])\d{3}(?!\d)", t)
        if m:
            return f"Al {m.group(1)}xxx"
        if re.search(r"alloy|al[- ]?(si|cu|mg|zn|li)", t):
            return "Al alloy (other)"
        return "aluminium"
    if b == "Mg":
        m = re.search(r"\b(az\d{2}[a-z]?|am\d{2}|we\d{2}|ze\d{2}|zk\d{2}|e21|el21|mg[- ]?ca|lz\d+|az\d+)\b", t)
        if m:
            return "Mg " + m.group(1).upper()
        # AM60B is AM60; "CPMgCa0.45Mn0.01" is the Mg-Ca family
        m = re.search(r"\bam(\d{2})[a-z]\b", t)
        if m:
            return "Mg AM" + m.group(1)
        if re.search(r"mg-?ca\d", t):
            return "Mg MGCA"
        # an alloy without a grade the pattern above knows (MA8, GW103, LAZ931, Mg-Al-Zn-Mn, Mg-0.5Zr): not with
        # pure and commercially pure magnesium
        if re.search(r"alloy|\bma8\b|\bgw\d+|\blaz\d+|\bmg[- ]?\d*\.?\d*\s?%?\s?(al|zn|zr|gd|y|nd|mn|li)(?![a-z])", t):
            return "Mg alloy (other)"
        return "magnesium"
    if b == "Zn":
        return "zinc"
    return b or ""

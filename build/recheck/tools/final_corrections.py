"""Final correction of ExCorr 2.0: the decisions of 2026-11-23 to 2026-11-25 as a list of corrections per row.

    python -I -X utf8 tools/final_corrections.py [--data TABLE.parquet] [--out DIR] [--drop-orphans]

The rules below turn the decisions on scope into proposals per paper and
kind: `final_review.csv`, one line per rule and paper, with a column `decision` that a chemist can fill
(`out`, `keep`); a filled decision wins over the proposal. `final_corrections.csv` then lists the rows:

    sample_id, DOI, IE, action, field, value, rule, reason
    action `out`:    the row stays in the table and leaves the default filter (flag `out_<rule>`);
    action `set`:    the field gets the value (empty for a cleared field);
    action `append`: the value is appended to the field (a note in other_condition).

`build_v2_0.py` reads `final_corrections.csv` and checks DOI and IE of every row against the table. The script reads
the released table, which is the build's own output; every rule therefore gives the same lines on a table that has
the corrections already (the unit rule recognises its own note). It never touches the five papers of the first
hand-checked sample (AUDIT_SAMPLE) before their error rate is counted.

Rules
- theta      a surface coverage is not an efficiency:
             values whose column is a coverage (theta) and is not also called an efficiency go out. A coverage
             column printed in percent is a review line (proposal out).
- blank      the blank must match the test in everything but the compound: values the earlier
             runs kept although their note says the blank is of another temperature or time go out.
- method     an efficiency from another quantity than a corrosion rate stays only if that quantity is roughly
             proportional to the corrosion. Proposals per kind, see KINDS.
- isomer     tolyltriazole stays only where the paper states which isomer was tested, so that one SMILES describes
             it; otherwise out.
- unit       a concentration whose printed unit cannot be right: value and unit empty, the print in
             other_condition.
- single     single rows found by the passes (coating pass: 0201-10).

The theta rule also reads
the text around the column label and does not take `theta_` for `eta_`; review lines are keyed by the DOI in
lower case; a decision other than out or keep stops the script, and so does a filled decision whose line is gone;
the unit rule gives the same lines on a corrected table; kinds for the dichromate mass-transfer system and for
metal analysed after a polarisation run; SVET is tested before the currents at a fixed potential.
Papers whose coverage column
is printed as an efficiency stay (THETA_IS_EFFICIENCY); single rows the patterns cannot find are listed in ROWS;
the tolyltriazole of 10.1108/00035590010354177 is named as the 5-methyl isomer by the paper and stays, with that
structure; the limiting currents of an anodic dissolution under galvanostatic polarisation go out; the kinds are
looked for in every block.
Anodic currents at a fixed potential written as
"anodic (RDE) current (density) at" or "reduction of anodic current" are the kind "current at a fixed potential";
kinds of ROWS carry " (listed by id)"; in_default counts valid rows and rows out by these corrections.
One reading of the coverage rule (stated
above THETA_IS_EFFICIENCY; s0010-938x(99)00066-9 out, 1282-01 out with its twin, five rows whose number the text
prints as an efficiency kept); M2301-008 out, M2301-009 kept; M1794-001 out; SETS (Method of the quoted M1323 rows,
(Z)-oleate) and NOTES (paper_inconsistent of the D-cystine rows).
Tolyltriazole: the isomer rule as stated above TTA_STATED; the 75 rows of 10.1108/00035590010354177 go out and keep
their structure and name.
"""
import re
import sys
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent.parent
AUDIT = HERE.parent
DATA = Path(sys.argv[sys.argv.index("--data") + 1]) if "--data" in sys.argv else AUDIT / "corrected" / "v2_0" / "excorr_v2_0.parquet"
OUTDIR = Path(sys.argv[sys.argv.index("--out") + 1]) if "--out" in sys.argv else HERE
# the audit sample of 2026-11-24: not corrected before the rate is counted
AUDIT_SAMPLE = {"10.1016/j.molliq.2017.11.142", "10.3390/molecules27061778", "10.3390/molecules21060714",
                "10.1007/s11696-024-03763-1", "10.1016/j.apsusc.2019.143582"}

TH = r"θ|Θ|ϑ|\btheta\b|coverage"
EFF_WORD = r"\bie\b|i\.e\.|η|\beta\b|inh|effic|\bp\b|\bz\b|protect|\bpe\b"       # the column is called an efficiency
EFF = EFF_WORD + r"|%"
UNIT_NOTE = re.compile(r"concentration printed as [^;]*?, a unit that cannot be right")
# The rule on coverages (one reading for every paper): a coverage value stays only where the paper itself presents that number as an inhibition
# efficiency, in a column header or caption, in a sentence that names that table's values the efficiency, or in a
# sentence that prints the number (rounded or not) as an efficiency; a general sentence that efficiencies "can be
# seen" from a table of coverages, or that theta is approximately the efficiency, does not count.
# Papers that print their coverage column as an efficiency in this sense (read in the paper by the audits): they stay
THETA_IS_EFFICIENCY = {
    "10.1002/sia.5767": "Table 4: the two headers are swapped; the text calls these values inhibition efficiencies (96.88 %, 90.52 %)",
    "10.1590/s0104-66322007000400008": "caption of Table 1: 'the ICE (theta) values', ICE being the inhibition corrosion efficiency",
    "10.1016/j.jcis.2017.06.075": "theta_R and theta_i are the paper's symbols for efficiencies (Eq. 2 in percent; 'corrosion inhibition efficiency')",
    "10.1134/s2070205120040048": "p. 9: 'The calculated corrosion inhibition efficiency ... presented in Table 4', which holds only theta",
    "10.4028/www.scientific.net/msf.289-292.1237": "caption of Table 2: 'corrosion rate and protection degree results', theta = 1 - V/V0",
    "10.1016/j.apsusc.2010.04.085": "'inhibition efficiency theta_p %'",
}
# 10.1016/s0010-938x(99)00066-9 is not in the list: Table 1 heads the column '%theta',
# the text defines it as a coverage, and the only link is that the efficiencies 'can be clearly seen from Table 1'
# (the same evidence that keeps 10.1002/jccs.200300138 out). Its 16 rows go out by the pattern.
# single rows the patterns cannot find, each read in the paper:
# (rule, kind, proposal, why, sample ids)
ROWS = [
    ("theta", "value from a coverage (theta) column", "out", "a surface coverage is not taken as an efficiency",
     ["M0023-001", "M0023-002", "M0023-003", "M0023-004", "M0023-005", "M0023-006",      # Table 2 is 'Surface Coverage for Inhibitors'
      "0248-00", "0248-01",                                                              # 'theta (%)' of the film from Rt, no efficiency printed
      "1279-01", "1282-01"]),                     # a printed efficiency range replaced by theta x 100 (twins, Table 3)
    ("theta", "coverage value the text prints as an efficiency", "keep",
     "10.1016/j.jcis.2007.01.003, p. 5: 'The maximum IE% obtained for 0.5 mM ATA was 83% after 24 days, increasing to 90%'",
     ["CD02635", "CD02636"]),
    ("theta", "coverage value the text prints as an efficiency", "keep",
     "10.1016/s0010-938x(03)00150-1: the text prints these numbers as efficiencies ('about 19 until 76%', "
     "'about 98% and 100%'); the stored value is the table's coverage x 100, the same number unrounded",
     ["M1446-001", "M1446-002", "M1446-012", "M1446-016"]),
    ("theta", "coverage value the text prints as an efficiency", "keep",
     "10.1007/s10800-006-9204-1: the text prints this number as the efficiency ('up to 96%')",
     ["M0168-010"]),
    ("blank", "blank of another temperature or time", "out", "the blank differs from the test in more than the compound",
     ["M2301-002", "M2301-003", "M2301-005", "M2301-006",      # one blank Rct, measured after 1 h, for every immersion time
      "M2301-008",                                             # Table 2, 24 h against the blank of 1 h
      "M0852-001", "M0852-002", "M0852-005", "M0852-006", "M0852-007", "M0852-008"]),      # blank: the specimen before the addition
    ("blank", "blank of the same time", "keep", "Table 2: the blank without a time is the 1 h blank of the paper, as this row",
     ["M2301-009"]),
    ("method", "mass loss under an impressed current", "out",
     "the dissolution is set by the impressed current (Faraday), not by the corrosion",
     ["M0534-005", "M0534-006", "M0534-007", "M0534-008"]),                                # mass loss after voltage-pulse anodic activation
    ("method", "current at a fixed potential", "out",
     "a current at an applied potential (or a peak or partial current); it follows the corrosion rate only if the "
     "inhibitor leaves the Tafel slopes and the corrosion potential unchanged",
     ["0800-04", "1216-02", "1311-13", "1326-04"]),                                        # currents at +50 mV, efficiency computed by the recheck
    ("method", "no method, dose or medium for the value", "out",
     "the paper gives no method, concentration or medium for this number (the only conditions nearby belong to the SEM "
     "images of Fig. 1)", ["M1794-001"]),
    # material pass of the ExCorr blocks (part 2, 2026-11-25): kinds of the number 'other' (ie_kind) decided by the method rule
    ("method", "area under a cyclic voltammogram", "out",
     "the efficiency comes from the charge under a cyclic voltammogram: a dissolution forced by the potential sweep, "
     "as a current at an applied potential, not the corrosion rate (material pass: 'eta_c', Table 3)",
     ["CD04644", "CD04645", "CD04646", "CD04647", "CD04648"]),
    ("method", "thermometric reaction number", "keep",
     "reaction number of the thermometric method (temperature rise per time of the corrosion reaction): the heat of "
     "the corrosion, roughly proportional to its rate (material pass: Table 2, thermometric 303 K column)",
     ["CD04044", "CD04045", "CD04046", "CD04047", "CD04048"]),
    # M1837 (10.1108/00035590310471804) is not in this list: its Fig. 1 draws TTA as 5-methyl-1H-benzotriazole
     # 'Tolytriazole (TTA)', no position
]
# single cells set by id (sample ids, field, value, note). The note goes to
# `changes` (and, where the field is inferred, to inferred_fields / inferred_reason).
OLEATE_NA = "CCCCCCCC/C=C\\CCCCCCCC(=O)[O-].[Na+]"
OLEATE_MHEA = "CCCCCCCC/C=C\\CCCCCCCC(=O)[O-].C[NH2+]CCO"
# bipy1: 10.1108/00035590210419335 prints for
# bipy1 (N,N-bis(3,5-dimethylpyrazol-1-ylmethyl)butylamine) the values these rows hold (Tables I and II, 1e-3 and
# 5e-4 M; the recheck's locators say bipy1; the impedance value exists for bipy1 only); the structure was that of
# bipy3, the ethanolamine compound, whose printed values (97.0, 91.3, 99.4, 95.5) the rows do not hold
BIPY1 = ["0524-00", "0524-01", "0524-02", "0524-A001", "0524-A021"]
BIPY1_WHY = ("[material pass 2026-11-25: the values are those of bipy1 in Tables I and II at 1e-3 and 5e-4 M (the "
             "recheck's locators say bipy1; the impedance value exists for bipy1 only); the structure was bipy3, the "
             "ethanolamine compound, whose printed values are 97.0, 91.3, 99.4, 95.5]")
# 1106-00..04: the experimental section prints "The concentration of 44NIN
# was 0.2-1.0 mM"; table and figure labels say uM, and the rows stored 0.0002-0.001 mM (an azo dye giving 47-89 % at
# 0.2-1 uM is implausible). Stored as mM, with a paper_inconsistent note; the name lost its opening bracket.
C44NIN = ("Operating_Concentration_mM: x 1000 [the experimental section prints 'The concentration of 44NIN was "
          "0.2-1.0 mM'; Table 1 and the figures say uM; audit 3, 2026-11-26]")
SETS = [
    *[([f"1106-0{k}"], "Operating_Concentration_mM", v, C44NIN, None)
      for k, v in enumerate(["0.2", "0.4", "0.6", "0.8", "1.0"])],
    ([f"1106-0{k}" for k in range(5)], "IUPAC", "4-(4-nitrophenylazo)-1-naphthol",
     "IUPAC: opening bracket restored [audit 3, 2026-11-26]", None),
    (BIPY1, "SMILES", "CCCCN(Cn1nc(C)cc1C)Cn1nc(C)cc1C", "SMILES: bipy3 -> bipy1 " + BIPY1_WHY, None),
    (BIPY1, "IUPAC", "N,N-bis(3,5-dimethylpyrazol-1-ylmethyl)butylamine", "IUPAC: bipy3 -> bipy1 " + BIPY1_WHY, None),
    # M1323 (10.1016/j.molstruc.2012.11.013, Table 5 without a method): corrected by id. 57 (2-HBP) is
    # the 1e-4 M polarisation value of 10.1007/s11771-013-1488-9 (M0403-001), 81 (3-HBP) that of
    # 10.1080/01932691.2012.712006, Table 1 (M1778-005); 73 (4-HBP) has no source on file, so M1323-009 keeps "other"
    (["M1323-007"], "Method", "potentiodynamic polarization",
     "Method: other -> potentiodynamic polarization [57 is the 1e-4 M polarisation efficiency of 2-HBP in "
     "10.1007/s11771-013-1488-9 (M0403-001), quoted here; audit 3, 2026-11-26]", None),
    (["M1323-008"], "Method", "potentiodynamic polarization",
     "Method: other -> potentiodynamic polarization [81 is the 1e-4 M polarisation efficiency of 3-HBP in "
     "10.1080/01932691.2012.712006, Table 1 (M1778-005), quoted here; audit 3, 2026-11-26]", None),
    (["M0721-001", "M0721-003", "M0721-004", "M0721-005", "M0721-009", "M0721-010", "M0721-011"], "SMILES", OLEATE_NA,
     "SMILES: double bond set to Z (oleate is cis by definition; the paper draws no stereo) [audit against the papers 2026-11-25]",
     "smiles: oleate is the (Z) isomer by definition; the paper does not draw the double bond"),
    (["M0082-001", "M0082-002", "M0082-003", "M0082-004", "M0082-005"], "SMILES", OLEATE_MHEA,
     "SMILES: double bond set to Z (oleate is cis by definition; the paper draws no stereo) [audit against the papers 2026-11-25]",
     "smiles: oleate is the (Z) isomer by definition; the paper does not draw the double bond"),
]
# notes on a self-contradiction or on the evidence, appended to paper_inconsistent (sample ids, note)
NOTES = [
    ([f"1106-0{k}" for k in range(5)], "concentration printed as mM in the experimental section (0.2-1.0 mM) and as uM "
     "in Table 1 and the figures; stored as mM"),
    (["M0453-001", "M0453-002", "M0453-003", "M0453-004", "M0453-013", "M0453-014", "M0453-015", "M0453-016",
      "M0453-017", "M0453-018", "M0453-019", "M0453-020"],
     "the 2023 paper of the same group (10.1007/s12678-023-00830-1) prints the same values for L-cystine; this paper "
     "names D-cystine"),
    # 2026-12-02 (stereo run and its independent check)
    ([f"M1523-00{k}" for k in range(1, 10)], "the name says 3-(4-((Z)-indolin-3-ylideneamino)phenylimino)indolin-2-one "
     "(4-phenylene, one indolin-3-ylidene without the 2-oxo group); the synthesis uses o-phenylenediamine and isatin; "
     "the structure follows the synthesis"),
]
# The isomer rule: a tolyltriazole row stays only where the paper states for the tested
# material which isomer it is (or draws it), so that one SMILES describes it; otherwise it goes out (out_isomer).
# Rows whose name says "tolyltriazole" are out unless their paper is in TTA_STATED; papers whose rows name the isomer
# themselves (5-methyl-1H-benzotriazole, 4-methyl-1H-benzotriazole) are not touched by the pattern.
# 10.1108/00035590010354177 (75 rows): the 5-methyl isomer is named only in a sentence of the introduction about
# earlier work (p. 2), the experimental part says "Aldrich grade TTA (C6H3CH3N2NH)", a formula of both isomers: not
# unambiguous, so out. The rows keep the structure and name they had.
TTA_STATED = {            # DOI -> where the paper states or draws the isomer of the tested material
    "10.1108/00035590310471804": "Fig. 1 (p. 2) draws TTA as 5-methyl-1H-benzotriazole, the rows' structure (audit 3, A1)",
}
TTA_OUT_PAPERS = {"10.1108/00035590010354177": "the paper writes 'tolyltriazole (5-methyl benzotriazole, TTA)', the name of the "
                                              "trade product, and in the experimental part 'Aldrich grade TTA': not unambiguous"}
# kinds of efficiencies that do not come from a corrosion rate: (kind, pattern, methods the pattern is looked for
# in or None for all, proposal, why). The pattern is searched in other_condition (for the kinds that stay, also in
# the locator). The first kind that matches a row counts.
KINDS = [
    ("OCP slope", r"log t slopes", None, "out",
     "rate of growth or destruction of an oxide film from the slope of the open-circuit potential; not a corrosion rate"),
    ("pitting charge or time", r"charge to reach|until pit initiation|integral pitting charge", None, "out",
     "charge or time to pit initiation under an applied current or scan; not a corrosion rate"),
    ("mass loss under an impressed current", r"galvanostatically polarized|weight loss after .* galvanostatic|"
     r"exposure by galvanostatic|impressed-current", None, "out",
     "the dissolution is set by the impressed current (Faraday), not by the corrosion"),
    ("AFM roughness", r"\bafm\b.*roughness|roughness ra", None, "out",
     "surface roughness is not proportional to the corrosion rate"),
    ("charge at a constant potential difference", r"constant potential difference", None, "out",
     "charge of a polarisation current between two electrodes at a fixed potential difference; not a corrosion rate"),
    ("SECM", r"\bsecm\b", None, "out", "local probe current, qualitative"),
    ("SVET", r"\bsvet\b", None, "review",
     "ionic currents above the surface: quantitative, but only part of the current is captured"),
    ("current at a fixed potential", r"chronoamperometry|potentiostatic for 60 s|cathodic current vs blank|"
     r"cathodic current density at|cathodic current density ic at|current density at 0 v|decrease of anodic current at|"
     r"anodic peak current|maximal cathodic current|"
     r"anodic (?:rde )?currents?(?: density)? at|reduction of anodic current", None, "out",
     "a current at an applied potential (or a peak or partial current); it follows the corrosion rate only if the "
     "inhibitor leaves the Tafel slopes and the corrosion potential unchanged"),
    ("limiting current of an anodic dissolution", r"limiting currents? of galvanostatic", None, "out",
     "limiting current of the anodic dissolution under galvanostatic polarisation (electropolishing): set by mass "
     "transport under the applied current, not by the corrosion"),
    ("limiting current", r"limiting current il", None, "review",
     "limiting current of a pitting couple of two like electrodes: a dissolution rate in a couple"),
    ("mass-transfer limited dissolution in dichromate", r"k2cr2o7|dichromate", ["other"], "review",
     "rate of the diffusion-controlled dissolution of the metal in acidified dichromate under flow (a mass-transfer "
     "study): a dissolution rate, but not of free corrosion in the medium of use"),
    ("EIS under an applied potential", r"potentiostatic at eocp", None, "out",
     "impedance away from the corrosion potential (as a current at an applied potential)"),
    ("dissolved metal after a polarisation run", r"after (the )?(anodic |potentiodynamic )?polari[sz]ation", ["other"], "out",
     "metal found in the solution after a polarisation run: the dissolution is forced by the polarisation, as for a "
     "mass loss under an impressed current"),
    ("dissolved metal", r"\baas\b|icp|dissolved (fe|iron|al|zn|cu)|fe2\+ (dissolved|determined|measured)|"
     r"colorimetr|spectrophotometr|absorbance|metal content|aesec|solution assay|cu in solution|metal ions in the solution|"
     r"dissolution; aas|cu dissolution|ie_aa\b|solvent analysis", ["other"], "keep",
     "metal found in the solution: a direct measure of the metal loss"),
    ("thickness or mass loss by another technique", r"thin layer activation|\bqcm\b|etch rate|removal \(etch\) rate|"
     r"optical mean dissolution|thickness change", ["other"], "keep", "a direct measure of the metal loss"),
    ("galvanic current of a couple", r"galvanic current|zra mean|total current", ["other"], "keep",
     "current between the coupled metals: the rate of the galvanic corrosion"),
]


# a kind of ROWS gets its own name, so that a decision on a listed line never applies to a pattern line of the same
# paper and kind as well
LISTED = " (listed by id)"


def review_line(rule, doi, kind, rows, proposal, why, example):
    # in_default: the rows that are valid values or are taken out only by these corrections (value_ok or a flag
    # out_*), i.e. what the line takes out of the valid values. On a table without value_ok (before
    # 2026-11-25), its default_filter.
    if "value_ok" in rows:
        ok = rows.value_ok | rows.scope_flags.fillna("").str.contains("out_")
    else:
        ok = rows.default_filter
    return dict(rule=rule, DOI=doi, kind=kind, rows=len(rows), in_default=int(ok.sum()),
                proposal=proposal, decision="", why=why, example=str(example)[:160].replace("\n", " "))


def key_of(rule, doi, kind):
    return (rule, str(doi).lower(), kind)


def main():
    d = pd.read_parquet(DATA)
    d["sample_id"] = d.sample_id.astype(str)
    doi = d.DOI.fillna("").astype(str)
    protected = doi.str.lower().isin(AUDIT_SAMPLE)
    oc = d.other_condition.fillna("").astype(str)
    loc = d.locator.fillna("").astype(str)
    review, tag = [], {}          # tag: sample_id -> key of the review line that covers the row (the first rule wins)

    def add(rule, kind, mask, proposal, why, example_col="other_condition"):
        mask = mask & ~protected
        paper = doi.where(doi != "", "(no DOI) " + d.References.fillna("").astype(str).str.slice(0, 60))
        for p, g in d[mask].groupby(paper[mask].str.lower()):
            review.append(review_line(rule, paper[g.index[0]], kind, g, proposal, why, g[example_col].iloc[0]))
            for s in g.sample_id:
                tag.setdefault(s, key_of(rule, p, kind))

    ids = d.sample_id
    listed = {}
    for rule, kind, proposal, why, rows in ROWS:
        missing = sorted(set(rows) - set(ids))
        assert not missing, f"ROWS names rows the table does not have: {missing}"
        listed.setdefault(rule, set()).update(rows)
    eff_paper = doi.str.lower().isin(THETA_IS_EFFICIENCY)
    # ---- theta
    col = loc.str.extract(r"column '([^']*)'")[0].fillna("")
    rest = loc.str.replace(r"column '[^']*'", " ", regex=True)          # the text around the column label
    c_th = col.str.contains(TH, case=False)
    r_th = rest.str.contains(r"θ|Θ|ϑ|\btheta(_|\b)|\(theta\)|coverage", case=False)
    r_eff = rest.str.contains(r"(?<!th)eta_|effic|η|inhibition", case=False) | rest.str.contains(r"\bIE\b|IE\s?%|%\s?IE")
    cut = col.str.contains("coverage and in", case=False)      # a cut-off label: "coverage and inhibition efficiency"
    th = ((c_th & ~col.str.contains(EFF, case=False)) | (r_th & ~r_eff & ~col.str.contains(EFF_WORD, case=False) & ~c_th)) & ~cut
    pct = c_th & col.str.contains("%") & ~col.str.contains(EFF_WORD, case=False) & ~cut & ~th
    th_all = (th | pct) & ~ids.isin(listed.get("theta", ()))
    add("theta", "value from a coverage (theta) column", th_all & ~eff_paper, "out",
        "a surface coverage is not taken as an efficiency", "locator")
    for p_, why_ in THETA_IS_EFFICIENCY.items():
        add("theta", "coverage column the paper prints as an efficiency", th_all & doi.str.lower().eq(p_), "keep", why_, "locator")
    for rule, kind, proposal, why, rows in ROWS:
        if rule == "theta":
            add(rule, kind + LISTED, ids.isin(rows), proposal, why, "locator")
    # ---- blank
    bl = oc.str.contains(r"no blank at this|vs blank icorr at 8 h", case=False) | \
        (oc.str.contains(r"IE against the blank measured after 1 h", case=False) & (d.duration_h.fillna(-1) != 1))
    add("blank", "blank of another temperature or time", bl & ~ids.isin(listed.get("blank", ())), "out",
        "the blank differs from the test in more than the compound")
    for rule, kind, proposal, why, rows in ROWS:
        if rule == "blank":
            add(rule, kind + LISTED, ids.isin(rows), proposal, why, "locator")
    # ---- method kinds
    meth = d.Method.fillna("").astype(str)
    left = ~ids.isin(listed.get("method", ()))
    for rule, kind, proposal, why, rows in ROWS:
        if rule == "method":
            add(rule, kind + LISTED, ids.isin(rows), proposal, why, "locator")
    for kind, pat, methods, proposal, why in KINDS:
        text = (oc + " | " + loc) if proposal == "keep" else oc
        m = text.str.contains(pat, case=False) & left
        if methods:
            m &= meth.isin(methods)
        left &= ~m
        add("method", kind, m, proposal, why)
    # ---- isomer mixture
    tta = d.IUPAC.fillna("").str.contains(r"toly?l?triazole", case=False)
    stated = doi.str.lower().isin(TTA_STATED)
    iso = tta & ~stated & ~ids.isin(listed.get("isomer", ()))
    add("isomer", "tolyltriazole without the isomer", iso & ~doi.str.lower().isin(TTA_OUT_PAPERS), "out",
        "the paper does not state which isomer was tested (4- and 5-methyl, or the mixture): no unambiguous SMILES", "IUPAC")
    for p_, why_ in TTA_OUT_PAPERS.items():
        add("isomer", "tolyltriazole, isomer not stated for the tested material", iso & doi.str.lower().eq(p_), "out", why_, "IUPAC")
    for p_, why_ in TTA_STATED.items():
        add("isomer", "tolyltriazole, isomer stated", tta & doi.str.lower().eq(p_), "keep", why_, "IUPAC")
    for rule, kind, proposal, why, rows in ROWS:
        if rule == "isomer":
            add(rule, kind + LISTED, ids.isin(rows), proposal, why, "IUPAC")
    # ---- single rows
    add("single", "blank without the oxide layer of the test specimen (coating pass)", d.sample_id.eq("0201-10"), "out",
        "efficiency against untreated magnesium, the film is on a heat-formed MgO layer", "locator")

    rv = pd.DataFrame(review)
    f = HERE / "final_review.csv"
    dec = {}
    if f.exists():      # keep decisions a chemist has filled in
        old = pd.read_csv(f, dtype=str, keep_default_na=False)
        for r in old.itertuples():
            v = r.decision.strip().lower()
            if v:
                if v not in ("out", "keep"):
                    sys.exit(f"final_review.csv: decision '{r.decision}' ({r.rule}, {r.DOI}, {r.kind}) is neither out nor keep")
                dec[key_of(r.rule, r.DOI, r.kind)] = v
    keys = {key_of(r.rule, r.DOI, r.kind) for r in rv.itertuples()}
    orphans = sorted(set(dec) - keys)
    if orphans and "--drop-orphans" not in sys.argv:
        sys.exit("final_review.csv holds decisions for lines the rules no longer produce (rerun with --drop-orphans to "
                 f"drop them): {orphans}")
    rv["decision"] = [dec.get(key_of(r.rule, r.DOI, r.kind), "") for r in rv.itertuples()]
    rv = rv.sort_values(["rule", "proposal", "rows", "DOI", "kind"], ascending=[True, True, False, True, True])
    rv.to_csv(OUTDIR / "final_review.csv", index=False, encoding="utf-8")
    final = {key_of(r.rule, r.DOI, r.kind): (r.decision or r.proposal) for r in rv.itertuples()}
    why_of = {key_of(r.rule, r.DOI, r.kind): r.why for r in rv.itertuples()}

    out = []
    for s, key in tag.items():
        if final[key] == "out":
            out.append(dict(sample_id=s, action="out", field="", value="", rule=key[0], reason=f"{key[2]}: {why_of[key]}"))
    # ---- units that cannot be right: cleared, the print goes to other_condition. On a table that has the
    # correction already the note in other_condition is the mark, and the same lines are written again.
    unit = d.conc_unit.fillna("").astype(str)
    bad = ((unit.str.contains(r"mmol/cm3") & doi.str.lower().eq("10.1002/maco.200704101"))
           | (unit.str.contains(r"mol") & (d.conc_mM > 3000) & (d.MW > 150))) & ~protected
    done = oc.str.contains(UNIT_NOTE) & ~bad & ~protected
    for r in d[bad | done].itertuples():
        note = (UNIT_NOTE.search(r.other_condition).group(0) if UNIT_NOTE.search(str(r.other_condition or ""))
                else f"concentration printed as {r.conc_value} {r.conc_unit}, a unit that cannot be right")
        out.append(dict(sample_id=r.sample_id, action="set", field="conc_value", value="", rule="unit", reason=note))
        out.append(dict(sample_id=r.sample_id, action="set", field="conc_unit", value="", rule="unit", reason=note))
        out.append(dict(sample_id=r.sample_id, action="append", field="other_condition", value=note, rule="unit", reason=note))
    # single cells set by id, and notes
    for sids, field, value, note, inferred in SETS:
        missing = sorted(set(sids) - set(ids))
        assert not missing, f"SETS names rows the table does not have: {missing}"
        for s in sids:
            if s in set(ids[protected]):
                continue
            out.append(dict(sample_id=s, action="set", field=field, value=value, rule="single", reason=note))
            out.append(dict(sample_id=s, action="append", field="changes", value=note, rule="single", reason=note))
            if inferred:
                out.append(dict(sample_id=s, action="append", field="inferred_fields", value=inferred.split(":")[0],
                                rule="single", reason=inferred))
                out.append(dict(sample_id=s, action="append", field="inferred_reason", value=inferred, rule="single", reason=inferred))
    for sids, note in NOTES:
        missing = sorted(set(sids) - set(ids))
        assert not missing, f"NOTES names rows the table does not have: {missing}"
        for s in sids:
            out.append(dict(sample_id=s, action="append", field="paper_inconsistent", value=note, rule="single", reason=note))
    c = pd.DataFrame(out)
    dd = d.set_index("sample_id")
    c.insert(1, "DOI", c.sample_id.map(dd.DOI).fillna(""))
    c.insert(2, "IE", c.sample_id.map(dd.IE))
    c.to_csv(OUTDIR / "final_corrections.csv", index=False, encoding="utf-8")

    pd.set_option("display.width", 220)
    print("table:", DATA, "| review lines:", len(rv), "| corrections:", len(c), "| decisions filled:", len(dec))
    print(rv.groupby(["rule", "kind", "proposal"]).agg(papers=("DOI", "size"), rows=("rows", "sum"),
                                                        in_default=("in_default", "sum")).to_string())
    o = c[c.action == "out"]
    print("\nrows out:", len(o), "of them in the default filter of this table:", int(dd.default_filter.reindex(o.sample_id).sum()),
          o.rule.value_counts().to_dict(), "| by block:", dd.source_block.reindex(o.sample_id).value_counts().to_dict())
    print("rows with a cleared concentration:", int((bad | done).sum()), sorted(set(doi[bad | done])))
    hit = d[protected & (th | pct | bl | iso)]
    print("rows of the audit sample a rule would have hit (left alone):", len(hit))


if __name__ == "__main__":
    main()

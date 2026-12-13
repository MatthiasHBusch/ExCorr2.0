"""Row corrections from the material pass of the ExCorr blocks (part 2, 2026-11-25).

    python -I -X utf8 tools/matpass_fixes.py --data <excorr_v2_0.parquet> [--matpass DIR]

Reads the proposals of `row_checks.csv` (material pass, `mendeley/MATERIAL_PASS_PROTOCOL.md`) and sorts every one by
the rules decided after an independent check of the reading. Writes to the material-pass folder:

- `row_fixes.csv` (sample_id, field, old_value, new_value, rule, evidence): what the build applies
  (`build_v2_0.py`, block "Row corrections of the material pass"). The build stops if a row's value is no longer
  `old_value`. A rule ending in `_inferred` also marks the field in `inferred_fields` / `inferred_reason` (reason =
  evidence). Field `other_condition`: the evidence text is appended. Field `ie_computed`: the flag.
- `row_review.csv`: every proposal that is not applied here, with the reason; `needs_person` = yes where a person
  has to look, no where a rule decided against it or another file carries it (final_corrections.py, the class
  files of the coating pass).

`--data` is the table the proposals are checked against: a proposal whose old value is neither the table's value
nor (already applied) its new value goes to the review list. The decisions per paper below were taken from the
answer and its locator text (`at`) of the reading; where they could not be, the rows go to the review list.
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent.parent
MP = Path(sys.argv[sys.argv.index("--matpass") + 1]) if "--matpass" in sys.argv else HERE / "mendeley" / "material_pass"
DATA = Path(sys.argv[sys.argv.index("--data") + 1])

# ---------------------------------------------------------------- decisions per paper (slug), from the answer texts
# Temperature, "not stated" for this test: the value stays, marked inferred (rule 2) -- except where the paper prints
# no temperature anywhere (the locator text of the answer says so): cleared.
T_NOWHERE = {
    "10.1016_j.corsci.2019.108245": "no temperature printed anywhere",
    "10.1038_s41529-020-00148-z": "no temperature given (Methods)",
    "10.5006_3597": "no temperature printed (Experimental Procedures)",
    "10.1016_j.molstruc.2021.130206": "no test temperature printed (273.15 K only in the Gibbs-energy formula)",
    "10.1016_j.cdc.2020.100349": "no temperature stated (Sec. 2)",
}
# Temperature, "room temperature" in the experimental section while the results print the temperature of these
# measurements: the printed value stays, not inferred
T_PRINTED = {"10.1134_S2070205110060171": "Sec. 3.3 prints 298 K for the Icorr measurements at the various concentrations"}
# Temperature, "unclear" with one qualified value (rule 2): that value, inferred
T_QUAL = {
    "10.1016_j.corsci.2015.05.065": (30, "'around the room temperature of 30 C'"),
    "10.1016_j.corsci.2017.04.017": (30, "'room temperature of around 30 C'"),
    "10.1016_j.corsci.2022.110623": (27, "'All the tests were conducted at ~27 C'"),
    "10.1016_j.jallcom.2020.154949": (25, "298 +- 2 K in Table 4a for the same series"),
}
# Temperature, "unclear" because printed for another test or the paper's own data only: keep, inferred
T_TIED = {
    "10.1016_j.corsci.2003.09.031": "25 C printed in the weight-loss paragraph, the H2 vessel described next without one",
    "10.1016_j.electacta.2017.12.017": "25 C printed for the g-DEIS cell, not repeated for the CP/EIS runs",
    "10.1016_j.molliq.2020.112535": "298 K printed for the OCP and the PDP series, not for the EIS itself",
    "10.1016_j.molstruc.2022.132425": "Table 2 values equal the 293 K rows of Table 5",
}
# Duration, "not stated" / "unclear" (rule 3)
D_OTHER_TEST = {      # the old value is the time of another test, the paper says so: cleared
    "10.1016_j.apsusc.2005.03.231": "24 h is not the polarisation time (Sec. 3.2: 'shorter immersion time')",
    "10.1016_j.corsci.2004.06.001": "24 h is not the polarisation time (Sec. 3.2: shorter than for EIS)",
    "10.1016_j.molliq.2017.11.132": "the 3 h is the weight-loss time (Sec. 2.4)",
    "10.1016_j.molliq.2020.114063": "the 6 h is printed only for the weight-loss test and SEM/EDX",
    "10.1016_j.molliq.2020.114644": "the 6 h is printed for weight loss and UV-vis",
    "10.1016_j.molstruc.2020.128155": "the 6 h is stated only for the gravimetric solutions, FT-IR and SEM samples",
}
D_NOWHERE = {
    "10.1016_j.cej.2020.126863": "OCP immersion 'for a period of time', no duration printed",
    "10.1016_j.molliq.2022.118747": "no weight-loss immersion time printed (dataset values not found)",
}
D_TIED = {            # the paper ties the tests: keep, inferred
    "10.1007_s40735-016-0039-y": "EIS in the same cell and apparatus as PDP/EFM, 30 min OCP stated there",
    "10.1016_j.cdc.2021.100655": "EIS 'same conditions as the polarization curves' (30 min)",
    "10.1016_j.molliq.2020.114015": "EIS, EFM and PDP measured in sequence after 1 h immersion",
    "10.1016_j.jmrt.2020.02.033": "EIS run just after the polarisation curve (1800 s immersion)",
    "10.1016_j.matchemphys.2008.09.065": "10 min at OCP, then EIS, then PDP (sequence after one stated stabilisation)",
    "10.1016_j.mseb.2022.116232": "Table 6 (1/2 h) repeats the Table 1 values",
    "10.1108_00035590110695376": "ten days stated for the weight-loss method generally",
}
D_QUAL = {"10.1016_j.surfin.2020.100542": (1, "'approx. 1 h' (Sec. 2.2)")}
# pH, "unclear" with one qualified value (rule 4): that value, inferred (s0010-938x(02)00014-8: 'pH approx. 0 / 8',
# the value of each row from its answer)
PH_QUAL = {"10.1016_j.molliq.2016.03.064": "'pH ~ 2' (Sec. 1)", "10.1016_s0010-938x(02)00014-8": "'pH approx. 0 / 8' (Sec. 3.1)"}
# IE: the printed number against a cut or rounded row
IE_APPLY = {"0263-00": 56.5, "0047-72": 15.26, "0188-11": 99.96, "0019-00": 82.59, "0511-02": 94.18, "1099-00": 92.75}
BIPY = {"0524-00", "0524-01", "0524-02", "0524-A001", "0524-A021"}   # structure set to bipy1 (final_corrections.py)
# ie_kind other -> method rule, through final_corrections.py (listed by id)
IE_KIND_FC = {"CD04044", "CD04045", "CD04046", "CD04047", "CD04048", "CD04644", "CD04645", "CD04646", "CD04647", "CD04648"}
SI_NOT_ON_FILE = {"10.1016_j.corsci.2019.108245"}      # values located in "SI Table S5", supplement not on file (R7)

ROOM_NUM = re.compile(r"(?i)(?:room|ambient) temperature\s*\(\s*(?:±|\+-)?\s*(\d+(?:\.\d+)?)\s*(?:(?:±|\+-)\s*\d+(?:\.\d+)?\s*)?°?\s*C\b")
NUMF = ("Temperatue_Celsius", "duration_h", "pH", "IE")


def fnum(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return np.nan


def same(cur, val, numeric):
    if numeric:
        a, b = fnum(cur), fnum(val)
        return (np.isnan(a) and np.isnan(b)) or (not np.isnan(a) and not np.isnan(b) and abs(a - b) < 1e-9)
    return ("" if cur is None or (isinstance(cur, float) and np.isnan(cur)) else str(cur)) == str(val)


def fmt(x):
    return "" if x is None or (isinstance(x, float) and np.isnan(x)) else f"{float(x):g}"


def main():
    C = pd.read_csv(MP / "row_checks.csv", dtype=str, keep_default_na=False)
    DZ = pd.read_csv(MP / "doubts.csv", dtype=str, keep_default_na=False)
    d = pd.read_parquet(DATA)
    d["sample_id"] = d.sample_id.astype(str)
    d = d.set_index("sample_id")
    P = C[C.field != ""].copy()
    meth = d.Method.reindex(P.sample_id).fillna("").values
    P["method"] = meth
    flags = d.scope_flags.reindex(P.sample_id).fillna("").values
    P["flags"] = flags
    fixes, review = [], []

    def fix(r, field, new, rule, evidence, old=None):
        fixes.append(dict(sample_id=r.sample_id, field=field, old_value=r.old_value if old is None else old,
                          new_value=new, rule=rule, evidence=evidence))

    def rev(r, reason, person, proposed=None):
        review.append(dict(sample_id=r.sample_id, DOI=r.DOI, check=r.check, field=r.field, old_value=r.old_value,
                           proposed_value=r.new_value if proposed is None else proposed, needs_person=person,
                           reason=reason, answer=r.answer, at=r.at, note=r.note))

    # doubts that name the blank (R6): the rows they name, or every row of the paper
    blank_doubt = {}
    for z in DZ.itertuples():
        t = z.doubt
        if re.search(r"(?i)\bblank\b", t) and not re.search(r"(?i)concentration blank|blank in (the )?dataset", t):
            ids = set(re.findall(r"\b(CD\d{5}|\d{4}-A?\d{2,3})\b", t.split(":")[0]))
            for a, b in re.findall(r"\b(\d{4}-A?\d{2,3})\s+to\s+(\d{4}-A?\d{2,3})\b", t.split(":")[0]):
                ids |= {s for s in d.index[d.DOI.str.lower() == z.DOI.lower()] if a <= s <= b}
            blank_doubt.setdefault(z.slug, []).append((ids, t))

    for r in P.itertuples():
        f, a, at, s = r.field, r.answer, r.at, r.slug
        if r.sample_id not in d.index:
            rev(r, "row not in the table", "yes")
            continue
        cur = d.at[r.sample_id, f] if f in d.columns else None
        # -------------------------------------------------------------- conditions
        if f == "Temperatue_Celsius":
            m = ROOM_NUM.search(at) or ROOM_NUM.search(a)
            if r.new_value == "23.3" and s in T_PRINTED:
                rev(r, "room temperature in Sec. 2, but the temperature of this test is printed (audit 3, B2): "
                       + T_PRINTED[s] + "; the row's value stays", "no")
            elif r.new_value == "23.3" and m:                                    # R1: the number printed with it
                v = float(m.group(1))
                if not same(r.old_value, v, True):
                    fix(r, f, fmt(v), "T_rt_number", f"printed with room temperature: {at}")
                else:
                    rev(r, "room temperature printed with this number: the row has it already", "no", fmt(v))
            elif r.new_value == "23.3":
                fix(r, f, "23.3", "T_rt_23.3_inferred", f"the paper says room temperature ({at}); stored as 23.3 C")
            elif r.new_value == "" and a == "not stated":
                if s in T_NOWHERE:
                    fix(r, f, "", "T_nowhere_cleared", T_NOWHERE[s])
                else:
                    fix(r, f, r.old_value, "T_not_printed_for_test_inferred", f"not printed for this test ({at})")
            elif r.new_value == "" and a.startswith("unclear"):
                if s in T_QUAL:
                    v, q = T_QUAL[s]
                    fix(r, f, fmt(v), "T_qualified_inferred", f"printed as a qualified value: {q}")
                elif s in T_TIED:
                    fix(r, f, r.old_value, "T_tied_inferred", f"not printed for this test: {T_TIED[s]}")
                else:
                    rev(r, "temperature: a range or conflicting prints (rule 2: unchanged, for a person)", "yes")
            else:
                rev(r, "temperature: a proposal of no known kind", "yes")
        elif f == "duration_h":
            if r.new_value != "":
                fix(r, f, r.new_value, "duration_printed", f"printed for this test: {at}")
            elif r.old_value == "":
                rev(r, "duration: nothing to clear", "no")
            elif s in D_OTHER_TEST:
                fix(r, f, "", "duration_other_test_cleared", D_OTHER_TEST[s])
            elif s in D_NOWHERE:
                fix(r, f, "", "duration_nowhere_cleared", D_NOWHERE[s])
            elif s in D_TIED:
                fix(r, f, r.old_value, "duration_tied_inferred", f"not printed for this test: {D_TIED[s]}")
            elif s in D_QUAL:
                v, q = D_QUAL[s]
                fix(r, f, fmt(v), "duration_qualified_inferred", f"printed as a qualified value: {q}")
            else:
                rev(r, "duration: printed for another test of the same method family, or a conflict; the answer "
                       "does not tell whether the tests are tied (rule 3: for a person)", "yes")
        elif f == "pH":
            if r.new_value != "":
                fix(r, f, r.new_value, "pH_printed", f"printed for the test solution: {at}")
            elif r.old_value in ("0", "-0", "0.0") and a == "not stated":
                fix(r, f, "", "pH_nominal_cleared", "nominal pH of the acid, not printed for the test solution")
            elif a == "not stated":
                fix(r, f, "", "pH_not_printed_cleared", f"not printed for the test solution ({at})")
            elif s in PH_QUAL:
                v = re.search(r"(\d+(?:\.\d+)?)", a.split(":", 1)[1])
                fix(r, f, fmt(float(v.group(1))), "pH_qualified_inferred", f"printed as a qualified value: {PH_QUAL[s]}")
            else:
                rev(r, "pH: a range or conflicting prints (rule 4: for a person)", "yes")
        # -------------------------------------------------------------- blank, value kinds
        elif f == "reference_value":
            hit = [t for ids, t in blank_doubt.get(s, []) if not ids or r.sample_id in ids]
            if hit:
                rev(r, "a doubt of the answer names the blank (R6): " + hit[0][:200], "yes")
            elif str(cur or "") not in ("", r.new_value):          # (equal to the new value: applied already)
                rev(r, "reference_value is filled already", "yes")
            else:
                fix(r, f, r.new_value, "blank_printed", f"printed blank: {at}")
        elif f == "IE":
            if r.sample_id in BIPY:
                rev(r, "void: the structure of these rows is set to bipy1 (final_corrections.py), whose printed values the row has", "no")
            elif r.sample_id in IE_APPLY:
                fix(r, f, fmt(IE_APPLY[r.sample_id]), "IE_printed", f"the printed number: {at}")
            else:
                rev(r, "IE: a sign case or a value the paper prints twice (rule 10: unchanged, for a person)", "yes")
        elif f == "value_from_figure":
            fix(r, f, r.new_value, "figure_flag", at)
        elif f == "locator":
            fix(r, f, r.new_value, "locator", "locator found by the material pass")
        elif f == "verdict":
            if s in SI_NOT_ON_FILE:
                rev(r, "values located in a supplement that is not on file (R7): unchecked, not absent; not applied", "no")
            else:
                rev(r, "verdict not_in_source (rule 8: for a person)", "yes")
        elif f in ("BaseMaterial", "Alloy"):
            rev(r, "material read as another metal or alloy (rule 8: unchanged, for a person; material_pass_review_v2_0.csv)", "yes")
        elif f in ("application", "coating"):
            rev(r, "applied through mendeley/coating/rows_classes_audit.csv (the class files of the coating pass)", "no")
        elif f == "impedance_basis":
            rev(r, "no column impedance_basis in the build (not among the rules of part 2)", "no")
        elif f == "scope_flags":
            n = r.new_value
            if n == "+second_additive":
                if a.startswith("co-solvent:"):
                    fix(r, "other_condition", "", "cosolvent_note", a, old="")
                    rev(r, "the flag second_additive is never set from the reading (rule 5); the co-solvent is "
                           "appended to other_condition", "no")
                else:
                    fix(r, "other_condition", "", "medium_component_note", a, old="")
                    rev(r, "a medium component or wetting agent, not a second inhibitor (rule 5): appended to "
                           "other_condition, flag not set; for a person", "yes")
            elif n == "+out_blank":
                if "second_additive" in r.flags.split(";"):
                    rev(r, "blank without the second additive: the row carries second_additive already (rule 6)", "no")
                elif re.search(r"(?i)before (the )?(inhibitor )?(addition|inject|adding|dosing)|same electrode|own earlier|"
                               r"earlier state|prior to|stage 0|in situ", at):
                    rev(r, "the same electrode before and after the addition (R5): not applied", "no")
                elif re.search(r"(?i:film|coat|pre-?treat|pre-?formed|self-assembl|bare|untreated)|\bSAMs?\b", at):
                    rev(r, "a film against the bare metal (R5): not applied", "no")
                else:
                    rev(r, "blank of another time, an averaged blank or another medium (rule 6: for a person)", "yes")
            elif n == "+ie_computed":
                fix(r, "ie_computed", "yes", "ie_computed", at, old="")
            elif n == "+out_method (review)":
                if r.sample_id in IE_KIND_FC:
                    rev(r, "method rule through final_corrections.py (listed by id)", "no")
                else:
                    rev(r, "kind of the number 'other' that the method rule does not decide (rule 7: for a person)", "yes")
            else:
                rev(r, f"scope flag {n}: no rule", "yes")
        else:
            rev(r, f"field {f}: no rule", "yes")

    F = pd.DataFrame(fixes, columns=["sample_id", "field", "old_value", "new_value", "rule", "evidence"])
    # the old value must be the table's (or, already applied, the new one); else the row changed since the reading
    keep = []
    for k, r in F.iterrows():
        if r.field in ("other_condition", "ie_computed"):
            keep.append(True)
            continue
        cur = d.at[r.sample_id, r.field]
        num_ = r.field in NUMF
        ok = same(cur, r.old_value, num_) or same(cur, r.new_value, num_)
        if not ok:
            review.append(dict(sample_id=r.sample_id, DOI=d.at[r.sample_id, "DOI"], check="", field=r.field,
                               old_value=r.old_value, proposed_value=r.new_value, needs_person="yes",
                               reason=f"the row's value ({cur}) is not the value the reading saw", answer="", at=r.evidence, note=""))
        keep.append(ok)
    F = F[keep]
    assert not F.duplicated(["sample_id", "field"]).any(), F[F.duplicated(["sample_id", "field"], keep=False)].head()
    R = pd.DataFrame(review)
    F.to_csv(MP / "row_fixes.csv", index=False, encoding="utf-8")
    R.to_csv(MP / "row_review.csv", index=False, encoding="utf-8")
    pd.set_option("display.width", 200)
    print("row_fixes.csv:", len(F), "lines,", F.sample_id.nunique(), "rows")
    print(F.groupby(["field", "rule"]).size().to_string())
    print("row_review.csv:", len(R), "lines; needs a person:", int((R.needs_person == "yes").sum()))
    print(R.groupby(["needs_person", "reason"]).size().to_string())


if __name__ == "__main__":
    main()

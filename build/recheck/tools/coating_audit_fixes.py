"""Fixes to the values of the coating pass after the audit of 2026-11-25.

    python -I -X utf8 tools/coating_audit_fixes.py      writes mendeley/coating/value_fixes.csv

`value_fixes.csv` (slug, id, field, value, reason) is applied by `md_coating.py merge` to the values that come in;
decisions that take a value out, or give an out value another reason, are lines of `coordinator_overrides.csv`.
Run before `md_coating.py merge`; the script reads the agents' answers through the merged table, and a dose that is
fixed already is left as it is.

What it writes:
- one dose per value where the agent gave the range of the series (protocol: every value carries its own dose): the
  concentration of the row is taken from the locator;
- sodium thioglycolate for the "sodium thioacetate (STG)" of 10.1016/j.corsci.2019.108352 (rule C1: the most
  reasonable version, with an inconsistency note);
- L-cysteine for 10.1155/2018/9152183 (title and abstract say L-cysteine; the agent had dropped the stereo label);
- (Z) for the sodium oleate of 10.1134/s0036024420060187;
- the note on 0.01 N against 0.001 N NaCl for the values of 10.1108/00035590210440737 that the running text
  contradicts (Tables IV to VII).
"""
import re
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent.parent
RES = HERE / "mendeley" / "coating"
# (slug, the part of the agent's dose that holds the range, how the row's own amount is read from the locator,
#  how it is written)
DOSE = [
    ("10.1002_maco.201910916", r"0\.1-1\.0 mM", r"([\d.]+) mM", "{} mM"),
    ("10.1002_maco.202011887", r"0\.6, 1\.5 or 2\.4 mM", r"([\d.]+) mM", "{} mM"),
    ("10.1007_s11595-019-2069-z", r"0\.01, 0\.05 or 0\.1 M", r"/([\d.]+) M", "{} M"),
    ("10.1016_j.matchemphys.2005.12.030", r"100-400 mg per L", r"(\d+) mg l-1", "{} mg per L"),
    ("10.1016_j.molliq.2020.113545", r"50-300 mg/L", r"(\d+) mg/L", "{} mg/L"),
    ("10.1016_j.porgcoat.2019.02.002", r"5e-5 to 5e-3 mol/L", r"row '(\d)×10\^−(\d)'", "{}e-{} mol/L"),
    ("10.1023_a_1004072117517", r"1e-7 to 1e-1 mol/L", r"([\d.]+)x10-(\d) mol L-1", "{}e-{} mol/L"),
]
RANGE_NOTE = re.compile(r" \(concentration of the assembling solution varies per row\)")


def main():
    cv = pd.read_csv(RES / "final_values.csv", dtype=str, keep_default_na=False)
    fx = []

    def fix(slug, i, field, value, reason):
        fx.append(dict(slug=slug, id=i, field=field, value=value, reason=reason))

    for slug, rng, loc, fmt in DOSE:
        g = cv[cv.slug == slug]
        n = 0
        for r in g.itertuples():
            if not re.search(rng, r.dose):
                continue        # a value with a dose of its own (or fixed already)
            m = re.search(loc, r.where)
            assert m, (slug, r.id, r.where)
            dose = RANGE_NOTE.sub("", re.sub(rng, fmt.format(*m.groups()), r.dose))
            fix(slug, r.id, "dose", dose, "audit 2026-11-25: the dose of the row instead of the range of the series (from the locator)")
            n += 1
        print(f"{slug}: {n} doses")

    s = "10.1016_j.corsci.2019.108352"
    for r in cv[(cv.slug == s) & cv.smiles.eq("CC(=O)[S-].[Na+]")].itertuples():
        why = ("audit 2026-11-25: the paper names the compound sodium thioacetate (STG), but its FTIR bands of a "
               "carboxylate, the S-H component in XPS, the thiol-to-disulphide equation and the abbreviation fit "
               "sodium thioglycolate")
        fix(s, r.id, "smiles", "[Na+].[O-]C(=O)CS", why)
        fix(s, r.id, "compound_name", "sodium thioglycolate (printed: sodium thioacetate, STG)", why)
        fix(s, r.id, "paper_inconsistent", "name 'sodium thioacetate (STG)' against the paper's own FTIR, XPS and "
            "reaction equation, which describe sodium thioglycolate; the thioglycolate is entered", why)
    s = "10.1155_2018_9152183"
    for r in cv[(cv.slug == s) & cv.smiles.eq("NC(CS)C(=O)O")].itertuples():
        fix(s, r.id, "smiles", "N[C@@H](CS)C(=O)O", "audit 2026-11-25: title and abstract say L-cysteine, as the paper's rows in the dataset")
        fix(s, r.id, "compound_name", "L-cysteine", "audit 2026-11-25: title and abstract say L-cysteine")
    s = "10.1134_s0036024420060187"
    for r in cv[(cv.slug == s) & cv.smiles.eq("CCCCCCCCC=CCCCCCCCC(=O)[O-].[Na+]")].itertuples():
        fix(s, r.id, "smiles", "CCCCCCCC/C=C\\CCCCCCCC(=O)[O-].[Na+]", "audit 2026-11-25: oleate is the Z isomer")
    s = "10.1108_00035590210440737"
    for r in cv[(cv.slug == s) & cv.group.isin(["TIV", "TV", "TVI", "TVII"]) & cv.paper_inconsistent.eq("")].itertuples():
        fix(s, r.id, "paper_inconsistent", "electrolyte 0.01 N NaCl in the table captions, 0.001 N in places of the "
            "running text; the captions are entered", "audit 2026-11-25: the inconsistency was only in the group note")
    f = pd.DataFrame(fx, columns=["slug", "id", "field", "value", "reason"])
    assert not f.duplicated(["slug", "id", "field"]).any()
    old = RES / "value_fixes.csv"
    if old.exists():      # fixes written in an earlier run stay (a fixed dose is not found again)
        o = pd.read_csv(old, dtype=str, keep_default_na=False)
        f = pd.concat([o[~o.set_index(["slug", "id", "field"]).index.isin(f.set_index(["slug", "id", "field"]).index)], f],
                      ignore_index=True)
    f = f.sort_values(["slug", "id", "field"])
    f.to_csv(old, index=False, encoding="utf-8")
    print("value_fixes.csv:", len(f), "lines;", f.field.value_counts().to_dict())


if __name__ == "__main__":
    main()

"""Coating pass, third part: the rows of the block `mined` that are in ExCorr 2.0 already. Their own text (substrate,
other_condition, medium) says where a specimen is coated, embedded, coupled or exposed to a vapour; rules on that
text give `application`, `substrate_kind` and `coating`. Read-only for the dataset.

    python -I -X utf8 tools/coating_rows_mined.py            mendeley/coating/rows_mined_classes.csv and a review list

Every rule hit is written with the text that triggered it (rows_mined_review.csv, one line per distinct text), so the
rules can be checked by eye. Rows without a hit are `in_solution` on `bare_metal` and are not written.
"""
import re
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent.parent
AUDIT = HERE.parent
OUT = HERE / "mendeley" / "coating"

# (name, where, pattern, application, substrate_kind, coating); the first rule that hits a row wins
RULES = [
    # the inhibitor is in the solution around a mortar prism, not admixed: the steel is embedded all the same
    ("concrete, inhibitor outside", "other", r"^steel embedded in concrete.*inhibitor is the immersion solution",
     "in_solution", "embedded", "mortar"),
    ("concrete", "other", r"^steel embedded in concrete", "in_matrix", "embedded", "concrete"),
    ("concrete", "sub", r"embedded in (m\d+ )?(concrete|mortar)", "in_matrix", "embedded", "concrete"),
    ("bentonite paste", "other", r"buried in a moist bentonite", "in_matrix", "embedded", "bentonite paste"),
    ("vapour", "other", r"vapou?r-phase inhibitor|vapou?r phase above|in vapou?r phase|\bvci test|vci monitor|"
                        r"specimen not immersed|exposed to the (gas|vapou?r)|\(vapou?r phase\)|^vapou?r phase:",
     "vapour_phase", "bare_metal", ""),
    ("couple", "other", r"galvanically coupled|galvanic couple with|coupled (to|with) (a |an )?"
                        r"(graphite|ru\b|silver|copper|steel|co\b|s31803|cfrp|peek)", "in_solution", "galvanic_couple", ""),
    ("couple", "sub", r"\(coupled with|coupled to (mild steel|s31803)", "in_solution", "galvanic_couple", ""),
    ("galvanised", "sub", r"galvani[sz]ed|galvanneal|electro-?galvan|hot[- ]dip(ped)? (zn|5%al|55%al)|zn-mg coated|"
                          r"zinc[- ]coated", "in_solution", "coated_metal", "zinc layer (galvanised steel)"),
    ("tinplate", "sub", r"tin ?plate|tin coated", "in_solution", "coated_metal", "tin layer (tinplate)"),
    ("coated", "sub", r"sol-gel coating|silane sol-gel|coated wc-co|pre-phosphated|phosphated|anodi[sz]ed|"
                      r"\bcoated\b|with .* coating|ni[–-]p coating on", "in_solution", "coated_metal",
     "as the substrate says"),
    ("coated", "other", r"over an unmodified .* coating|coated with a|sol-gel film \(|diffusion coatings on",
     "in_solution", "coated_metal", "as other_condition says"),
    ("non-metal", "sub", r"pyrite|\bglass (ampoule|slide|substrate)|^glass\b", "in_solution", "non_metal", ""),
]


def classify(d):
    """The rows of `d` (columns substrate_as_reported, Alloy, other_condition) that a rule hits, with the columns
    rule, application, substrate_kind and coating. Used by the build (build_v2_0.py) on the mined rows."""
    sub = (d.substrate_as_reported.fillna("") + " | " + d.Alloy.fillna("")).str.lower()
    oth = d.other_condition.fillna("").str.lower()
    rule = pd.Series("", index=d.index)
    cls = {}
    for name, where, pat, app, kind, coat in RULES:
        m = (sub if where == "sub" else oth).str.contains(pat) & (rule == "")
        rule[m] = f"{name}/{where}"
        cls[f"{name}/{where}"] = (app, kind, coat)
    h = d[rule != ""].assign(rule=rule[rule != ""])
    h["application"] = h.rule.map(lambda r: cls[r][0])
    h["substrate_kind"] = h.rule.map(lambda r: cls[r][1])
    h["coating"] = h.rule.map(lambda r: cls[r][2])
    as_sub = h.coating == "as the substrate says"
    h.loc[as_sub, "coating"] = h.loc[as_sub, "substrate_as_reported"]
    as_oth = h.coating == "as other_condition says"
    h.loc[as_oth, "coating"] = h.loc[as_oth, "other_condition"].str.slice(0, 120)
    return h


def main():
    d = pd.read_parquet(AUDIT / "corrected" / "v2_0" / "excorr_v2_0.parquet")
    d = d[d.source_block == "mined"]
    sub = (d.substrate_as_reported.fillna("") + " | " + d.Alloy.fillna("")).str.lower()
    oth = d.other_condition.fillna("").str.lower()
    h = classify(d)
    rule = pd.Series("", index=d.index)
    rule[h.index] = h.rule
    OUT.mkdir(exist_ok=True)
    h[["sample_id", "DOI", "rule", "application", "substrate_kind", "coating", "substrate_as_reported",
       "other_condition"]].to_csv(OUT / "rows_mined_classes.csv", index=False, encoding="utf-8")
    rev = (h.assign(text=h.substrate_as_reported.fillna("").str.slice(0, 90) + " || "
                    + h.other_condition.fillna("").str.slice(0, 160))
           .groupby(["rule", "application", "substrate_kind", "text"])
           .agg(rows=("sample_id", "size"), papers=("DOI", "nunique"), DOI=("DOI", "first")).reset_index())
    rev.to_csv(OUT / "rows_mined_review.csv", index=False, encoding="utf-8")
    print(len(h), "rows of", h.DOI.nunique(), "papers get a class other than in_solution / bare_metal")
    print(h.groupby(["rule", "application", "substrate_kind"]).agg(rows=("sample_id", "size"),
                                                                   papers=("DOI", "nunique")).to_string())
    # what the rules do not catch but might be one of the cases: for a look by eye
    words = r"coat|pre-?treat|pre-?formed|self-assembl|\bsams?\b|vapou?r|\bvci\b|couple|concrete|mortar|embedded|" \
            r"bentonite|galvani|glass (slide|substrate)|not immersed|not in solution"
    rest = d[(rule == "") & (sub + " | " + oth).str.contains(words)]
    r2 = (rest.assign(text=rest.substrate_as_reported.fillna("").str.slice(0, 80) + " || "
                      + rest.other_condition.fillna("").str.slice(0, 200))
          .groupby("text").agg(rows=("sample_id", "size"), DOI=("DOI", "first")).reset_index()
          .sort_values("rows", ascending=False))
    r2.to_csv(OUT / "rows_mined_unmatched.csv", index=False, encoding="utf-8")
    print(f"\nnot matched but with such words: {len(rest)} rows, {len(r2)} distinct texts (rows_mined_unmatched.csv)")


if __name__ == "__main__":
    main()

"""Shared helpers of the dataset tables (v_source_counts.py) and of s1_stats.py.

    table()          the whole table of the build (data.DATA) with the three row levels used in the counts:
                         vok   value_ok: a valid value of any application class
                         dflt  default_filter: vok, in solution, on bare metal, no second additive
                         (the rows of the experiments are data.load(): dflt without repeated values)
                     and ckey (compound_key), active_metal, repeats (repeats_values_of), paper (rankm.paper_key),
                     y (IE as printed). When a build lacks these columns, fallbacks are used and named in
                     table().attrs["levels"].
    identical_value_papers(frame)
                     pairs of papers that print the same values (used only when the build has no
                     repeats_values_of column): which paper repeats which.
    conc_key(d)      the concentration of a row as printed (value and unit), else mM or ppm to three digits
    run_state()      the build and the state of data.py / models.py a result was computed on, for the text files
                     of the results
"""
import hashlib
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd

import data
import rankm

HERE = Path(__file__).resolve().parent


def _flag(d, name):
    return d.scope_flags.fillna("").astype(str).str.contains(name)


def table():
    """All rows of data.DATA with the row levels and helper columns (see the module docstring)."""
    data.check_build()
    d = data.structure_columns(pd.read_parquet(data.DATA))     # isomeric_SMILES, flat_SMILES
    levels = {}
    if "value_ok" in d.columns:
        d["vok"] = d.value_ok.astype(bool)
        d["dflt"] = d.default_filter.astype(bool)
        levels["value_ok"] = "column value_ok of the build"
        levels["default_filter"] = "column default_filter of the build (new meaning)"
    else:
        # fallback: value_ok = the build's default_filter with retracted papers taken out here;
        # default_filter = that, in solution, on bare metal
        d["vok"] = d.default_filter.astype(bool) & ~_flag(d, "retraction_noted")
        levels["value_ok"] = "FALLBACK: old default_filter without retraction_noted (build has no value_ok)"
        if "application" in d.columns:
            d["dflt"] = d.vok & (d.application == "in_solution") & (d.substrate_kind == "bare_metal")
            levels["default_filter"] = "FALLBACK: old default_filter & in_solution & bare_metal, retracted out"
        else:
            d["dflt"] = d.vok
            levels["default_filter"] = "FALLBACK: old default_filter, retracted out (build has no application column)"
    if "compound_key" in d.columns:
        d["ckey"] = d.compound_key.fillna("").astype(str)
        levels["compound"] = "compound_key"
    else:
        d["ckey"] = d.inchikey_skeleton.fillna("").astype(str)
        levels["compound"] = "FALLBACK: inchikey_skeleton (build has no compound_key)"
    d["active_metal"] = d.active_metal.fillna("").astype(str) if "active_metal" in d.columns else ""
    if "repeats_values_of" in d.columns:
        d["repeats"] = d.repeats_values_of.fillna("").astype(str)
        levels["repeats"] = "column repeats_values_of of the build"
    else:
        d["repeats"] = ""
        levels["repeats"] = "build has no repeats_values_of column (identical values detected by v_common.identical_value_papers where needed)"
    d["paper"] = rankm.paper_key(d)
    d["y"] = pd.to_numeric(d.IE, errors="coerce")          # as printed
    d.attrs["levels"] = levels
    return d


def alloy_col(d):
    """The coarse material class of a cell: `alloy_family` while the table
    has it, else `BaseMaterial`. Every output names
    the one it used. Counts "by metal" use BaseMaterial directly."""
    return "alloy_family" if "alloy_family" in d.columns else "BaseMaterial"


def material_key(d):
    """"The same material" where a comparison needs it (reproducibility cells, method agreement): the designation the
    paper prints (material_designation, else the Alloy string, else substrate_as_reported), lower case, without
    spaces, hyphens and dots ("AISI 1018" = "aisi1018"; "mild steel" stays "mildsteel"), prefixed by BaseMaterial.
    Finer than alloy_family (whose steel labels follow the wording of the paper); alloy_col() gives the coarse one."""
    def s(c):
        return d[c].fillna("").astype(str) if c in d.columns else pd.Series("", index=d.index)
    m = s("material_designation")
    m = m.where(m.str.strip() != "", s("Alloy"))
    m = m.where(m.str.strip() != "", s("substrate_as_reported"))
    m = m.str.lower().str.replace(r"[\s\-\.]", "", regex=True)
    return d["BaseMaterial"].astype(str) + "|" + m


def conc_key(d):
    """Concentration as printed (value and unit); where the block gives only the converted value, mM or ppm to
    three digits; NaN if none (the same key as rankm.cell_key)."""
    conc = (d.conc_value.astype(str) + " " + d.conc_unit.astype(str)).where(d.conc_value.astype(str) != "")
    conc = conc.fillna(("mM " + d.conc_mM.map("{:.3g}".format)).where(d.conc_mM.notna()))
    return conc.fillna(("ppm " + d.conc_ppm.map("{:.3g}".format)).where(d.conc_ppm.notna()))


def identical_value_papers(frame, compound="compound", min_shared=3):
    """Pairs of papers that print the same values: a value is (compound, log10 mM to 0.01, IE to 0.1) with IE
    strictly between 0 and 99.9 (0 and 100 are common by chance); a pair counts if it shares at least min_shared
    such values. The later paper of a
    pair (by year, then by key) is taken as the one that repeats the other. Returns (DataFrame of pairs,
    {paper: earlier paper})."""
    k = frame[frame.conc_mM > 0].copy()
    k["cb"] = np.log10(k.conc_mM).round(2)
    k["ie1"] = k.IE.round(1)
    k = k[(k.ie1 > 0) & (k.ie1 < 99.9)]
    sig = k.groupby([compound, "cb", "ie1"], observed=True).paper.agg(lambda s: tuple(sorted(set(s))))
    pairs = Counter()
    for t in sig[sig.map(len) >= 2]:
        for i in range(len(t)):
            for j in range(i + 1, len(t)):
                pairs[(t[i], t[j])] += 1
    pp = pd.DataFrame([(a, b, n) for (a, b), n in pairs.items() if n >= min_shared], columns=["p1", "p2", "shared"])
    year = pd.to_numeric(frame.groupby("paper").Year.first().astype(str), errors="coerce").astype(float)
    later = {}
    for r in pp.sort_values("shared", ascending=False).itertuples():
        y1, y2 = float(year.get(r.p1, np.nan)), float(year.get(r.p2, np.nan))
        first, second = (r.p1, r.p2) if (y1 < y2) or (not (y2 < y1) and r.p1 <= r.p2) else (r.p2, r.p1)
        later.setdefault(second, first)
    return pp, later


def _short_hash(p):
    try:
        return hashlib.sha256(Path(p).read_bytes()).hexdigest()[:12]
    except OSError:
        return "missing"


def run_state():
    """One line: the dataset build and the state of data.py and models.py at the time of the run."""
    import datetime
    st = {f: f"{_short_hash(HERE / f)} (modified {datetime.datetime.fromtimestamp((HERE / f).stat().st_mtime):%Y-%m-%d %H:%M})"
          for f in ("data.py", "models.py")}
    return (f"build {data.build_id()} ({data.DATA}); data.py {st['data.py']}; models.py {st['models.py']}; "
            f"run {datetime.datetime.now():%Y-%m-%d %H:%M}")


def write_text(name, lines):
    """Write results/<name> (the numbers a sentence would quote), headed by the run state."""
    data.RESULTS.mkdir(parents=True, exist_ok=True)
    txt = "\n".join([f"# {run_state()}", *lines]) + "\n"
    (data.RESULTS / name).write_text(txt, encoding="utf-8")
    print(txt)

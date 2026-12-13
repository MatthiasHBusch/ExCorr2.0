"""Measurement scatter, consistency of orders, and what R2 inside cells needs (appendix beside n_why_large.py).
Development rows of data.load() (split.masks dev), target IP (cap
data.IE_CAP, accelerators kept); efficiencies in IE points are the values as printed (not capped). No model is fitted.

    python n_noise.py [--sims 50] [--boot 1000]
        -> results/n_noise_levels.csv, n_noise_repeats.csv, n_noise_paper_pairs.csv, n_noise_concordance.csv,
           n_noise_sim.csv, n_noise_rule.csv, n_noise_deviations.csv, n_noise_numbers.txt,
           figs/n_scatter.png/.pdf (Results: levels, distribution of the deviations), figs/n_noise.png/.pdf (appendix)
        (needs results/n_why_large_papers_cv.csv of n_why_large.py, results/fs_steel_papers.csv,
         cordata/cordata_measurements.csv of the earlier collections (oldsets.AUDIT), and for level 6 cache/fm_pred/study__lgbm_sar__rep*.parquet of fm_run.py)

Sections 1 and 2 use the development rows of data.load() (split.masks dev); section 3 describes the labels of all steel
rows, the test papers among them (no prediction, no score). No model is fitted here.

EVERYTHING IS COMPUTED IN IP: an efficiency is first turned into the inhibition power
IP = -log10(1 - IE/100) (cap data.IE_CAP, accelerators kept; d.y), and differences and standard deviations are taken
of IP. An SD in IE points depends on the level (the same relative scatter of the corrosion rate gives many IE points
near an efficiency of 0 and few near 100), so no SD is computed on the IE scale. For the reader an SD s in IP is
also given as the SD of the efficiency of a compound whose true efficiency is 0 when its IP scatters normally with
SD s: 100 * sqrt(exp(k^2) * (exp(k^2) - 1)), k = s * ln 10 (the SD of a lognormal rate ratio; for small s about
230 * s; for large s it is driven by the long tail towards negative efficiencies).

1. Scatter by level. Two estimates each: the SD (root mean square; for groups the pooled SD) and a robust SD (median
   absolute value / 0.6745, which a few far-off values do not move). For differences d of two values the SD of ONE
   value is given (d / sqrt 2). Intervals (levels 1 to 3 and 6): 95 % bootstrap of papers (level 1: of the groups of
   repeats, given the three papers). Levels 4 and 5 rest on a handful of pairs of papers: no interval, the pairs are
   listed (n_noise_paper_pairs.csv) and their make-up is printed.
   1  repeats in one laboratory   the single results that CORDATA lists for one compound, material, concentration and
      test in three papers of one laboratory (hydrogen evolution on magnesium; HEREON below). The only real repeats
      we have; none for steel (the other multiple entries of CORDATA differ by constant offsets, i.e. by a condition
      that CORDATA does not record). Also: the SD without the group with the largest sum of squares, and the SD of
      the MEAN OF N_MEAN SINGLE TESTS (SD / sqrt N_MEAN): a printed value is usually such a mean, so this, not the SD
      of a single test, is the scatter of a printed value from repeating the test in the same laboratory and series.
      Averaging repeats does not reduce what differs between series and laboratories (levels 3 to 5).
   2  a value against its neighbours in a concentration series   series = one paper, compound (InChIKey), alloy,
      substrate as reported, medium and its strength, method, temperature, exposure time, other condition, pH, table
      of the paper; at least three concentrations, one value each. Residual of an inner point against the straight
      line (IP over log10 concentration) through its two neighbours, divided by sqrt(1 + w^2 + (1 - w)^2) (w = the
      position of the point between the neighbours), which makes it the scatter of one value if the course is
      straight. Neither a lower nor an upper bound: the blank value is shared by a series (an error of the blank
      cancels) and printed values are often means of repeats, which pull the number down; curvature of the course
      pushes it up (it grows with the spacing of the neighbours, printed).
   3  two methods in one paper   one compound, alloy, substrate, medium, temperature, concentration, other condition
      and pH in one paper, measured by two methods (one value per method; the exposure time is not matched, methods
      differ in it). a) every pair of values; b) the offset of two series: the mean difference over the
      concentrations two methods share (at least two). Pairs with exactly equal values are counted (some are one
      printed value stored for two methods).
   4  two papers with a shared author, 5 two papers without   one compound (InChIKey) on an alloy of the same NAME
      (as the papers give it, lower case, text in brackets dropped; not the alloy family: alloys of one family can
      corrode quite differently, and with different alloys an offset cannot be told from the alloy) in the same
      medium (medium family; a mixed medium by its normalised text) at the same strength (0.02 in log10 M), by the
      same method, at temperatures at most T_TOL degC apart, in two papers (paper groups). A paper enters with a
      combination only if it has ONE series for it (rows that differ in alloy, substrate, exposure time, other
      condition or pH are separate series and are not averaged; such combinations are counted and left out). Each
      series is IP over log10 concentration; the two series are compared where their concentration ranges overlap
      (0.05 in log10 allowed at the ends), each at the other's concentrations (linear interpolation), and the mean
      difference is the offset of the two series. Between the two papers the exposure time, the surface state and
      the pH are NOT matched and count into the offset, and so does what differs between two alloys of one name. Offsets below IDENT (the same
      values printed twice) mark two papers as printing the same measurements; all pairs of series between papers
      that are linked by such a pair are left out. Authors are compared by surname (and first initial where both
      are given); "without" needs the authors of both papers to be known. Authors: ref_authors, and where it is empty
      (CORDATA, ExCorr 1) the author list of the column References.
   4w, 5w  the same with any method: every series of one paper against every series of the other.
      The pairs of series then share series, and a part of an offset can come from the method. These are the levels
      of the manuscript. 5w is a handful of pairs of papers: figure and table show it as cases (one mean offset per
      pair of papers), not as an estimate. Two papers print the same measurement if the largest difference of a pair
      of series is below IDENT or if, at every concentration the series share, a printed value of one paper is within
      IDENT of a printed value of the other (single rows, not their mean).
   6  the level of a paper that compound and recorded conditions do not predict (upper bound)   residual of the
      compact model in the cross-validation over papers (fm_run.py --split study, mean of the repetitions), steel
      rows; one-way analysis of variance by paper, SD between papers = sqrt((MSB - MSW) / n0). It holds the error of
      the model about the level of a paper (mostly about its compounds) besides the differences between laboratories.
   Also, apart from the levels: consistency of orders (written to n_noise_concordance.csv only, not to
   n_noise_numbers.txt; the conditions that differ between two cells are not the same inside a paper and between
   papers, so this is no measure of the scatter). For two compounds measured in the same cell, the order of their cell means (IP; ties left
   out). Concordance = share of pairs of cells that give the same order, for (i) two cells of the same paper (other
   conditions of that paper, e.g. another concentration) and (ii) two cells of different papers of the same analysis
   family. Pooled over all pairs of cells, and as a mean over compound pairs (each compound pair weighs once).
   Cells with more than CAP compounds are left out (screening tables would dominate the count).
2. What R2 inside cells can reach under an ASSUMED scatter s inside the cells of a paper (steel papers with a scored
   cell). v = the paper's variance of the labels inside cells (df = rows - cells). If v <= s^2 the assumption
   contradicts the paper's own values (they spread less than the assumed scatter): such papers are counted and not
   simulated. For the others: "true" values = the labels centred inside each cell and shrunk to the variance v - s^2;
   "measured" = true + normal noise with SD s; a perfect predictor (= the true values) is scored with R2 inside
   cells against the measured values, --sims times; its expectation is about 1 - s^2 / v. Assumed for the
   simulation: "series" = the SD of level 2 on steel (the scatter of a value inside one series of one paper, the
   closest we have to the scatter inside a cell). Counted beside it, how many papers spread less than two other
   assumed levels: the SD of the mean of N_MEAN repeats and the SD of a single repeat (level 1; real repeats, but of
   another metal and test). The per-paper R2 inside cells of the compact model in the paper CV
   (n_why_large_papers_cv.csv) against v / s^2 ("series").
3. The rule of the test papers on the IP scale (description; the test set is fixed and nothing is chosen here). The
   rule was: steel, >= 30 values, a cell with >= 5 compounds, SD of the values inside cells >= 10 IE points (IE
   clipped to 0-100; fs_steel_papers.csv, column sd_in_cells, taken as recorded). Here: the root mean square of IP
   minus its cell mean over the rows in cells with >= 2 compounds, for every steel paper that meets the first three
   conditions, against the assumed scatters of section 2.
"""
import re
import sys
import unicodedata

import numpy as np
import pandas as pd

import data
import oldsets
import rankm
import score
import split as tsplit
from data import CACHE, RESULTS, load

CAP = 40
SIMS = int(sys.argv[sys.argv.index("--sims") + 1]) if "--sims" in sys.argv else 50
BOOT = int(sys.argv[sys.argv.index("--boot") + 1]) if "--boot" in sys.argv else 1000
BINS = [2, 10, 20, 30, 50, 100, 10_000]
RB = [1, 2, 4, 8, 1e9]         # bins of the variance ratio v / s^2 (papers with a ratio <= 1 are counted apart)
T_TOL = 2.0                    # degC between two papers (levels 4, 5)
IDENT = 0.005                  # IP: an offset below this between two papers = the same values printed twice
N_MEAN = 3                     # single tests behind a printed value (the usual triplicate; the dataset does not record it)
# repeats of one laboratory in CORDATA (Helmholtz-Zentrum Hereon; contributor "Christian Feiler, Sviatlana Lamaka")
HEREON = ("10.1016/j.corsci.2019.108245", "10.1038/s41529-020-00148-z", "10.5006/3597")
TAB = r"((?:table|tab\.?|fig\.?|figure|scheme)\s*s?(?:\d+|[ivxlc]+\b)[a-z]?)"


def ie_sd_at_zero(s):
    """SD of the efficiency (IE points) of a compound with a true efficiency of 0 whose IP scatters normally with SD s."""
    k2 = (np.asarray(s, float) * np.log(10)) ** 2
    return 100 * np.sqrt(np.exp(k2) * (np.exp(k2) - 1))


def ip_sd_of(ie_sd):
    """Inverse of ie_sd_at_zero (for the second axis of the figure)."""
    q = (np.asarray(ie_sd, float) / 100) ** 2
    return np.sqrt(np.log((1 + np.sqrt(1 + 4 * q)) / 2)) / np.log(10)


def wmedian(v, w):
    """Weighted median; with equal weights it is np.median (the mean of the two middle values for an even count)."""
    keep = w > 0
    v, w = v[keep], w[keep]
    if not len(v):
        return np.nan
    o = np.argsort(v)
    v, w = v[o], w[o]
    c = np.cumsum(w)
    half = 0.5 * c[-1]
    i = int(np.searchsorted(c, half))
    if np.isclose(c[i], half) and i + 1 < len(v):
        return float((v[i] + v[i + 1]) / 2)
    return float(v[i])


def estimate(sq, dfw, ab, w_sq, w_ab):
    """SD = sqrt(sum w sq / sum w dfw); robust SD = weighted median of ab / 0.6745."""
    den = (w_sq * dfw).sum()
    return (float(np.sqrt((w_sq * sq).sum() / den)) if den > 0 else np.nan, wmedian(ab, w_ab) / 0.6745)


def level(rows, name, scope, sq, dfw, ab, c_sq, c_ab, unit, what, extra=None, boot=True):
    """One level. sq, dfw with clusters c_sq, ab with clusters c_ab (integer ids); bootstrap of the clusters."""
    sq, dfw, ab = np.asarray(sq, float), np.asarray(dfw, float), np.asarray(ab, float)
    if not len(sq):
        return
    sd, rob = estimate(sq, dfw, ab, np.ones(len(sq)), np.ones(len(ab)))
    out = {"level": name, "scope": scope, "sd": sd, "robust_sd": rob, "ie_sd_at_0": float(ie_sd_at_zero(sd)),
           "ie_robust_at_0": float(ie_sd_at_zero(rob)), "n": int(len(ab)), "n_unit": unit, "what": what}
    if boot:
        c_sq, c_ab = np.asarray(c_sq), np.asarray(c_ab)
        ids, inv = np.unique(np.concatenate([c_sq, c_ab]), return_inverse=True)
        i_sq, i_ab = inv[:len(c_sq)], inv[len(c_sq):]
        rng = np.random.default_rng(20261203)
        bs = []
        for _ in range(BOOT):
            cnt = np.bincount(rng.integers(0, len(ids), len(ids)), minlength=len(ids)).astype(float)
            bs.append(estimate(sq, dfw, ab, cnt[i_sq], cnt[i_ab]))
        bs = np.array(bs)
        assert np.isfinite(bs).all(), f"{name} {scope}: a bootstrap draw without data"
        lo, hi = np.percentile(bs, [2.5, 97.5], axis=0)
        out.update({"sd_lo": lo[0], "sd_hi": hi[0], "robust_lo": lo[1], "robust_hi": hi[1], "clusters": int(len(ids))})
    rows.append({**out, **(extra or {})})


def surnames(a):
    """Set of (surname, first initial) of an author string of the dataset (separators , ; | and the middle dot)."""
    a = unicodedata.normalize("NFKD", "" if a is None or (isinstance(a, float) and np.isnan(a)) else str(a))
    a = "".join(ch for ch in a if not unicodedata.combining(ch)).lower()
    for ch in "‐‑‒–—":
        a = a.replace(ch, "-")
    for sep in ("|", ";", "·", " and ", "&"):
        a = a.replace(sep, ",")
    out = set()
    for p in a.split(","):
        tok = [t for t in p.replace(".", ". ").split() if t]
        if tok and len(tok[-1].strip(".")) > 1:
            out.add((tok[-1].strip("."), tok[0][0] if len(tok) > 1 else ""))
    return out


UP = "A-ZÀ-ÖØ-Þ"
EX1 = re.compile(rf"^(?:[{UP}][{UP}'’\-]+(?: [{UP}][{UP}'’\-]+)*,\s*(?:[A-Z]\.[\s\-]?)+\s*(?:,|&|;)?\s*)+")
EX1_ONE = re.compile(rf"([{UP}][{UP}'’\-]+(?: [{UP}][{UP}'’\-]+)*),\s*((?:[A-Z]\.[\s\-]?)+)")
NOT_A_NAME = {"of", "the", "in", "for", "on", "by", "with", "as", "to", "from", "corrosion", "inhibition", "inhibitor", "inhibitors", "steel",
              "study", "studies", "effect", "new", "novel", "some", "synthesis"}


def reference_authors(s):
    """Authors at the start of a reference string, in the form surnames() reads; '' if it does not start with authors.
    ExCorr 1 writes 'OBOT, I. B. & OBI-EGBEDI, N. O.' (surname in capitals, initials; a title may follow), CORDATA a
    list of surnames ('Aljourani, Raeissi, Golozar'). A string that is a title gives no authors."""
    s = unicodedata.normalize("NFKC", "" if s is None or (isinstance(s, float) and np.isnan(s)) else str(s)).strip()
    m = EX1.match(s)
    if m:
        return "; ".join(f"{ini.strip()} {sur}" for sur, ini in EX1_ONE.findall(m.group(0)))
    parts = [q.strip() for q in re.split(r",|;|&| and ", s) if q.strip()]
    ok = bool(parts) and all(len(q.split()) <= 3 and len(q) <= 30 and q[0].isupper() and not any(ch.isdigit() for ch in q)
                             and not (set(q.lower().split()) & NOT_A_NAME) for q in parts)
    return "; ".join(parts) if ok else ""


def shared_author(a, b):
    return any(sa == sb and (ia == ib or not ia or not ib) for sa, ia in a for sb, ib in b)


if __name__ == "__main__":
    d_all = load()
    mk = tsplit.masks(d_all)
    d = d_all[mk["dev"]].reset_index(drop=True)
    G = mk["family"][mk["dev"]]
    cell = np.asarray(rankm.cell_key(d))
    y = d.y.to_numpy(float)
    comp = d.compound.astype(str).to_numpy()
    pgrp = d.paper_group.astype(str).to_numpy()
    L = [f"SCATTER OF THE MEASUREMENTS BY LEVEL, CONSISTENCY, WHAT R2 INSIDE CELLS NEEDS (n_noise.py; development rows, target "
         f"{data.TARGET}, build {data.build_id()}). Everything is computed in IP: efficiencies are turned into IP first, "
         "differences and SDs are taken of IP. '(x at 0)' = the SD in IE points of a compound with a true efficiency of 0 "
         "whose IP scatters normally with that SD.", ""]

    # 1. scatter by level ---------------------------------------------------------------------------------------
    LV = []
    S_ = lambda c: d[c].fillna("").astype(str)                       # noqa: E731
    # mixed media by their normalised text; the flag medium_mixed misses media written with "+"
    mixed = d.medium_mixed.astype(str).str.lower().isin(["true", "1"]) | S_("AggressiveComponent").str.contains("+", regex=False)
    medium = S_("medium_family").where(~mixed, "mixed: " + S_("AggressiveComponent").str.lower().str.replace(r"\s+", "", regex=True))
    # authors: ref_authors; where it is empty (the rows of CORDATA and ExCorr 1) the author list of the column References
    # A reference that is a title gives no authors, and the paper stays "unknown".
    au_all = S_("ref_authors")
    au_fb = au_all.eq("") & S_("source_block").isin(["cordata", "excorr_v1"])
    au_all = au_all.where(~au_fb, S_("References").map(reference_authors))
    au_p = pd.DataFrame({"p": pgrp, "fb": au_fb.to_numpy(), "has": au_all.ne("").to_numpy()}).groupby("p").agg(fb=("fb", "all"), has=("has", "any"))
    t = pd.DataFrame({"y": y, "G": np.asarray(G, dtype=object), "paper": pgrp, "ik": S_("inchikey").where(S_("inchikey") != "", S_("compound")),
                      "name": S_("IUPAC"), "Alloy": S_("Alloy"), "sub": S_("substrate_as_reported"), "fam": S_("alloy_family"),
                      "agg": S_("AggressiveComponent"), "medium": medium, "M": d.medium_conc_M.round(3), "Method": S_("Method"),
                      "T": d.Temperatue_Celsius.round(0), "dur": d.duration_h.round(2), "oc": S_("other_condition"), "ph": d.pH.round(1),
                      "tab": S_("locator").str.extract(TAB, flags=re.I, expand=False).fillna("").str.lower().str.replace(r"\s+", " ", regex=True),
                      "x": np.log10(d.conc_mM.where(d.conc_mM > 0)), "au": au_all})
    t = t[t.x.notna()].reset_index(drop=True)
    pid = pd.factorize(t.paper)[0]

    # level 1: repeats of one laboratory (CORDATA)
    cd = pd.read_csv(oldsets.AUDIT / "cordata" / "cordata_measurements.csv", dtype=str, keep_default_na=False)
    cd = cd[(cd.n_rep.astype(int) > 1) & cd.src.isin(HEREON)].reset_index(drop=True)
    assert set(cd.metal) == {"Mg"} and set(cd.Methodology) == {"Hydrogen evolution"} and cd.contributor.str.contains("Hereon").all()
    rep_rows, sq1, df1, ab1, g_ab1, lvl1 = [], [], [], [], [], []
    for g, r in enumerate(cd.itertuples()):
        ie = np.array([float(v) for v in r.ie_all.split("|")])
        assert len(ie) == int(r.n_rep) >= 2
        v = -np.log10(1 - np.minimum(ie, data.IE_CAP) / 100)
        sq1.append(((v - v.mean()) ** 2).sum())
        df1.append(len(v) - 1)
        i, j = np.triu_indices(len(v), 1)
        ab1 += list(np.abs(v[i] - v[j]) / np.sqrt(2))
        g_ab1 += [g] * len(i)
        lvl1.append(v.mean())
        rep_rows.append({"group": g, "doi": r.src, "inhibitor": r.Inhibitor, "alloy": r.Alloy, "conc_M": r.Inhib_Concentrat_M,
                         "repeats": len(v), "ie_values": r.ie_all, "ip_values": "|".join(f"{x:.4f}" for x in v),
                         "ip_mean": v.mean(), "ip_sd": v.std(ddof=1)})
    REP = pd.DataFrame(rep_rows)
    REP.to_csv(RESULTS / "n_noise_repeats.csv", index=False, float_format="%.4g")
    sq1, df1, ab1, g_ab1, lvl1 = map(np.asarray, (sq1, df1, ab1, g_ab1, lvl1))
    big1 = int(np.argmax(sq1))
    rest1 = np.arange(len(sq1)) != big1
    level(LV, "1 repeats, one laboratory", "Mg", sq1, df1, ab1, np.arange(len(sq1)), g_ab1, "pairs of repeats",
          "repeats in one laboratory (Mg, hydrogen evolution; CORDATA)",
          {"groups": len(sq1), "values": int(df1.sum() + len(df1)), "papers": cd.src.nunique(), "df": int(df1.sum()),
           "largest_group_share": float(sq1[big1] / sq1.sum()), "sd_without_largest": float(np.sqrt(sq1[rest1].sum() / df1[rest1].sum()))})
    LV[-1]["sd_mean_of_n"] = LV[-1]["sd"] / np.sqrt(N_MEAN)
    LV[-1]["ie_sd_mean_of_n_at_0"] = float(ie_sd_at_zero(LV[-1]["sd_mean_of_n"]))
    sq1_ie = np.array([np.sum((np.array(str(v).split('|'), float) - np.mean(np.array(str(v).split('|'), float))) ** 2)
                       for v in REP.ie_values])
    assert len(sq1_ie) == len(sq1)
    bands = []
    for lab, lo, hi in (("mean IP below 0 (accelerators)", -9, 0), ("0 to 0.3 (efficiency 0 to 50 %)", 0, 0.30103),
                        ("0.3 to 0.7 (50 to 80 %)", 0.30103, 0.69897), ("0.7 and more (80 % and more)", 0.69897, 9)):
        m_ = (lvl1 >= lo) & (lvl1 < hi)
        # the same pooled SD taken of the listed efficiencies (IE points): only to show how an SD in IE points depends on
        # the level; every other SD of this script is in IP
        bands.append((lab, int(m_.sum()), float(np.sqrt(sq1[m_].sum() / df1[m_].sum())) if m_.any() else np.nan,
                      float(np.sqrt(sq1_ie[m_].sum() / df1[m_].sum())) if m_.any() else np.nan))
    by_paper1 = [(doi, float(np.sqrt(sq1[(REP.doi == doi).to_numpy()].sum() / df1[(REP.doi == doi).to_numpy()].sum()))) for doi in HEREON]

    # level 2: a value against its neighbours in a concentration series
    ser = ["paper", "ik", "Alloy", "sub", "agg", "M", "Method", "T", "dur", "oc", "ph", "tab"]
    gb = t.groupby(ser, dropna=False, sort=False)
    sid = gb.ngroup().to_numpy()
    okser = ((gb.x.transform("nunique") >= 3) & (gb.x.transform("nunique") == gb.x.transform("size"))).to_numpy()
    o = np.lexsort((t.x.to_numpy(), sid))
    o = o[okser[o]]
    xs, ys, ss = t.x.to_numpy()[o], t.y.to_numpy()[o], sid[o]
    inner = (ss[1:-1] == ss[:-2]) & (ss[1:-1] == ss[2:])
    w = (xs[1:-1] - xs[:-2]) / (xs[2:] - xs[:-2])
    r2 = (ys[1:-1] - (ys[:-2] + (ys[2:] - ys[:-2]) * w)) / np.sqrt(1 + (1 - w) ** 2 + w ** 2)
    r2, p2, i2 = r2[inner], pid[o][1:-1][inner], o[1:-1][inner]
    g2, m2, sp2 = t.G.to_numpy()[i2], t.Method.to_numpy()[i2], (xs[2:] - xs[:-2])[inner]
    yn2 = ((ys[:-2] + ys[2:]) / 2)[inner]                             # level of the neighbours (not of the point itself)
    what2 = "a value against its neighbours in a concentration series (one paper, method, conditions)"
    for scope in ("steel", "all"):
        m_ = (g2 == "steel") if scope == "steel" else np.ones(len(r2), bool)
        level(LV, "2 neighbours in a series", scope, r2[m_] ** 2, np.ones(m_.sum()), np.abs(r2[m_]), p2[m_], p2[m_], "inner points", what2,
              {"groups": int(pd.Series(ss[1:-1][inner][m_]).nunique()), "papers": int(pd.Series(p2[m_]).nunique())})
    st2 = g2 == "steel"
    by2 = [(f"method {me}", st2 & (m2 == me)) for me in ("weight loss", "impedance", "potentiodynamic polarization", "linear polarization resistance")]
    by2 += [(f"mean IP of the neighbours {lab}", st2 & (yn2 >= lo) & (yn2 < hi)) for lab, lo, hi in (("below 0.3", -9, 0.30103), ("0.3 to 1", 0.30103, 1), ("1 and more", 1, 9))]
    by2 += [(f"neighbours {lab} apart in log10 concentration", st2 & (sp2 >= lo) & (sp2 < hi)) for lab, lo, hi in (("below 0.4", 0, 0.4), ("0.4 to 0.8", 0.4, 0.8), ("0.8 and more", 0.8, 99))]
    by2 = [(lab, int(m_.sum()), float(np.sqrt((r2[m_] ** 2).mean())), float(np.median(np.abs(r2[m_])) / 0.6745)) for lab, m_ in by2 if m_.any()]

    # level 3: two methods in one paper
    t["xr"] = t.x.round(3)
    mc = ["paper", "ik", "Alloy", "sub", "agg", "M", "T", "oc", "ph", "xr"]
    cm = t.groupby(mc + ["Method"], dropna=False, sort=False).agg(y=("y", "mean"), n=("y", "size"), G=("G", "first")).reset_index()
    cm = cm[cm.n == 1]
    cm["gid"] = cm.groupby(mc, dropna=False, sort=False).ngroup()
    cm["sgid"] = cm.groupby([c for c in mc if c != "xr"], dropna=False, sort=False).ngroup()
    cm = cm[cm.groupby("gid").Method.transform("size") >= 2]
    pr = cm.merge(cm, on="gid", suffixes=("", "_b"))
    pr = pr[pr.Method < pr.Method_b].reset_index(drop=True)
    pr["d"] = pr.y - pr.y_b
    pr["pc"] = pd.factorize(pr.paper)[0]
    so = pr.groupby(["sgid", "Method", "Method_b"], sort=False).agg(d=("d", "mean"), n=("d", "size"), G=("G", "first"), pc=("pc", "first")).reset_index()
    so = so[so.n >= 2]
    what3a = "two methods in one paper, every pair of values (same compound, material, medium, temperature, concentration)"
    what3b = "two methods in one paper, offset of the two series (mean difference over the shared concentrations)"
    for scope in ("steel", "all"):
        for nm, q, wh, un in (("3a two methods, values", pr, what3a, "pairs of values"), ("3b two methods, series", so, what3b, "pairs of series")):
            q = q if scope == "all" else q[q.G == "steel"]
            dd = q.d.to_numpy()
            nz = dd != 0
            level(LV, nm, scope, dd ** 2 / 2, np.ones(len(dd)), np.abs(dd) / np.sqrt(2), q.pc.to_numpy(), q.pc.to_numpy(), un, wh,
                  {"papers": int(q.pc.nunique()), "equal_values": int((~nz).sum()), "sd_without_equal": float(np.sqrt((dd[nz] ** 2).mean() / 2)),
                   "robust_without_equal": float(np.median(np.abs(dd[nz])) / 0.954)})
    mp = pr[pr.G == "steel"].groupby(["Method", "Method_b"]).d.agg(n="size", median="median", sd=lambda v: np.sqrt((v ** 2).mean() / 2),
                                                               robust=lambda v: np.median(np.abs(v)) / 0.954).reset_index().sort_values("n", ascending=False)

    # levels 4 and 5: two papers, on an alloy that both papers give the same name (lower case, text in brackets dropped).
    # A name such as "mild steel" in both papers is the same NAME, not the same material: what differs between two alloys
    # of one name is part of what is not reported, and that is what these levels are about
    alloy_name = lambda s: re.sub(r"\s+", " ", re.sub(r"\(.*?\)", "", str(s)).lower()).strip()      # noqa: E731
    t["alloy"] = t.Alloy.map(alloy_name)
    t2 = t[t["T"].notna() & t.M.notna() & (t.alloy != "")]
    comb = ["ik", "alloy", "medium", "paper", "Method", "M", "T"]       # a paper's combination
    fine = comb + ["Alloy", "sub", "dur", "oc", "ph"]                   # its series: nothing averaged over these
    sm = t2.groupby(fine + ["x"], dropna=False, sort=False).agg(y=("y", "mean"), ys=("y", list), G=("G", "first"), au=("au", "first"), name=("name", "first")).reset_index()
    sm["sid"] = sm.groupby(fine, dropna=False, sort=False).ngroup()
    sm["cid"] = sm.groupby(comb[:3], dropna=False, sort=False).ngroup()
    sm = sm[sm.groupby("cid").paper.transform("nunique") >= 2]
    n_comb = int(sm.cid.nunique())
    nser = sm.groupby(comb, dropna=False, sort=False).sid.transform("nunique")
    n_multi = int(sm[nser > 1].groupby(comb, dropna=False, sort=False).ngroups)
    sm = sm[nser == 1]
    recs = []
    for cid, c in sm.groupby("cid", sort=False):
        sers = [s.sort_values("x") for _, s in c.groupby("sid", sort=False)]
        for i in range(len(sers)):
            for j in range(i + 1, len(sers)):
                A, B = sers[i], sers[j]
                if A.paper.iloc[0] > B.paper.iloc[0]:
                    A, B = B, A
                if A.paper.iloc[0] == B.paper.iloc[0]:
                    continue
                dM = abs(np.log10(max(A.M.iloc[0], 1e-6)) - np.log10(max(B.M.iloc[0], 1e-6)))
                dT = abs(A["T"].iloc[0] - B["T"].iloc[0])
                if dM >= 0.02 or dT > T_TOL:
                    continue
                lo, hi = max(A.x.min(), B.x.min()) - 0.05, min(A.x.max(), B.x.max()) + 0.05
                dd = [sgn * (yy - np.interp(xx, Q.x.to_numpy(), Q.y.to_numpy())) for P_, Q, sgn in ((A, B, 1), (B, A, -1))
                      for xx, yy in zip(P_.x, P_.y) if lo <= xx <= hi]
                if not dd:
                    continue
                # the same measurement printed in both papers: at every concentration the two series share, a printed value of
                # one paper is within IDENT of a printed value of the other. Rows of one paper that disagree at one point are
                # averaged in y, so the test is on the single rows
                both = [(ya, yb) for xa, ya in zip(A.x, A.ys) for xb, yb in zip(B.x, B.ys) if abs(xa - xb) < 0.005]
                same_rows = bool(both) and all(any(abs(u - v) < IDENT for u in ya for v in yb) for ya, yb in both)
                aa, ab_ = surnames(A.au.iloc[0]), surnames(B.au.iloc[0])
                recs.append({"compound": A.ik.iloc[0], "name": A["name"].iloc[0], "alloy": A.alloy.iloc[0], "medium": A.medium.iloc[0],
                             "M": A.M.iloc[0], "method": A.Method.iloc[0], "method_b": B.Method.iloc[0],
                             "same_method": A.Method.iloc[0] == B.Method.iloc[0], "T_a": A["T"].iloc[0], "T_b": B["T"].iloc[0],
                             "paper_a": A.paper.iloc[0], "paper_b": B.paper.iloc[0], "G": A.G.iloc[0], "offset": float(np.mean(dd)),
                             "evaluations": len(dd), "max_abs_diff": float(np.max(np.abs(dd))), "same_rows": same_rows,
                             "shared_concentrations": len(both), "sid_a": int(A.sid.iloc[0]), "sid_b": int(B.sid.iloc[0]),
                             "au_a": A.au.iloc[0], "au_b": B.au.iloc[0], "alloy_a": A.Alloy.iloc[0], "alloy_b": B.Alloy.iloc[0], "hours_a": A.dur.iloc[0],
                             "hours_b": B.dur.iloc[0], "pH_a": A.ph.iloc[0], "pH_b": B.ph.iloc[0],
                             "authors": "unknown" if not (aa and ab_) else ("shared" if shared_author(aa, ab_) else "none shared")})
    PP = pd.DataFrame(recs)
    PP["identical"] = (PP.max_abs_diff < IDENT) | PP.same_rows          # largest difference, or the same rows
    grp = {q_: q_ for q_ in pd.unique(pd.concat([PP.paper_a, PP.paper_b]))}          # groups of papers linked by identical series

    def root(q_):
        while grp[q_] != q_:
            q_ = grp[q_]
        return q_

    for a_, b_ in zip(PP.paper_a[PP.identical], PP.paper_b[PP.identical]):
        grp[root(a_)] = root(b_)
    PP["papers_share_values"] = [root(a_) == root(b_) for a_, b_ in zip(PP.paper_a, PP.paper_b)]
    PP["same_hours"] = PP.hours_a == PP.hours_b
    PP.to_csv(RESULTS / "n_noise_paper_pairs.csv", index=False, float_format="%.4g")
    makeup = {}
    for nm, cls in (("4 two papers, shared author", "shared"), ("5 two papers, no shared author", "none shared")):
        for scope in ("steel", "all"):
            q0 = PP[PP.same_method & (PP.authors == cls) & ((PP.G == "steel") | (scope == "all"))]
            q = q0[~q0.papers_share_values]
            if not len(q):
                continue
            pp_ = q.groupby(["paper_a", "paper_b"]).size().sort_values(ascending=False)
            cc_ = q.groupby("compound").agg(name=("name", "first"), n=("name", "size")).sort_values("n", ascending=False)
            makeup[(nm, scope)] = ("compounds: " + "; ".join(f"{k[:50]} {v}" for k, v in zip(cc_["name"], cc_.n))
                                   + f" | largest pair of papers: {pp_.iloc[0]} of {len(q)} pairs of series")
            level(LV, nm, scope, q.offset ** 2 / 2, np.ones(len(q)), q.offset.abs() / np.sqrt(2), [], [], "pairs of series",
                  f"two papers, {'a shared author' if cls == 'shared' else 'no shared author'}: offset of two series (same compound, "
                  "name of the alloy, medium and strength, method, temperature)",
                  {"papers": len(set(q.paper_a) | set(q.paper_b)), "paper_pairs": int(len(pp_)), "compounds": int(q["compound"].nunique()),
                   "left_out_shared_values": int(len(q0) - len(q)), "abs_offset_min": float(q.offset.abs().min()),
                   "abs_offset_max": float(q.offset.abs().max())}, boot=False)
    # wider (the method may differ if need be): every series of one paper against every series of the other
    for nm, cls in (("4w two papers, shared author, any method", "shared"), ("5w two papers, no shared author, any method", "none shared")):
        for scope in ("steel", "all"):
            q = PP[(PP.authors == cls) & ~PP.papers_share_values & ((PP.G == "steel") | (scope == "all"))]
            if not len(q):
                continue
            upair = q.groupby(["paper_a", "paper_b"]).offset.mean()                          # one mean offset per pair of papers
            # the SD when one pair of papers is left out: how much the number hangs on a single pair
            loo = [float(np.sqrt((q.offset[(q.paper_a != a_) | (q.paper_b != b_)] ** 2).mean() / 2)) for a_, b_ in upair.index] \
                if len(upair) > 2 else [np.nan]
            level(LV, nm, scope, q.offset ** 2 / 2, np.ones(len(q)), q.offset.abs() / np.sqrt(2), [], [], "pairs of series",
                  f"two papers, {'a shared author' if cls == 'shared' else 'no shared author'}: offset of two series (same compound, "
                  "name of the alloy, medium and strength, temperature; the method may differ)",
                  {"papers": len(set(q.paper_a) | set(q.paper_b)), "paper_pairs": len(upair), "compounds": int(q["compound"].nunique()),
                   "same_method": int(q.same_method.sum()), "sd_paper_pairs": float(np.sqrt((upair ** 2).mean() / 2)),
                   "abs_offset_min": float(upair.abs().min()), "abs_offset_max": float(upair.abs().max()),
                   "series": len(set(q.sid_a) | set(q.sid_b)), "sd_loo_min": float(np.min(loo)), "sd_loo_max": float(np.max(loo)),
                   "pair_offsets": "; ".join(f"{v:+.2f}" for v in upair.sort_values(key=np.abs)),
                   "one_or_two_points": int((q.evaluations <= 2).sum()),
                   "alloys": ", ".join(f"{k} {v}" for k, v in q.alloy.value_counts().items())}, boot=False)
    n_unknown = int((PP.same_method & (PP.authors == "unknown")).sum())

    # level 6: the level of a paper that the model does not predict (upper bound)
    files = sorted((CACHE / "fm_pred").glob("study__lgbm_sar__rep*.parquet"))
    files = [f for f in files if not f.stem.endswith("__quick")]
    anova = None
    if files:
        import reps         # the mean prediction over exactly repetitions 0..N-1
        reps.expect([int(f.stem.split("__rep")[1]) for f in files], reps.N_REPS, "n_noise level 6: study__lgbm_sar")
        pm = np.mean([pd.read_parquet(f).set_index("sample_id").pred.reindex(d.sample_id).to_numpy(float) for f in files], axis=0)
        ok6 = np.isfinite(pm) & (np.asarray(G) == "steel")
        res = pd.DataFrame({"p": pgrp[ok6], "r": (y - pm)[ok6]})
        ps = res.groupby("p").r.agg(n="size", m="mean", ss=lambda v: ((v - v.mean()) ** 2).sum())

        def between(cnt):
            n, m, ss = ps.n.to_numpy() * 1.0, ps.m.to_numpy(), ps.ss.to_numpy()
            N, k = (cnt * n).sum(), cnt.sum()
            gm = (cnt * n * m).sum() / N
            msw = (cnt * ss).sum() / (N - k)
            msb = (cnt * n * (m - gm) ** 2).sum() / (k - 1)
            n0 = (N - (cnt * n ** 2).sum() / N) / (k - 1)
            return np.sqrt(max((msb - msw) / n0, 0)), np.sqrt(msw)

        sb, sw = between(np.ones(len(ps)))
        rng = np.random.default_rng(20261203)
        bb = np.array([between(np.bincount(rng.integers(0, len(ps), len(ps)), minlength=len(ps)).astype(float)) for _ in range(BOOT)])
        anova = {"sb": sb, "sb_lo": np.percentile(bb[:, 0], 2.5), "sb_hi": np.percentile(bb[:, 0], 97.5), "sw": sw, "papers": len(ps),
                 "rows": int(ps.n.sum()), "reps": len(files), "total": float(np.sqrt((res.r ** 2).mean()))}
        LV.append({"level": "6 level of a paper, not predicted", "scope": "steel", "sd": sb, "sd_lo": anova["sb_lo"], "sd_hi": anova["sb_hi"],
                   "robust_sd": np.nan, "ie_sd_at_0": float(ie_sd_at_zero(sb)), "n": int(ps.n.sum()), "n_unit": "rows", "clusters": len(ps),
                   "papers": len(ps), "what": "SD between papers of the residual of the compact model in the cross-validation over "
                   "papers (upper bound of the difference between laboratories; holds the error of the model)"})
    SC = pd.DataFrame(LV)
    SC.to_csv(RESULTS / "n_noise_levels.csv", index=False, float_format="%.4g")

    def one(nm, scope):
        return SC[(SC.level == nm) & (SC.scope == scope)].iloc[0]

    def fmt(r):
        return (f"SD {r.sd:.3f} [{r.sd_lo:.3f}, {r.sd_hi:.3f}] IP ({r.ie_sd_at_0:.0f} at 0), robust {r.robust_sd:.3f} "
                f"[{r.robust_lo:.3f}, {r.robust_hi:.3f}] ({r.ie_robust_at_0:.0f} at 0)")

    L.append("1. SCATTER BY LEVEL. SD of ONE value (or of the offset of ONE series) in IP: root mean square (pooled SD for the "
             "repeats), and a robust SD (median absolute value / 0.6745). 95 % bootstrap of papers (level 1: of the groups, given "
             "the three papers); none for levels 4 and 5.")
    r = one("1 repeats, one laboratory", "Mg")
    L.append(f"  1  repeats in one laboratory (hydrogen evolution on Mg, single results in CORDATA; {int(r.groups)} groups of 2 to "
             f"{int(REP.repeats.max())} repeats, {int(r['values'])} values, {int(r.df)} degrees of freedom, {int(r.papers)} papers): {fmt(r)}")
    L.append(f"       the group with the largest sum of squares ({REP.inhibitor[big1]} on {REP.alloy[big1]}, IE {REP.ie_values[big1]}) holds "
             f"{100 * r.largest_group_share:.0f} % of it; SD without it {r.sd_without_largest:.3f}. By paper: "
             + "; ".join(f"{doi} {s:.3f}" for doi, s in by_paper1) + ". The efficiencies are listed as whole numbers.")
    L.append("       by level of the group: " + "; ".join(f"{lab}: {n} groups, SD {s:.3f} IP (SD of the listed efficiencies {e:.1f} IE points)" for lab, n, s, e in bands))
    L.append(f"       SD OF THE MEAN OF {N_MEAN} SINGLE TESTS (SD / sqrt {N_MEAN}), the scatter of a printed value that is such a mean: "
             f"{r.sd_mean_of_n:.3f} [{r.sd_lo / np.sqrt(N_MEAN):.3f}, {r.sd_hi / np.sqrt(N_MEAN):.3f}] IP ({r.ie_sd_mean_of_n_at_0:.0f} at 0). "
             "Averaging repeats does not reduce the differences between series and laboratories (levels 3 to 5).")
    for scope in ("steel", "all"):
        r = one("2 neighbours in a series", scope)
        L.append(f"  2  a value against its neighbours in a concentration series, {scope}: {fmt(r)} ({r.n} inner points, {int(r.groups)} "
                 f"series, {int(r.papers)} papers)")
    L.append("       steel, by part (points, SD, robust): " + "; ".join(f"{lab}: {n}, {s:.3f}, {rb:.3f}" for lab, n, s, rb in by2))
    L.append("       Neither a lower nor an upper bound of the scatter of one test: the blank is shared by a series and printed values "
             "are often means (both pull the number down), curvature of the course pushes it up (it grows with the spacing).")
    for nm, lab in (("3a two methods, values", "3a two methods in one paper, every pair of values"), ("3b two methods, series", "3b two methods in one paper, offset of two series")):
        for scope in ("steel", "all"):
            r = one(nm, scope)
            L.append(f"  {lab}, {scope}: {fmt(r)} ({r.n} {r.n_unit}, {int(r.papers)} papers; {int(r.equal_values)} with exactly equal values, "
                     f"without them SD {r.sd_without_equal:.3f}, robust {r.robust_without_equal:.3f})")
    L.append("       steel, by pair of methods (pairs, median difference, SD of one value, robust): " + "; ".join(
        f"{a} / {b}: {n}, {md:+.3f}, {s:.3f}, {rb:.3f}" for a, b, n, md, s, rb in mp.head(6).itertuples(index=False)))
    L.append(f"  4, 5  two papers, same compound, NAME OF THE ALLOY, medium and strength, method, temperatures at most {T_TOL:g} degC apart: "
             f"{n_comb} combinations of compound, alloy name and medium occur in two or more papers ({n_multi} combinations of a paper "
             f"with more than one series left out); {int(PP.same_method.sum())} pairs of series with overlapping concentrations ({int((PP.same_method & PP.identical).sum())} "
             f"with identical values; all {int((PP.same_method & PP.papers_share_values).sum())} pairs between papers that are linked by such a pair are left "
             f"out: these papers print the same measurements; {n_unknown} with unknown authors, in neither class). Exposure time, surface "
             "state and pH are not matched between the two papers. NO INTERVALS: a handful of pairs of papers.")
    for nm, lab in (("4 two papers, shared author", "4  shared author"), ("5 two papers, no shared author", "5  no shared author")):
        for scope in ("steel", "all"):
            q = SC[(SC.level == nm) & (SC.scope == scope)]
            if len(q):
                r = q.iloc[0]
                L.append(f"  {lab}, {scope}: SD {r.sd:.3f} IP ({r.ie_sd_at_0:.0f} at 0), robust {r.robust_sd:.3f}; |offset| {r.abs_offset_min:.3f} to "
                         f"{r.abs_offset_max:.3f} ({r.n} pairs of series, {int(r.paper_pairs)} pairs of papers, {int(r.papers)} papers, "
                         f"{int(r.compounds)} compounds; {int(r.left_out_shared_values)} pairs between papers with the same values left out). "
                         f"{makeup[(nm, scope)]}")
            else:
                L.append(f"  {lab}, {scope}: no pairs")
    for nm, cls in (("4  shared author", "shared"), ("5  no shared author", "none shared")):
        q = PP[PP.same_method & (PP.authors == cls) & ~PP.papers_share_values]
        sd_of = lambda v: float(np.sqrt((v ** 2).mean() / 2)) if len(v) else np.nan                  # noqa: E731
        L.append(f"  {nm}, all metals: alloy names " + ", ".join(f"{k} {v}" for k, v in q.alloy.value_counts().items())
                 + f"; exposure time the same in {int(q.same_hours.sum())} of {len(q)} pairs of series (SD of these {sd_of(q.offset[q.same_hours]):.3f}, "
                 f"of the others {sd_of(q.offset[~q.same_hours]):.3f})")
    L.append("  WIDER, ONLY BECAUSE THE STRICT MATCH LEAVES SO FEW: the method may differ between the two papers (every series of "
             "one paper against every series of the other; two methods in ONE paper already give offsets with the SD of level 3b):")
    for nm in ("4w two papers, shared author, any method", "5w two papers, no shared author, any method"):
        for scope in ("steel", "all"):
            q = SC[(SC.level == nm) & (SC.scope == scope)]
            if not len(q):
                L.append(f"  {nm[:2]}, {scope}: no pairs")
                continue
            w = q.iloc[0]
            L.append(f"  {nm}, {scope}: SD {w.sd:.3f} IP ({w.ie_sd_at_0:.0f} at 0; a factor of {10 ** w.sd:.1f} in the remaining rate), "
                     f"robust {w.robust_sd:.3f} ({w.n} pairs of series from {int(w.series)} distinct series, {int(w.same_method)} of the pairs "
                     f"with the same method; {int(w.paper_pairs)} pairs of papers, {int(w.papers)} papers, {int(w.compounds)} compounds); SD "
                     f"with one pair of papers left out {w.sd_loo_min:.3f} to {w.sd_loo_max:.3f}; one mean offset per pair of papers: "
                     f"{w.pair_offsets} (SD {w.sd_paper_pairs:.3f}); alloy names: {w.alloys}")
    wq = PP[~PP.papers_share_values]
    L.append(f"  any method, counts: {len(PP)} pairs of series, {int(PP.identical.sum())} of them the same measurement in both papers (largest "
             f"difference below {IDENT:g} IP, or the same printed value at every shared concentration); all {int(PP.papers_share_values.sum())} "
             f"pairs between papers linked by such a pair left out; of the other {len(wq)}: {int((wq.authors == 'shared').sum())} shared author, "
             f"{int((wq.authors == 'none shared').sum())} no shared author, {int((wq.authors == 'unknown').sum())} unknown authors "
             f"({wq[wq.authors == 'unknown'].groupby(['paper_a', 'paper_b']).ngroups} pairs of papers). Authors: ref_authors, and for "
             f"{int(au_p.fb.sum())} papers of CORDATA and ExCorr 1 without it the author list of the column References (found for "
             f"{int((au_p.fb & au_p.has).sum())}); {int((~au_p.has).sum())} of {len(au_p)} papers have no authors.")
    L.append("  The pairs of series share series (every series of one paper against every series of the other) and are not independent; a "
             "pair of papers counts once per pair of methods and temperatures. Per pair of papers (pairs of series, with the same method, "
             "mean offset, range, exposure time the same; authors):")
    for cls in ("none shared", "shared", "unknown"):
        for (pa_, pb_), g_ in wq[wq.authors == cls].groupby(["paper_a", "paper_b"]):
            L.append(f"    {cls:11s} {pa_} / {pb_}: {g_['name'].iloc[0][:44]} on {g_.alloy.iloc[0]}, {g_.M.iloc[0]:g} M {g_.medium.iloc[0]}; "
                     f"{len(g_)} ({int(g_.same_method.sum())}), {g_.offset.mean():+.3f}, {g_.offset.min():+.3f} to {g_.offset.max():+.3f}, "
                     f"{int(g_.same_hours.sum())}; [{str(g_.au_a.iloc[0])[:60]}] / [{str(g_.au_b.iloc[0])[:60]}]")
    L.append("       The same name of the alloy (often a class such as mild steel) is not the same material: what differs between the two "
             "alloys is not reported and is part of these offsets, together with the exposure time where it differs and the laboratory.")
    if anova:
        L.append(f"  6  level of a paper that compound and recorded conditions do not predict (upper bound; compact model, cross-validation "
                 f"over papers, mean of {anova['reps']} repetitions; steel, {anova['rows']} rows of {anova['papers']} papers): SD between "
                 f"papers {anova['sb']:.3f} [{anova['sb_lo']:.3f}, {anova['sb_hi']:.3f}] IP ({ie_sd_at_zero(anova['sb']):.0f} at 0); SD of the "
                 f"residual inside a paper {anova['sw']:.3f}; root mean square of the residual {anova['total']:.3f}. It holds the error of "
                 "the model about the level of a paper (mostly about its compounds) besides the differences between laboratories.")
    else:
        L.append("  6  not computed: cache/fm_pred/study__lgbm_sar__rep*.parquet missing")
    ratio = SC[SC.robust_sd.notna() & SC.level.str[0].isin(list("123"))]
    L.append(f"  SD / robust SD at levels 1 to 3: {(ratio.sd / ratio.robust_sd).min():.1f} to {(ratio.sd / ratio.robust_sd).max():.1f}: most "
             "values agree closely and a minority is far off. Direct comparisons between papers are few and not a random sample.")
    # absolute deviation of ONE value (or of the offset of ONE series) behind each level of the figure of the Results
    SHOWN = [("1 repeats, one laboratory", "Mg", "single test repeated in one\nlaboratory (Mg, hydrogen evolution)"),
             ("2 neighbours in a series", "steel", "against the neighbours in a\nconcentration series (steel)"),
             ("3b two methods, series", "steel", "two methods, one paper,\noffset of the series (steel)"),
             ("4w two papers, shared author, any method", "all", "two papers, shared author, same alloy\nname (all metals; {k} pairs of papers)"),
             ("5w two papers, no shared author, any method", "all", "two papers, no shared author, same alloy\nname ({k} pairs of papers, one mark each)")]
    pp_ok = PP[~PP.papers_share_values]
    DEV = {"1 repeats, one laboratory": ab1, "2 neighbours in a series": np.abs(r2[st2]),
           "3b two methods, series": np.abs(so[so.G == "steel"].d.to_numpy()) / np.sqrt(2),
           "4w two papers, shared author, any method": pp_ok[pp_ok.authors == "shared"].offset.abs().to_numpy() / np.sqrt(2),
           "5w two papers, no shared author, any method": pp_ok[pp_ok.authors == "none shared"].offset.abs().to_numpy() / np.sqrt(2)}
    for nm, scope, _ in SHOWN:
        assert len(DEV[nm]) == int(one(nm, scope).n) and abs(np.median(DEV[nm]) / 0.6745 - one(nm, scope).robust_sd) < 1e-9, \
            f"deviations of {nm} do not match the level"
    pd.concat([pd.DataFrame({"level": nm, "abs_deviation_ip": np.sort(v)}) for nm, v in DEV.items()]).to_csv(
        RESULTS / "n_noise_deviations.csv", index=False, float_format="%.4g")
    L.append("  Absolute deviation of one value or series (IP), median / 90 % quantile / share above 0.2: " + "; ".join(
        f"{nm}: {np.median(v):.3f} / {np.quantile(v, 0.9):.3f} / {100 * (v > 0.2).mean():.0f} %" for nm, v in DEV.items()))
    L.append("")
    sig_rep = float(one("1 repeats, one laboratory", "Mg").sd)
    sig_mean = sig_rep / np.sqrt(N_MEAN)
    sig_ser = float(one("2 neighbours in a series", "steel").sd)

    # 2. concordance --------------------------------------------------------------------------------------------
    ok = cell >= 0
    cm = pd.DataFrame({"cell": cell[ok], "c": comp[ok], "y": y[ok], "paper": pgrp[ok], "fam": G[ok]}).groupby(
        ["cell", "c"], sort=False).agg(y=("y", "mean"), paper=("paper", "first"), fam=("fam", "first")).reset_index()
    ncomp = cm.groupby("cell").c.transform("size")
    cm = cm[(ncomp >= 2) & (ncomp <= CAP)]
    recs = []
    for cid, g in cm.groupby("cell", sort=False):
        c, v = g.c.to_numpy(), g.y.to_numpy()
        o = np.argsort(c)
        c, v = c[o], v[o]
        i, j = np.triu_indices(len(c), 1)
        dv = v[i] - v[j]
        keep = dv != 0
        recs.append(pd.DataFrame({"pair": pd.Series(c[i[keep]]) + "|" + pd.Series(c[j[keep]]), "pos": (dv[keep] > 0),
                                  "paper": g.paper.iloc[0], "fam": g.fam.iloc[0]}))
    R = pd.concat(recs, ignore_index=True)
    conc = []
    for scope, Rs in (("steel", R[R.fam == "steel"]), ("all", R)):
        wp = Rs.groupby(["pair", "paper"]).pos.agg(["sum", "size"])
        wp["agree"] = wp["sum"] * (wp["sum"] - 1) / 2 + (wp["size"] - wp["sum"]) * (wp["size"] - wp["sum"] - 1) / 2
        wp["tot"] = wp["size"] * (wp["size"] - 1) / 2
        fp = Rs.groupby(["pair", "fam"]).pos.agg(["sum", "size"])
        fp["agree"] = fp["sum"] * (fp["sum"] - 1) / 2 + (fp["size"] - fp["sum"]) * (fp["size"] - fp["sum"] - 1) / 2
        fp["tot"] = fp["size"] * (fp["size"] - 1) / 2
        w_pair = wp.groupby("pair")[["agree", "tot"]].sum()
        f_pair = fp.groupby("pair")[["agree", "tot"]].sum()
        a_pair = (f_pair - w_pair.reindex(f_pair.index).fillna(0))          # pairs of cells in different papers
        for kind, tt in (("two cells of the same paper", w_pair), ("two cells of different papers, same family", a_pair)):
            tt = tt[tt.tot > 0]
            conc.append({"scope": scope, "kind": kind, "concordance_pooled": float(tt.agree.sum() / tt.tot.sum()),
                         "concordance_per_compound_pair": float((tt.agree / tt.tot).mean()), "compound_pairs": len(tt),
                         "cell_pairs": int(tt.tot.sum())})
    CO = pd.DataFrame(conc)
    CO.to_csv(RESULTS / "n_noise_concordance.csv", index=False, float_format="%.4g")
    # only this file: two cells of one paper usually differ in one condition, two cells of two
    # papers in several, and the comparison does not control for that; so it is no measure of the scatter

    # 3. what the score can reach under an assumed scatter -------------------------------------------------------
    st_rows = G == "steel"
    S = score.CellScorer(d, st_rows, group=None, B=1)
    idx = np.flatnonzero(S.inc)
    cells_i, unit_i = S.cell[idx], S.uid_row[idx]
    yc = y[idx] - pd.Series(y[idx]).groupby(cells_i).transform("mean").to_numpy()
    nu = S.nu
    sst_u = np.bincount(unit_i, yc ** 2, nu)
    n_u = np.bincount(unit_i, minlength=nu).astype(float)
    ncell_u = pd.Series(cells_i).groupby(unit_i).nunique().reindex(range(nu)).fillna(0).to_numpy()
    vobs = sst_u / np.maximum(n_u - ncell_u, 1)                  # within-cell variance per paper (df = rows - cells)

    def simulate(sig, seed):
        """Per paper the mean and SD over the simulations of the perfect predictor's R2c; NaN where vobs <= sig^2."""
        can = vobs > sig ** 2
        shrink = np.sqrt(np.where(can, 1 - sig ** 2 / np.where(vobs > 0, vobs, np.nan), 0.0))
        true = yc * shrink[unit_i]
        tc = true - pd.Series(true).groupby(cells_i).transform("mean").to_numpy()
        rng = np.random.default_rng(seed)
        out = []
        for _ in range(SIMS):
            meas = true + rng.normal(0, sig, len(true))
            mc_ = meas - pd.Series(meas).groupby(cells_i).transform("mean").to_numpy()
            with np.errstate(all="ignore"):
                out.append(1 - np.bincount(unit_i, (mc_ - tc) ** 2, nu) / np.bincount(unit_i, mc_ ** 2, nu))
        out = np.array(out)
        return np.where(can, np.nanmean(out, 0), np.nan), np.where(can, np.nanstd(out, 0), np.nan)

    m_ser, s_ser = simulate(sig_ser, 1)
    SIM = pd.DataFrame({"paper": S.upaper, "rows_in_cells": n_u.astype(int), "cells": ncell_u.astype(int), "within_cell_var": vobs,
                        "var_ratio": vobs / sig_ser ** 2, "r2c_perfect_mean": m_ser, "r2c_perfect_sd": s_ser,
                        "var_ratio_mean_of_n": vobs / sig_mean ** 2, "var_ratio_single_repeat": vobs / sig_rep ** 2})
    SIM = SIM[SIM.rows_in_cells > 0]        # papers whose labels are all equal inside their cells stay (ratio 0)
    cv = pd.read_csv(RESULTS / "n_why_large_papers_cv.csv")[["paper", "r2c", "r2c_sd", "pairs"]]
    SIM = SIM.merge(cv, on="paper", how="left")
    SIM.drop(columns=["r2c", "r2c_sd", "pairs"]).to_csv(RESULTS / "n_noise_sim.csv", index=False, float_format="%.4g")   # no per-paper model scores
    big = SIM.rows_in_cells >= 50
    L.append(f"2. WHAT R2 INSIDE CELLS CAN REACH UNDER AN ASSUMED SCATTER INSIDE THE CELLS OF A PAPER ({len(SIM)} steel papers with a scored "
             f"cell; {SIMS} simulations of a perfect predictor per paper). The scatter inside a cell of a steel paper is not measured. "
             f"Assumed for the simulation: 'series' = SD {sig_ser:.3f} IP (level 2 on steel). Beside it two levels from the real "
             f"repeats (level 1, another metal and test): the mean of {N_MEAN} tests, SD {sig_mean:.3f} IP, and a single test, SD "
             f"{sig_rep:.3f} IP. A paper whose labels inside cells spread LESS than an assumed scatter contradicts that assumption:")
    for lab, col in (("series", "var_ratio"), (f"mean of {N_MEAN} tests", "var_ratio_mean_of_n"), ("single test", "var_ratio_single_repeat")):
        L.append(f"  {lab}: label variance inside cells at or below the assumed scatter in {int((SIM[col] <= 1).sum())} of {len(SIM)} papers "
                 f"({int(((SIM[col] <= 1) & big).sum())} of the {int(big.sum())} papers with 50 or more rows in cells)")
    from scipy.stats import chi2
    dfp = (SIM.rows_in_cells - SIM.cells).clip(lower=1)
    L.append(f"  A label variance at or below the assumed one also arises by chance. One-sided test per paper (df = rows - cells; the "
             f"label variance times df over the assumed variance below the 5 % quantile of chi-square; {0.05 * len(SIM):.0f} of {len(SIM)} "
             "papers expected by chance if every paper had exactly the assumed scatter and no difference between compounds):")
    sig_below = {}
    for lab, s_ in (("series", sig_ser), (f"mean of {N_MEAN} tests", sig_mean), ("single test", sig_rep)):
        below = (SIM.within_cell_var * dfp / s_ ** 2 < chi2.ppf(0.05, dfp)).to_numpy()
        sig_below[lab] = int(below.sum())
        L.append(f"  {lab}: label variance significantly below the assumed scatter in {int(below.sum())} of {len(SIM)} papers "
                 f"({int((below & big.to_numpy()).sum())} of the {int(big.sum())} papers with 50 or more rows in cells)")
    L.append("  The SD of a single repeat on Mg is larger than the whole spread of the values in the cells of these steel papers; for "
             "the two smaller assumed levels the count is what chance gives.")
    sim_ok = SIM[SIM.var_ratio > 1]
    b = sim_ok.assign(bin=pd.cut(sim_ok.rows_in_cells, BINS, right=False)).groupby("bin", observed=True)
    L.append("  Papers that agree with the assumed scatter 'series', per bin of rows in cells: papers, median of the per-paper mean R2c "
             "of the perfect predictor (median SD over simulations):")
    for bn, g in b:
        L.append(f"  rows in cells {str(bn):14s} {len(g):4d} papers: perfect predictor {g.r2c_perfect_mean.median():.3f} "
                 f"({g.r2c_perfect_sd.median():.3f})")
    vb = sim_ok.assign(bin=pd.cut(sim_ok.var_ratio, RB, right=False)).groupby("bin", observed=True)
    L.append("  By the ratio of the paper's label variance inside cells to the variance of the assumed scatter 'series' (papers; median "
             "perfect-predictor R2c, expectation 1 - 1 / ratio; compact model median [quartiles]):")
    low = SIM[SIM.var_ratio <= 1]
    L.append(f"  ratio at or below 1   {len(low):4d} papers: not simulated; compact {low.r2c.median():+.3f} [{low.r2c.quantile(.25):+.3f}, "
             f"{low.r2c.quantile(.75):+.3f}]")
    for bn, g in vb:
        lab = f"{bn.left:g} to {bn.right:g}" if bn.right < 1e8 else f"{bn.left:g} and more"
        L.append(f"  ratio {lab:14s} {len(g):4d} papers: perfect {g.r2c_perfect_mean.median():.3f}; compact "
                 f"{g.r2c.median():+.3f} [{g.r2c.quantile(.25):+.3f}, {g.r2c.quantile(.75):+.3f}]")
    rho = SIM[["r2c", "var_ratio"]].corr("spearman").r2c
    L.append(f"  Spearman of the compact model's per-paper R2c with the variance ratio {rho.var_ratio:+.2f} (all {len(SIM)} papers)")
    L.append("  The variance ratio and R2 inside cells share the labels (ratio = within-cell SST / (df x variance of the scatter); "
             "R2c = 1 - SSE / SST): papers with little within-cell variance cannot reach a high R2c under a noise floor, so the "
             "correlation is partly mechanical. It shows what the metric can reach on a paper, not how good the model is.")
    L.append("")

    # 4. the rule of the test papers on the IP scale -------------------------------------------------------------
    Ga = np.asarray(mk["family"])
    pa = rankm.paper_key(d_all).astype(str).to_numpy()
    ca = np.asarray(rankm.cell_key(d_all))
    sa = (Ga == "steel") & (ca >= 0)
    ta = pd.DataFrame({"p": pa[sa], "cell": ca[sa], "c": d_all.compound.astype(str).to_numpy()[sa], "y": d_all.y.to_numpy(float)[sa]})
    ta = ta[ta.groupby("cell").c.transform("nunique") >= 2]
    ta["dev"] = ta.y - ta.groupby("cell").y.transform("mean")
    RU = ta.groupby("p").agg(rows_in_cells=("y", "size"), ss=("dev", lambda v: (v ** 2).sum()), mean_ip=("y", "mean")).reset_index().rename(columns={"p": "paper"})
    RU["sd_in_cells_ip"] = np.sqrt(RU.ss / RU.rows_in_cells)
    RU["rows"] = RU.paper.map(pd.Series(pa[Ga == "steel"]).value_counts())
    RU["max_cell_compounds"] = RU.paper.map(ta.groupby(["p", "cell"]).c.nunique().groupby("p").max())
    sp = pd.read_csv(RESULTS / "fs_steel_papers.csv").set_index("paper")
    RU["sd_in_cells_ie_rule"] = RU.paper.map(sp.sd_in_cells)
    RU["test"] = RU.paper.map(sp.test.astype(str).str.lower() == "true").fillna(False).astype(bool)
    RU["passed_rule"] = RU.paper.isin(sp.index)
    RU = RU[(RU.rows >= 30) & (RU.max_cell_compounds >= 5)].drop(columns="ss").sort_values("sd_in_cells_ip").reset_index(drop=True)
    # fs_steel_papers.csv lists the 21 papers that passed the rule; a paper that meets the two size conditions and is not
    # listed failed the 10 IE points
    assert (RU.passed_rule.sum() == len(sp) and RU.test.sum() == 10
            and RU.sd_in_cells_ie_rule[RU.passed_rule].ge(10).all()), "section 4: the candidates of the rule are not rebuilt (fs_steel_papers.csv)"
    RU.to_csv(RESULTS / "n_noise_rule.csv", index=False, float_format="%.4g")
    TT = RU[RU.test]
    L.append("3. THE RULE OF THE TEST PAPERS ON THE IP SCALE (description; all steel rows; the test set is fixed, nothing is chosen "
             f"here). {len(RU)} steel papers have >= 30 values and a cell with >= 5 compounds; {int(RU.passed_rule.sum())} of them passed "
             "the rule 'SD of the values inside cells >= 10 IE points' (IE clipped to 0-100), 10 of these were drawn as the test set.")
    L.append(f"  SD of IP inside cells of the ten test papers: {TT.sd_in_cells_ip.min():.3f} to {TT.sd_in_cells_ip.max():.3f} (median "
             f"{TT.sd_in_cells_ip.median():.3f}); below the assumed scatter 'series' ({sig_ser:.3f}): {int((TT.sd_in_cells_ip < sig_ser).sum())}; "
             f"below the SD of a single repeat ({sig_rep:.3f}): {int((TT.sd_in_cells_ip < sig_rep).sum())} ("
             + ", ".join(f"{p} {s:.3f}" for p, s in zip(TT.paper, TT.sd_in_cells_ip) if s < sig_rep) + ")")
    for lab, thr in ((f"SD in IP >= {sig_ser:.3f} (series)", sig_ser), (f">= {np.sqrt(2) * sig_ser:.3f} (twice the variance, series)", np.sqrt(2) * sig_ser),
                     (f">= {sig_rep:.3f} (a single repeat)", sig_rep), (f">= {np.sqrt(2) * sig_rep:.3f} (twice the variance, a single repeat)", np.sqrt(2) * sig_rep)):
        a_ = RU.sd_in_cells_ip >= thr
        only = RU[a_ & ~RU.passed_rule]
        L.append(f"  a rule {lab}: {int(a_.sum())} papers; {int((a_ & RU.passed_rule).sum())} of them passed the rule in IE points, "
                 f"{int((~a_ & RU.passed_rule).sum())} passed that one only, {len(only)} this one only; test papers that pass: "
                 f"{int((a_ & RU.test).sum())} of 10")
    add_ = RU[(RU.sd_in_cells_ip >= sig_ser) & ~RU.passed_rule]
    eff = lambda v: 100 * (1 - 10 ** -v)                              # noqa: E731
    L.append(f"  level of the papers (median over papers of the mean IP of the rows in cells, and the efficiency it stands for): passed the "
             f"rule in IE points {RU[RU.passed_rule].mean_ip.median():.2f} ({eff(RU[RU.passed_rule].mean_ip.median()):.0f} %); only a rule SD in IP "
             f">= {sig_ser:.3f} would pass them {add_.mean_ip.median():.2f} ({eff(add_.mean_ip.median()):.0f} %; {int((add_.mean_ip >= 1).sum())} "
             f"of {len(add_)} with a mean IP of 1 or more, i.e. 90 % and more)")
    L.append(f"  Spearman of the SD in IE points (rule) with the SD in IP over the {int(RU.passed_rule.sum())} papers that passed: "
             f"{RU[RU.passed_rule][['sd_in_cells_ie_rule', 'sd_in_cells_ip']].corr('spearman').iloc[0, 1]:+.2f}. A rule in IE points "
             "favours papers at middle efficiencies; papers whose compounds all work well differ little in IE points.")
    (RESULTS / "n_noise_numbers.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))

    import matplotlib.pyplot as plt
    import n_style as st
    from matplotlib.lines import Line2D

    # figure of the Results: scatter by level, and how the deviations are distributed
    COL = ["#4C72B0", "#DD8452", "#55A868", "#8172B3", "#555555"]
    from matplotlib.ticker import FuncFormatter
    plain = FuncFormatter(lambda v, _: f"{v:g}")                     # log ticks as 0.01, 0.1, 1: no small superscripts
    # drawn at the printed width with the type of n_style: the row labels of a) are shorter (same meaning)
    # and the legend of the marks sits below the figure
    LAB = {"1 repeats, one laboratory": "single test repeated in\none lab (Mg, H$_2$ evolution)",
           "2 neighbours in a series": "neighbours in a series of\nconcentrations (steel)",
           "3b two methods, series": "two methods, one paper,\nseries offset (steel)",
           "4w two papers, shared author, any method": "two papers, shared author,\nsame alloy name (all\nmetals; {k} pairs of papers)",
           "5w two papers, no shared author, any method": "two papers, no shared\nauthor, same alloy name\n({k} pairs, one mark each)"}
    YP = [4.45, 3.45, 2.45, 1.3, 0.0]        # height of the rows: more room for the three-line labels at the bottom
    fig, ax = plt.subplots(1, 2, figsize=(st.WIDTH, 4.0), gridspec_kw={"width_ratios": [1.2, 1]})
    a = ax[0]
    yt = []
    for k, (nm, scope, _lab) in enumerate(SHOWN):
        r = one(nm, scope)
        lab = LAB[nm]
        yy = YP[k]
        if nm.startswith("5w"):                 # a few cases and no estimate: one mark per pair of papers
            cases = np.array([abs(float(s_)) for s_ in str(r.pair_offsets).split("; ")]) / np.sqrt(2)
            a.plot(cases, [yy] * len(cases), "x", color=COL[k], ms=4.5, mew=1.1)
            yt.append((yy, lab.format(n=int(r.n), k=int(r.paper_pairs))))
            continue
        has_ci = not pd.isna(r.get("sd_lo", np.nan))
        if has_ci:
            a.plot([r.sd_lo, r.sd_hi], [yy + 0.13] * 2, color=COL[k], lw=1)
            a.plot([r.robust_lo, r.robust_hi], [yy - 0.13] * 2, color=COL[k], lw=1)
        a.plot(r.sd, yy + 0.13, "o", color=COL[k], ms=4.5)
        a.plot(r.robust_sd, yy - 0.13, "o", mfc="white", color=COL[k], ms=4.5)
        a.text((r.sd_hi if has_ci else r.sd) + 0.015, yy + 0.13, f"{r.sd:.2f}", va="center")
        yt.append((yy, lab.format(n=int(r.n), k=0 if pd.isna(r.get("paper_pairs", np.nan)) else int(r.paper_pairs))))
    r1 = one("1 repeats, one laboratory", "Mg")
    a.plot(r1.sd_mean_of_n, YP[0] + 0.13, "D", color=COL[0], ms=3.5)
    a.annotate(f"mean of {N_MEAN} tests {r1.sd_mean_of_n:.2f}", (r1.sd_mean_of_n, YP[0] + 0.13), xytext=(-2, 6),
               textcoords="offset points", ha="left")
    a.set_yticks([v for v, _ in yt], [s for _, s in yt])
    for tick, c in zip(a.get_yticklabels(), COL):
        tick.set_color(c)
    a.set_ylim(-0.55, YP[0] + 0.75)
    a.set_xlim(0, max(0.4, 1.08 * float(cases.max())))
    a.xaxis.set_major_formatter(plain)
    a.set_xlabel("SD of one value or series (IP)")
    sec = a.secondary_xaxis("top", functions=(ie_sd_at_zero, ip_sd_of))
    sec.set_xlabel("the same in IE points at IE 0")
    sec.set_xticks([0, 50, 100, 300])          # 25 left out: it ran into 50 at 9 pt
    a.set_title("a) Scatter by level", pad=36)
    fig.legend(handles=[Line2D([], [], marker="o", ls="", color=st.DARK, ms=4.5, label="SD"),
                        Line2D([], [], marker="o", ls="", color=st.DARK, mfc="white", ms=4.5, label="robust SD"),
                        Line2D([], [], marker="x", ls="", color=st.DARK, ms=4.5, mew=1.1, label="one pair of papers")],
               frameon=False, loc="lower center", ncol=3, handletextpad=0.3, columnspacing=1.5)
    a = ax[1]
    for k, (nm, scope, lab) in enumerate(SHOWN):
        v = np.sort(np.clip(DEV[nm], 0.003, None))
        a.step(v, np.arange(1, len(v) + 1) / len(v), where="post", color=COL[k], lw=1.1)
    a.set_xscale("log")
    a.set_xlim(0.003, 1.5)
    a.set_ylim(0, 1.02)
    a.set_xlabel("absolute deviation (IP)")
    a.set_ylabel("share of the values below")
    a.xaxis.set_major_formatter(plain)
    a.set_title("b) Distribution of deviations", x=-0.33)      # from above the y label: room for the title
    fig.tight_layout(rect=(0, 0.07, 1, 1), w_pad=1.5)
    st.save(fig, "n_scatter")

    # figure of the appendix: what the score can reach
    fig, ax = plt.subplots(1, 2, figsize=(st.WIDTH, 3.5))
    a = ax[0]
    a.scatter(sim_ok.rows_in_cells, sim_ok.r2c_perfect_mean.clip(-0.55, 1), s=4, color=st.LIGHT, lw=0)
    mid = lambda g_: [np.sqrt(bn.left * min(bn.right, SIM.rows_in_cells.max())) for bn, _ in g_]      # noqa: E731
    a.plot(mid(b), b.r2c_perfect_mean.median().to_numpy(), "-o", color=st.BLUE, ms=3, label="median")
    a.set_xscale("log")
    a.axhline(0, color=st.MUTED, lw=0.6)
    a.set_xlabel("rows in cells of the paper")
    a.xaxis.set_major_formatter(plain)
    a.set_title("a) Perfect predictor (simulation)")
    a.set_ylim(-0.6, 1.05)
    a.set_ylabel("per-paper R2 inside cells" + chr(10) + f"(assumed scatter {sig_ser:.2f} IP;" + chr(10) + "clipped at -0.55)")
    a.legend(frameon=False, loc="lower right")
    a = ax[1]
    a.scatter(SIM.var_ratio, SIM.r2c.clip(-2, 1), s=4, color=st.LIGHT, lw=0)
    edges = [(SIM.var_ratio.min(), 1.0)] + [(bn.left, min(bn.right, SIM.var_ratio.max())) for bn, _ in vb]
    a.plot([np.sqrt(max(lo, 0.25) * hi) for lo, hi in edges], [low.r2c.median()] + list(vb.r2c.median().to_numpy()), "-o", color=st.BLUE,
           ms=3, label="compact model, median")
    xr = np.geomspace(1.02, SIM.var_ratio.max(), 100)
    a.plot(xr, 1 - 1 / xr, "--", color=st.DARK, lw=1, label="perfect predictor")
    a.axvline(1, color=st.MUTED, lw=0.6, ls=":")
    a.set_xscale("log")
    a.axhline(0, color=st.MUTED, lw=0.6)
    a.set_xlabel("label variance inside cells /" + chr(10) + "variance of the assumed scatter")
    a.set_ylabel("per-paper R2 inside cells" + chr(10) + "(clipped at -2)")
    a.xaxis.set_major_formatter(plain)
    a.set_title("b) Variance ratio")
    a.set_ylim(-2.15, 1.85)                     # room above the points (clipped at 1) for the legend
    a.set_yticks([-2, -1.5, -1, -0.5, 0, 0.5, 1])
    a.legend(frameon=False, loc="upper left", handlelength=1.6)
    fig.tight_layout(w_pad=1.5)
    st.save(fig, "n_noise")

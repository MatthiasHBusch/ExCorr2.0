"""Resolve the interim stereo markers of ExCorr 2.0 step by step (the release is not changed).

    python stereo_resolve.py init <parquet>     entries: one per paper, structure and name with an open element
    python stereo_resolve.py names              close entries whose own name states the configuration or a racemate
    python stereo_resolve.py convention         E for CH=N of imines and hydrazones and for azo bonds (marked assumed)
    python stereo_resolve.py apply <parquet>    write the final markers per row (stereo_final_v2_0.csv)

State: stereo_entries.csv. Per entry: smiles_now (the structure with what is assigned so far), basis (the steps that
assigned something, separated by " | "), evidence, and the flags mixture / not_stated.

Final stereo_status per row:
    none_possible, specified, no_structure   as set by stereo_flags.py
    specified      also: every open element assigned from the paper (name, drawing, text)
    assumed        every open element assigned, at least one of them by a convention and not from the paper
    mixture        the paper states a racemate or a mixture of isomers; the open centres stay unassigned
    not_stated     the paper was read and gives no configuration for what is still open
    unclear, partly_specified   still interim
"""
import re
import sys
from pathlib import Path

import pandas as pd
from rdkit import Chem

import stereo_lib as L

HERE = Path(__file__).resolve().parent
ENT = HERE / "stereo_entries.csv"
OPEN = ("unclear", "partly_specified")


def load():
    return pd.read_csv(ENT, keep_default_na=False, dtype=str)


def save(e):
    e.to_csv(ENT, index=False, lineterminator="\n")


def add_basis(old, new):
    return new if not old else old + " | " + new


def n_open(smiles):
    x = L.elements(smiles)
    return x[1] + x[3]


def slug_of(doi, source_ref):
    m = re.search(r"/out/(.+?)\.json", source_ref or "")
    if m:
        return m.group(1)
    return doi.lower().replace("/", "_") if doi else ""


def init(parquet):
    d = pd.read_parquet(parquet, columns=["sample_id", "source_block", "IUPAC", "canonical_SMILES", "DOI", "source_ref",
                                          "default_filter", "locator"])
    for c in ("IUPAC", "canonical_SMILES", "DOI", "source_ref", "locator", "source_block"):
        d[c] = d[c].astype(object).fillna("")
    r = pd.read_csv(HERE / "stereo_rows_v2_0.csv", keep_default_na=False)
    x = d.merge(r[["sample_id", "stereo_status", "unassigned_kinds"]], on="sample_id")
    x = x[x.stereo_status.isin(OPEN)].copy()
    x["slug"] = [slug_of(a, b) for a, b in zip(x.DOI, x.source_ref)]
    g = x.groupby(["DOI", "canonical_SMILES", "IUPAC"], sort=True)
    e = g.agg(slug=("slug", "first"), block=("source_block", "first"), rows=("sample_id", "size"),
              rows_default=("default_filter", "sum"), open_kinds=("unassigned_kinds", "first"),
              locators=("locator", lambda s: "; ".join(sorted(set(v for v in s if v))[:3]))).reset_index()
    e.insert(0, "entry", [f"E{i:05d}" for i in range(1, len(e) + 1)])
    e = e.rename(columns={"IUPAC": "name"})
    e["smiles_now"] = e.canonical_SMILES
    for c in ("basis", "evidence", "mixture", "not_stated"):
        e[c] = ""
    save(e.astype(str))
    print("entries", len(e), "| papers", e.DOI.nunique(), "| structures", e.canonical_SMILES.nunique(), "| rows", int(x.shape[0]))


# ---- names --------------------------------------------------------------------------------------------------

def candidates(name):
    """Parts of a name that may be a name of their own and state a configuration."""
    out = [name]
    depth, start, groups = 0, None, []
    for i, ch in enumerate(name):
        if ch == "(":
            if depth == 0:
                start = i
            depth += 1
        elif ch == ")" and depth:
            depth -= 1
            if depth == 0:
                groups.append((start, i))
    for a, b in groups:
        out.append(name[a + 1:b])
        out.append((name[:a] + name[b + 1:]).strip(" ,;"))
    for sep in (", ", "; ", " or ", " = ", ": "):
        if sep in name:
            out += name.split(sep)
    seen, res = set(), []
    for c in out:
        c = " ".join(c.split()).strip(" ,;")
        if len(c) >= 4 and c not in seen and L.CONFIG.search(c) and not L.RACEMIC.search(c):
            seen.add(c)
            res.append(c)
    return sorted(res, key=len, reverse=True)


def descriptors(name):
    """E/Z and R/S letters written in a name: (list of E/Z, list of R/S)."""
    ez, rs = [], []
    for grp in re.findall(r"\(([^()]*)\)", name):
        toks = [t.strip() for t in re.split("[,;]", grp)]
        if toks and all(re.fullmatch(r"[0-9]*[a-zN]?[0-9]*'*[RSEZ]\*?", t) for t in toks):
            for t in toks:
                (ez if t.rstrip("*")[-1] in "EZ" else rs).append(t.rstrip("*")[-1])
    for m in re.finditer(r"(?<![A-Za-z])(?:N?\d*)([EZ])(?:,N?\d*([EZ]))*-(?=[A-Za-z0-9(\[])", name):
        ez += re.findall(r"[EZ]", m.group(0))
    return ez, rs


def by_descriptors(smiles, name, bonds_only=False):
    """Assign from E/Z or R/S letters where they can be matched without locants. (SMILES, what) or (None, why)."""
    ez, rs = descriptors(name)
    m = Chem.MolFromSmiles(smiles)
    e = L.open_elements(m)
    if any(i is None for i in e["centres_open"]):
        return None, "a centre cannot be located"
    want = {}
    nb, nc = len(e["bonds_open"]), len(e["centres_open"])
    if nb and ez and len(set(ez)) == 1 and len(ez) >= nb:
        want.update({f"b{i}": ez[0] for i in e["bonds_open"]})
    if not bonds_only and nc and rs and len(set(rs)) == 1 and len(rs) == nc == len(e["centres"]):
        want.update({f"c{i}": rs[0] for i in e["centres_open"]})
    if not want:
        return None, "the letters of the name cannot be matched to the open elements"
    iso, why = L.isomers(smiles, which=set(want))
    if iso is None:
        return None, why
    hit = [s for s, lab in iso if all(lab.get(k) == v for k, v in want.items())]
    if len(hit) != 1:
        return None, f"{len(hit)} isomers fit the letters"
    return hit[0], "letters " + ",".join(f"{k}={v}" for k, v in sorted(want.items()))


def names():
    e = load()
    todo = e[(e.name != "") & (e.basis == "")][["canonical_SMILES", "name"]].drop_duplicates()
    todo = todo[todo.name.map(L.name_hint) != ""]
    print("distinct structure/name pairs with a hint:", len(todo))
    res = {}
    for k, (smi, name) in enumerate(zip(todo.canonical_SMILES, todo.name)):
        hint = L.name_hint(name)
        new, basis, why = None, "", ""
        if hint == "racemic_or_mixture":
            x, what = by_descriptors(smi, name, bonds_only=True)
            res[(smi, name)] = (x or smi, "name: racemate or mixture" + (f"; {what}" if x else ""), "", "1")
            continue
        found = {}
        for c in candidates(name):
            for src in ("OPSIN", "PubChem"):
                ref, got = L.resolve_name(c, source=src)
                if ref is None:
                    why = why or got
                    continue
                x, w = L.transfer(smi, ref)
                if x:
                    found.setdefault(x, f'name: {src} reads "{c}"')
                    break
                why = w
        if len(found) == 1:
            new, basis = next(iter(found.items()))
        elif len(found) > 1:
            why = "parts of the name give different configurations"
        if new is None:
            x, what = by_descriptors(smi, name)
            if x:
                new, basis = x, "name: " + what
        res[(smi, name)] = (new or smi, basis, "" if new else why, "")
        if k % 25 == 24:
            L.save_cache()
            print(f"  {k + 1} of {len(todo)}", flush=True)
    L.save_cache()
    n_set = n_mix = n_fail = 0
    for i, row in e.iterrows():
        r = res.get((row.canonical_SMILES, row["name"]))
        if r is None or row.basis:
            continue
        new, basis, why, mix = r
        if basis:
            e.at[i, "smiles_now"] = new
            e.at[i, "basis"] = basis
            e.at[i, "evidence"] = f'name of the row: "{row["name"]}"'
            if mix:
                e.at[i, "mixture"] = "1"
                n_mix += 1
            else:
                n_set += 1
        else:
            e.at[i, "evidence"] = "name not usable: " + why
            n_fail += 1
    save(e)
    print("entries assigned from the name:", n_set, "| racemate or mixture:", n_mix, "| name with a hint not usable:", n_fail)


# ---- convention ---------------------------------------------------------------------------------------------

def convention_ids(m, e):
    """Open double bonds that the convention covers: CH=N of an imine, hydrazone or azine, and N=N between carbons."""
    out = []
    for i in e["bonds_open"]:
        b = m.GetBondWithIdx(i)
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        sym = sorted((a1.GetSymbol(), a2.GetSymbol()))
        if sym == ["C", "N"]:
            c, n = (a1, a2) if a1.GetSymbol() == "C" else (a2, a1)
            other = [x for x in n.GetNeighbors() if x.GetIdx() != c.GetIdx()]
            if c.GetTotalNumHs() == 1 and len(other) == 1 and other[0].GetSymbol() in ("C", "N"):
                out.append(f"b{i}")
        elif sym == ["N", "N"]:
            o1 = [x for x in a1.GetNeighbors() if x.GetIdx() != a2.GetIdx()]
            o2 = [x for x in a2.GetNeighbors() if x.GetIdx() != a1.GetIdx()]
            if len(o1) == 1 and len(o2) == 1 and o1[0].GetSymbol() == "C" and o2[0].GetSymbol() == "C":
                out.append(f"b{i}")
    return out


def by_convention(smiles):
    m = Chem.MolFromSmiles(smiles)
    e = L.open_elements(m)
    ids = convention_ids(m, e)
    if not ids:
        return None, ""
    iso, why = L.isomers(smiles, which=set(ids), cap=4096)
    if iso is None:
        return None, why
    hit = [s for s, lab in iso if all(lab.get(k) == "E" for k in ids)]
    if len(hit) != 1:
        return None, f"{len(hit)} isomers with every such bond E"
    kinds = sorted(L.bond_kind(m, int(k[1:])) for k in ids)
    return hit[0], "convention: E for " + ", ".join(f"{kinds.count(k)} {k}" for k in sorted(set(kinds)))


def only_anomers_open(smiles):
    """True if the open centres are all ring carbons of a hemiacetal (the anomeric carbon of a reducing sugar)."""
    m = Chem.MolFromSmiles(smiles)
    e = L.open_elements(m)
    if not e["centres_open"] or any(i is None for i in e["centres_open"]):
        return False
    for i in e["centres_open"]:
        a = m.GetAtomWithIdx(i)
        if a.GetSymbol() != "C" or not a.IsInRing():
            return False
        ox = [x for x in a.GetNeighbors() if x.GetSymbol() == "O"]
        ring_o = [x for x in ox if m.GetBondBetweenAtoms(i, x.GetIdx()).IsInRing()]
        free_oh = [x for x in ox if not x.IsInRing() and x.GetDegree() == 1]
        if not ring_o or not free_oh:
            return False
    return True


def convention():
    e = load()
    cache, n, na = {}, 0, 0
    for i, row in e.iterrows():
        s = row.smiles_now
        if s not in cache:
            cache[s] = by_convention(s)
        new, what = cache[s]
        if new:
            e.at[i, "smiles_now"] = new
            e.at[i, "basis"] = add_basis(row.basis, what)
            n += 1
        s = e.at[i, "smiles_now"]
        if ("anomer", s) not in cache:
            cache[("anomer", s)] = only_anomers_open(s)
        if cache[("anomer", s)] and e.at[i, "mixture"] == "":
            e.at[i, "mixture"] = "1"
            e.at[i, "basis"] = add_basis(e.at[i, "basis"], "anomers: the open centre is the hemiacetal carbon of a reducing sugar, both forms in solution")
            na += 1
    save(e)
    print("entries with a bond set by the convention:", n, "| reducing sugars marked as a mixture of anomers:", na)


# ---- final markers ------------------------------------------------------------------------------------------

# PubChem's record of streptomycin (InChIKey UCSJYZPVAKXKNQ-HZYVHMACSA-N) with the guanidines written as in the
# dataset (R-NH-C(=NH)-NH2); the InChIKey of this string is the same
STREPTOMYCIN = ("CN[C@@H]1[C@H](O[C@H]2[C@H](O[C@H]3[C@H](O)[C@@H](O)[C@H](NC(=N)N)[C@@H](O)[C@@H]3NC(=N)N)O[C@@H](C)"
                "[C@]2(O)C=O)O[C@@H](CO)[C@H](O)[C@H]1O")
# rows whose structure in the dataset carries a configuration that is not the compound's : sample_id -> (structure, basis). The row is `specified`; the structure of the source is replaced.
ROW_FIXES = {
    "0410-00": (STREPTOMYCIN, "PubChem record of the name (streptomycin); the structure of the source has another "
                              "configuration at the streptose and N-methylglucosamine centres"),
}


def assumed_part(basis, convention_check=""):
    """True if the basis names a configuration set by an assumption (a convention the paper does not confirm, a
    natural form, the size rule, the form elsewhere in the dataset). An assumed mixture is not one."""
    for seg in str(basis).split(" | "):
        if seg.startswith("convention") and convention_check != "confirmed":
            return True
        if seg.startswith("assumed:") and not seg.startswith(("assumed: racemic", "assumed: sold as the racemate")):
            return True
    return False


def shown_basis(basis, convention_check=""):
    """The basis as written into the tables: a convention the reading agent found confirmed in the paper says so."""
    if convention_check != "confirmed":
        return basis
    return " | ".join(("convention, confirmed by the paper" + seg[len("convention"):]) if seg.startswith("convention:") else seg
                      for seg in str(basis).split(" | "))


def final_status(row):
    x = L.elements(row.smiles_now)
    if x[1] + x[3] == 0:
        by_rule = "convention" in row.basis and getattr(row, "convention_check", "") != "confirmed"
        return "assumed" if by_rule or "assumed:" in row.basis else "specified"
    if row.mixture == "all" or (row.mixture == "1" and x[3] == 0):
        return "mixture"
    if row.mixture == "assumed" and x[3] == 0:
        return "assumed_mixture"
    if row.not_stated == "1":
        return "not_stated"
    return L.status(*x[:4])


def apply(parquet):
    e = load()
    e["final"] = [final_status(r) for r in e.itertuples()]
    d = pd.read_parquet(parquet, columns=["sample_id", "IUPAC", "canonical_SMILES", "DOI", "default_filter", "value_ok"])
    for c in ("IUPAC", "canonical_SMILES", "DOI"):
        d[c] = d[c].astype(object).fillna("")
    r = pd.read_csv(HERE / "stereo_rows_v2_0.csv", keep_default_na=False)
    x = d.merge(r[["sample_id", "stereo_status"]], on="sample_id").rename(columns={"stereo_status": "stereo_status_auto"})
    if "convention_check" not in e.columns:
        e["convention_check"] = ""
    e["part"] = ["1" if assumed_part(b, c) else "" for b, c in zip(e.basis, e.convention_check)]
    e["basis"] = [shown_basis(b, c) for b, c in zip(e.basis, e.convention_check)]
    x = x.merge(e.rename(columns={"name": "IUPAC"})[["DOI", "canonical_SMILES", "IUPAC", "entry", "smiles_now", "basis",
                                                      "evidence", "final", "part", "mixture"]],
                on=["DOI", "canonical_SMILES", "IUPAC"], how="left")
    assert len(x) == len(d)
    x["stereo_status"] = x.final.fillna(x.stereo_status_auto).replace("partly_specified", "unclear")
    x["stereo_SMILES"] = [s if isinstance(s, str) and s != c else "" for s, c in zip(x.smiles_now, x.canonical_SMILES)]
    x["stereo_basis"] = x.basis.fillna("")
    x["stereo_evidence"] = x.evidence.fillna("")
    x["stereo_entry"] = x.entry.fillna("")
    x["stereo_assumed_part"] = x.part.fillna("")
    # centres that are a mixture (stated or presumed) in a row whose status is not_stated or unclear because a double
    # bond stays open as well: the row gets the mixture flag next to its own
    mx = x.mixture.fillna("")
    still_open = x.stereo_status.isin(["not_stated", "unclear"])
    x["stereo_mixture_part"] = ""
    x.loc[still_open & (mx == "assumed"), "stereo_mixture_part"] = "presumed"
    x.loc[still_open & mx.isin(["1", "all"]), "stereo_mixture_part"] = "stated"
    print("rows not_stated / unclear with a mixture part:", x.stereo_mixture_part.value_counts().to_dict())
    assert ((x.stereo_status == "assumed") <= (x.stereo_assumed_part == "1")).all(), "an assumed row without an assumed element"
    assert not ((x.stereo_status == "specified") & (x.stereo_assumed_part == "1")).any(), "a specified row with an assumed element"
    for sid, (smi, basis) in ROW_FIXES.items():
        i = x.index[x.sample_id == sid]
        assert len(i) == 1 and x.at[i[0], "stereo_status"] == "specified" and x.at[i[0], "stereo_entry"] == "", sid
        can = x.at[i[0], "canonical_SMILES"]
        assert L.strip(can) == L.strip(smi) and L.elements(smi)[1] + L.elements(smi)[3] == 0, sid
        x.at[i[0], "stereo_SMILES"], x.at[i[0], "stereo_basis"] = Chem.MolToSmiles(Chem.MolFromSmiles(smi)), basis
    x[["sample_id", "canonical_SMILES", "stereo_status", "stereo_status_auto", "stereo_SMILES", "stereo_basis", "stereo_evidence",
       "stereo_entry", "stereo_assumed_part", "stereo_mixture_part"]].to_csv(HERE / "stereo_final_v2_0.csv", index=False, lineterminator="\n")
    t = pd.DataFrame({"rows": x.stereo_status.value_counts(), "valid": x[x.value_ok].stereo_status.value_counts(),
                      "default_filter": x[x.default_filter].stereo_status.value_counts(),
                      "papers": x.groupby("stereo_status").DOI.nunique()}).fillna(0).astype(int)
    print(t.to_string())
    o = e[e.final.isin(OPEN)]
    e[["entry", "DOI", "canonical_SMILES", "name", "rows", "smiles_now", "final", "basis", "evidence"]].rename(
        columns={"final": "stereo_status", "smiles_now": "stereo_SMILES", "basis": "stereo_basis",
                 "evidence": "stereo_evidence"}).replace({"stereo_status": {"partly_specified": "unclear"}}).to_csv(
        HERE / "stereo_entries_v2_0.csv", index=False, lineterminator=chr(10))
    print("entries still open:", len(o), "| papers", o.DOI.nunique(), "| structures", o.canonical_SMILES.nunique(),
          "| rows", int(o.rows.astype(int).sum()))


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "init":
        init(sys.argv[2])
    elif cmd == "names":
        names()
    elif cmd == "convention":
        convention()
    elif cmd == "apply":
        apply(sys.argv[2])
    else:
        sys.exit("unknown command")

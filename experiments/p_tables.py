"""Table 1 of the paper, as Markdown on stdout and as CSV in data.RESULTS.

    python p_tables.py

No model and no bootstrap is run here; a missing or stale result file stops the script (p_common).

Table 1  the blocks of ExCorr 2.0, three counts side by side, each named in its column head:
         - "values (all rows)": every row of the build (data.DATA);
         - "default filter": the build's column default_filter (a valid value, in solution, on bare metal, no second
           additive), the set a user of the dataset gets;
         - "experiments": data.load(), the default filter without retracted papers and without the rows that repeat
           another paper's values (s1_levels_by_block.csv, written by s1_stats.py).
         Papers, compounds and median IE of the experiments are read from s1_levels_by_block.csv (paper =
         rankm.paper_key: DOI, else the reference); structures (distinct SMILES without stereo marks) and the main base metals are counted here
         on the default filter, from data.DATA. The default-filter row counts per block are checked against
         s1_levels_by_block.csv.                                                                -> p_table1.csv
"""
# The median column is the median of the efficiency as printed (s1_stats.py).
import numpy as np
import pandas as pd

import data
from p_common import RES, check_main, csv, n_structures

NAMES = {"excorr_v1": "ExCorr 1, rechecked", "excorr_added": "added from the ExCorr 1 papers", "cordata": "CORDATA, read against the papers",
         "mined": "mined from the papers of Gong et al.", "mined_search": "mined from the literature search"}


def md(t):
    cols = list(t.columns)
    out = ["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    out += ["| " + " | ".join(str(v) for v in row) + " |" for row in t.itertuples(index=False)]
    return "\n".join(out)


def table1():
    d = pd.read_parquet(data.DATA)
    lv = csv("s1_levels_by_block.csv", "s1_stats.py", header=[0, 1], index_col=0)
    rows = []
    for b, name in list(NAMES.items()) + [("all", "ExCorr 2.0")]:
        t = d if b == "all" else d[d.source_block == b]
        u = t[t.default_filter.astype(bool)]
        if int(lv.loc[b, ("default_filter", "rows")]) != len(u):
            raise SystemExit(f"block {b}: {len(u)} default-filter rows in data.DATA, s1_levels_by_block.csv says "
                             f"{int(lv.loc[b, ('default_filter', 'rows')])}")
        metals = u.BaseMaterial.astype(str).value_counts(normalize=True)
        rows.append({"block": name, "values (all rows)": f"{len(t):,}", "default filter": f"{len(u):,}",
                     "experiments": f"{int(lv.loc[b, ('experiments', 'rows')]):,}",
                     "papers (experiments)": f"{int(lv.loc[b, ('experiments', 'papers')]):,}",
                     "compounds (experiments)": f"{int(lv.loc[b, ('experiments', 'compounds')]):,}",
                     "structures (default filter)": f"{n_structures(u[data.STRUCT]):,}",
                     "main base metals (default filter, share of values)": ", ".join(f"{m} {100 * s:.0f} %" for m, s in metals.head(3).items()),
                     "median IE as printed (experiments, %)": f"{float(lv.loc[b, ('experiments', 'ie_median')]):.0f}"})
    t1 = pd.DataFrame(rows)
    t1.to_csv(RES / "p_table1.csv", index=False)
    print("Table 1\n")
    print(md(t1))


if __name__ == "__main__":
    check_main()
    np.seterr(all="ignore")
    table1()
